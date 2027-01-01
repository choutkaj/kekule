use std::fs;
use std::io::Cursor;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::time::{SystemTime, UNIX_EPOCH};

use kekule::diagnostics::{Cancellation, GeometryField, UnsupportedContent};
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::properties::{PropertyKey, PropertyUnit, PropertyValue};
use kekule::topology::Topology;
use kekule::units::Time;
use kekule_traj::io::trr::{
    IndexedTrrReader, TrrLambdaPolicy, TrrReadOptions, TrrReader, TrrScalarPrecision,
    TrrWriteOptions, TrrWriter, TRR_LAMBDA_PROPERTY,
};
use kekule_traj::io::TrajectoryWriteOptions;
use kekule_traj::io::{
    open_indexed_trajectory_with, open_trajectory_with, CoordinateEncoding,
    IndexedFileTrajectoryReader, IndexedOpenOptions, ScalarPrecision, TrajectoryFormatHint,
    TrajectoryIoLimits, TrajectoryOpenNote, TrajectoryOpenOptions, ZeroBoxPolicy,
};
use kekule_traj::{
    SeekableTrajectoryReader, TrajectoryFormat, TrajectoryIoErrorKind, TrajectoryIoOperation,
    TrajectoryReader, TrajectoryWriter,
};
use sha2::{Digest, Sha256};

use crate::support;
use crate::support::FrameExt as _;
use kekule::structure::{Forces, Geometry, Velocities};
use support::{
    buffer_snapshot, codec_error, codec_kind, seen, topology as build_topology,
    x_coordinates as xs, Frame, GuardedCursor, RestoreSeekFailure,
};

fn topology() -> Arc<Topology> {
    build_topology(&["C", "H", "O"], &[(0, 1), (0, 2)])
}

fn lambda_key() -> PropertyKey {
    PropertyKey::new(TRR_LAMBDA_PROPERTY).unwrap()
}

fn lambda(value: f64) -> PropertyValue {
    PropertyValue::Real {
        value,
        unit: PropertyUnit::Dimensionless,
    }
}

fn assert_xs_close(buffer: &Geometry, expected: &[f64]) {
    let actual = xs(buffer);
    assert_eq!(actual.len(), expected.len());
    for (actual, expected) in actual.into_iter().zip(expected) {
        assert!(
            (actual - expected).abs() <= 1.0e-5,
            "{actual} differs from {expected}"
        );
    }
}

fn populated_frame(topology: &Arc<Topology>, shift: f64, step: u64) -> Geometry {
    let mut frame = super::blank(topology);
    frame
        .set_positions(&[
            Point3::new(0.0 + shift, 1.0, 2.0),
            Point3::new(3.0 + shift, 4.0, 5.0),
            Point3::new(6.0 + shift, 7.0, 8.0),
        ])
        .unwrap();
    frame
        .set_velocities(Some(
            Velocities::new([
                Vector3::new(1.0, 2.0, 3.0),
                Vector3::new(4.0, 5.0, 6.0),
                Vector3::new(7.0, 8.0, 9.0),
            ])
            .unwrap(),
        ))
        .unwrap();
    frame
        .set_forces(Some(
            Forces::new([
                Vector3::new(10.0, 20.0, 30.0),
                Vector3::new(40.0, 50.0, 60.0),
                Vector3::new(70.0, 80.0, 90.0),
            ])
            .unwrap(),
        ))
        .unwrap();
    frame.set_cell(Some(
        PeriodicCell::new(
            [
                Vector3::new(2.0, 0.0, 0.0),
                Vector3::new(0.2, 2.1, 0.0),
                Vector3::new(0.3, 0.4, 2.2),
            ],
            [true; 3],
        )
        .unwrap(),
    ));
    frame
        .set_time(Some(Time::from_ps(step as f64 * 0.25)))
        .unwrap();
    frame.set_step(Some(step));
    frame
        .properties_mut()
        .owner_mut()
        .insert(lambda_key(), lambda(0.125))
        .unwrap();
    frame
}

#[test]
fn trr_cell_validation_uses_the_encoded_precision_before_appending_bytes() {
    let topology = topology();
    let cell = PeriodicCell::new(
        [
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 1.0, 0.0),
            // Just above the smallest volume a cell may have; f32
            // rounds it to that volume.
            Vector3::new(0.0, 0.0, f64::EPSILON * (1.0 + 2.0_f64.powi(-30))),
        ],
        [true; 3],
    )
    .unwrap();
    for precision in [TrrScalarPrecision::Float32, TrrScalarPrecision::Float64] {
        let mut writer = TrrWriter::new_with(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            &TrajectoryWriteOptions {
                source_label: Some("box-rounding.trr".into()),
                ..TrajectoryWriteOptions::from(TrrWriteOptions {
                    precision,
                    ..Default::default()
                })
            },
        )
        .unwrap();
        let mut frame = populated_frame(&topology, 0.0, 0);
        let ordinary_cell = frame.cell().copied();
        writer.write_frame(frame.view(&topology)).unwrap();
        frame.set_step(Some(1));
        frame.set_cell(Some(cell));
        let before = writer.writer().clone();
        if precision == TrrScalarPrecision::Float32 {
            assert_eq!(
                writer.write_frame(frame.view(&topology)).map_err(seen),
                Err(codec_error(
                    TrajectoryIoErrorKind::InvalidFrame,
                    TrajectoryIoOperation::WriteFrame,
                    TrajectoryFormat::Trr,
                    "box-rounding.trr",
                    None,
                    "The cell does not fit the selected precision.",
                )
                .with_source("The periodic cell is invalid."))
            );
            assert_eq!(writer.writer(), &before);
            frame.set_cell(ordinary_cell);
        }
        writer.write_frame(frame.view(&topology)).unwrap();
        let mut reader = TrrReader::new(
            Cursor::new(writer.finish().unwrap().into_inner()),
            Arc::clone(&topology),
        )
        .unwrap();
        let mut destination = Geometry::default();
        for step in [0, 1] {
            assert!(reader.read_next(&mut destination).unwrap());
            assert_eq!(destination.step(), Some(step));
        }
        if precision == TrrScalarPrecision::Float64 {
            assert_eq!(destination.cell(), Some(&cell));
        }
        assert!(!reader.read_next(&mut destination).unwrap());
    }
}

#[test]
fn trr_aggregate_scratch_limits_cover_raw_growth_and_indexed_reuse() {
    let topology = topology();
    let mut combined = Vec::new();
    for (precision, step) in [
        (TrrScalarPrecision::Float32, 0),
        (TrrScalarPrecision::Float64, 1),
        (TrrScalarPrecision::Float32, 2),
    ] {
        let mut writer = TrrWriter::new_with(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            &TrajectoryWriteOptions {
                source_label: Some("scratch.trr".into()),
                ..TrajectoryWriteOptions::from(TrrWriteOptions {
                    precision,
                    ..Default::default()
                })
            },
        )
        .unwrap();
        let mut frame = populated_frame(&topology, step as f64, step);
        if step == 1 {
            frame.set_cell(None);
            frame.set_velocities(None).unwrap();
            frame.set_forces(None).unwrap();
        }
        frame
            .properties_mut()
            .owner_mut()
            .insert(lambda_key(), lambda(step as f64 * 0.125))
            .unwrap();
        writer.write_frame(frame.view(&topology)).unwrap();
        combined.extend(writer.finish().unwrap().into_inner());
    }
    let open = |limit| {
        TrrReader::new_with(
            Cursor::new(combined.clone()),
            Arc::clone(&topology),
            &TrajectoryOpenOptions {
                limits: TrajectoryIoLimits {
                    max_scratch_bytes: limit,
                    ..Default::default()
                },
                ..Default::default()
            },
        )
    };
    let open_indexed = |limit| {
        IndexedTrrReader::new_with(
            Cursor::new(combined.clone()),
            Arc::clone(&topology),
            &TrajectoryOpenOptions {
                limits: TrajectoryIoLimits {
                    max_scratch_bytes: limit,
                    ..Default::default()
                },
                ..Default::default()
            },
        )
    };
    let dense_bytes = topology.atom_count() * std::mem::size_of::<Vector3>() * 3;
    let f32_total = dense_bytes + topology.atom_count() * 3 * std::mem::size_of::<f32>();
    let f64_total = dense_bytes + topology.atom_count() * 3 * std::mem::size_of::<f64>();

    assert_eq!(
        codec_kind(&open(dense_bytes - 1).err().unwrap()),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
    let mut too_small = open(f32_total - 1).unwrap();
    let mut destination = populated_frame(&topology, 99.0, 99);
    let before = buffer_snapshot(&destination);
    assert_eq!(
        codec_kind(&too_small.read_next(&mut destination).unwrap_err()),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
    assert_eq!(buffer_snapshot(&destination), before);

    // The first frame fits exactly; a wider later record must be rejected
    // before replacing any field of the published destination.
    for limit in [f32_total, f64_total - 1] {
        let mut reader = open(limit).unwrap();
        assert!(reader.read_next(&mut destination).unwrap());
        let before = buffer_snapshot(&destination);
        assert_eq!(
            codec_kind(&reader.read_next(&mut destination).unwrap_err()),
            Some(TrajectoryIoErrorKind::LimitExceeded)
        );
        assert_eq!(buffer_snapshot(&destination), before);
        assert_eq!(
            codec_kind(&open_indexed(limit).err().unwrap()),
            Some(TrajectoryIoErrorKind::LimitExceeded)
        );
    }

    let mut sequential = open(f64_total).unwrap();
    let mut expected = Vec::new();
    while sequential.read_next(&mut destination).unwrap() {
        expected.push(Frame::of(&destination));
    }
    let mut indexed = open_indexed(f64_total).unwrap();
    assert_eq!(indexed.frame_count(), Some(3));
    // Indexing retained the largest raw capacity. Mixing reads must not need
    // duplicate scratch, nor publish fields left over from the last read.
    for (random, next) in [(1, 0), (0, 1), (1, 2)] {
        indexed.read_frame(random, &mut destination).unwrap();
        assert_eq!(Frame::of(&destination), expected[random]);
        assert!(indexed.read_next(&mut destination).unwrap());
        assert_eq!(Frame::of(&destination), expected[next]);
    }
    indexed.read_frame(0, &mut destination).unwrap();
    assert!(!indexed.read_next(&mut destination).unwrap());
}

#[test]
fn trr_f32_and_f64_round_trip_all_fields_and_clear_absent_state() {
    for precision in [TrrScalarPrecision::Float32, TrrScalarPrecision::Float64] {
        let topology = topology();
        let options = TrrWriteOptions {
            precision,
            ..Default::default()
        };
        let mut writer = TrrWriter::new_with(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            &TrajectoryWriteOptions {
                source_label: Some("memory.trr".into()),
                ..TrajectoryWriteOptions::from(options)
            },
        )
        .unwrap();
        let first = populated_frame(&topology, 0.0, 4);
        writer.write_frame(first.view(&topology)).unwrap();
        let mut second = populated_frame(&topology, 1.0, 5);
        second.set_cell(None);
        second.set_velocities(None).unwrap();
        second.set_forces(None).unwrap();
        second
            .properties_mut()
            .owner_mut()
            .insert(lambda_key(), lambda(0.25))
            .unwrap();
        writer.write_frame(second.view(&topology)).unwrap();
        let mut third = populated_frame(&topology, 2.0, 6);
        third
            .properties_mut()
            .owner_mut()
            .insert(lambda_key(), lambda(0.375))
            .unwrap();
        writer.write_frame(third.view(&topology)).unwrap();
        let bytes = writer.finish().unwrap().into_inner();

        let mut reader = TrrReader::new_with(
            Cursor::new(bytes.clone()),
            Arc::clone(&topology),
            &TrajectoryOpenOptions {
                limits: TrajectoryIoLimits::default(),
                source_label: Some("memory.trr".into()),
                ..Default::default()
            },
        )
        .unwrap();
        let mut destination = super::blank(&topology);
        let pointer = destination.positions().values().as_ptr();
        assert!(reader.read_next(&mut destination).unwrap());
        assert_xs_close(&destination, &[0.0, 3.0, 6.0]);
        assert_eq!(destination.step(), Some(4));
        assert_eq!(destination.time().unwrap().as_ps(), 1.0);
        assert!(destination.cell().is_some());
        assert!(destination.velocities().is_some());
        assert!(destination.forces().is_some());
        assert_eq!(
            destination.properties().owner().get(&lambda_key()),
            Some(&lambda(0.125))
        );
        assert!(reader.read_next(&mut destination).unwrap());
        assert_xs_close(&destination, &[1.0, 4.0, 7.0]);
        assert!(destination.cell().is_none());
        assert!(destination.velocities().is_none());
        assert!(destination.forces().is_none());
        assert_eq!(
            destination.properties().owner().get(&lambda_key()),
            Some(&lambda(0.25))
        );
        assert_eq!(destination.positions().values().as_ptr(), pointer);
        assert!(reader.read_next(&mut destination).unwrap());
        assert_xs_close(&destination, &[2.0, 5.0, 8.0]);
        assert_eq!(destination.velocities(), third.velocities());
        assert_eq!(destination.forces(), third.forces());
        assert_eq!(
            destination.properties().owner().get(&lambda_key()),
            Some(&lambda(0.375))
        );
        assert!(!reader.read_next(&mut destination).unwrap());

        let mut indexed = IndexedTrrReader::new_with(
            Cursor::new(bytes),
            Arc::clone(&topology),
            &TrajectoryOpenOptions {
                limits: TrajectoryIoLimits::default(),
                source_label: Some("memory.trr".into()),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(indexed.frame_count(), Some(3));
        indexed.read_frame(1, &mut destination).unwrap();
        assert_xs_close(&destination, &[1.0, 4.0, 7.0]);
        assert!(indexed.read_next(&mut destination).unwrap());
        assert_xs_close(&destination, &[0.0, 3.0, 6.0]);
    }
}

#[test]
fn trr_exact_frame_and_index_limits_still_allow_clean_eof() {
    let topology = topology();
    let mut writer = TrrWriter::new_with(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        &TrajectoryWriteOptions {
            source_label: Some("exact-limit.trr".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Trr)
        },
    )
    .unwrap();
    writer
        .write_frame(populated_frame(&topology, 0.0, 4).view(&topology))
        .unwrap();
    writer
        .write_frame(populated_frame(&topology, 1.0, 5).view(&topology))
        .unwrap();
    let bytes = writer.finish().unwrap().into_inner();
    let limits = TrajectoryIoLimits {
        max_frames: 2,
        max_index_entries: 2,
        max_index_bytes: 2 * std::mem::size_of::<u64>(),
        ..Default::default()
    };
    let mut reader = TrrReader::new_with(
        Cursor::new(bytes.clone()),
        Arc::clone(&topology),
        &TrajectoryOpenOptions {
            limits: limits.clone(),
            source_label: Some("exact-limit.trr".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut buffer = super::blank(&topology);
    assert!(reader.read_next(&mut buffer).unwrap());
    assert!(reader.read_next(&mut buffer).unwrap());
    assert!(!reader.read_next(&mut buffer).unwrap());

    let indexed = IndexedTrrReader::new_with(
        Cursor::new(bytes),
        Arc::clone(&topology),
        &TrajectoryOpenOptions {
            limits,
            source_label: Some("exact-index-limit.trr".into()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(indexed.frame_count(), Some(2));
}

#[test]
fn indexed_trr_restoration_failure_does_not_publish_or_change_destination() {
    let topology = topology();
    let mut writer = TrrWriter::new_with(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        &TrajectoryWriteOptions {
            source_label: Some("restore-failure.trr".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Trr)
        },
    )
    .unwrap();
    writer
        .write_frame(populated_frame(&topology, 0.0, 0).view(&topology))
        .unwrap();
    writer
        .write_frame(populated_frame(&topology, 1.0, 1).view(&topology))
        .unwrap();
    let (stream, control) = RestoreSeekFailure::new(writer.finish().unwrap().into_inner());
    let mut indexed = IndexedTrrReader::new_with(
        stream,
        Arc::clone(&topology),
        &TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("restore-failure.trr".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut destination = populated_frame(&topology, 9.0, 99);
    destination
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("sentinel").unwrap(),
            PropertyValue::Bool(true),
        )
        .unwrap();
    let before = buffer_snapshot(&destination);
    control.arm_at_current_position();
    let error = indexed.read_frame(1, &mut destination).unwrap_err();
    assert_eq!(error.kind(), TrajectoryIoErrorKind::Io);
    assert_eq!(buffer_snapshot(&destination), before);
}

#[test]
fn trr_limits_probe_but_do_not_decode_or_consume_frame_n_plus_one() {
    let topology = topology();
    let mut writer = TrrWriter::new_with(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        &TrajectoryWriteOptions {
            source_label: Some("guarded.trr".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Trr)
        },
    )
    .unwrap();
    writer
        .write_frame(populated_frame(&topology, 0.0, 0).view(&topology))
        .unwrap();
    let second_offset = writer.writer().position();
    writer
        .write_frame(populated_frame(&topology, 1.0, 1).view(&topology))
        .unwrap();
    let bytes = writer.finish().unwrap().into_inner();

    let (stream, control) = GuardedCursor::new(bytes.clone(), second_offset);
    let mut reader = TrrReader::new_with(
        stream,
        Arc::clone(&topology),
        &TrajectoryOpenOptions {
            limits: TrajectoryIoLimits {
                max_frames: 1,
                ..Default::default()
            },
            source_label: Some("guarded-sequential.trr".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut destination = Geometry::default();
    assert!(reader.read_next(&mut destination).unwrap());
    assert_eq!(
        codec_kind(&reader.read_next(&mut destination).unwrap_err()),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
    assert!(!control.violated());
    assert_eq!(control.probed_bytes(), 1);

    for limits in [
        TrajectoryIoLimits {
            max_frames: 1,
            ..Default::default()
        },
        TrajectoryIoLimits {
            max_index_entries: 1,
            ..Default::default()
        },
        TrajectoryIoLimits {
            max_index_bytes: std::mem::size_of::<u64>(),
            ..Default::default()
        },
    ] {
        let (stream, control) = GuardedCursor::new(bytes.clone(), second_offset);
        let error = IndexedTrrReader::new_with(
            stream,
            Arc::clone(&topology),
            &TrajectoryOpenOptions {
                limits,
                source_label: Some("guarded-index.trr".into()),
                ..Default::default()
            },
        )
        .err()
        .unwrap();
        assert_eq!(
            codec_kind(&error),
            Some(TrajectoryIoErrorKind::LimitExceeded)
        );
        assert!(!control.violated());
        assert_eq!(control.probed_bytes(), 1);
    }
}

#[test]
fn trr_lambda_policy_and_writer_contract_are_explicit() {
    let topology = topology();
    let mut frame = populated_frame(&topology, 0.0, 0);
    let mut writer = TrrWriter::new_with(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        &TrajectoryWriteOptions {
            source_label: Some("zero.trr".into()),
            ..TrajectoryWriteOptions::from(TrrWriteOptions {
                lambda_policy: TrrLambdaPolicy::RequireZero,
                ..Default::default()
            })
        },
    )
    .unwrap();
    assert_eq!(
        writer.write_frame(frame.view(&topology)).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::UnsupportedField,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Trr,
            "zero.trr",
            Some(0),
            "TRR cannot store the geometry properties.",
        )
        .with_field(GeometryField::Properties))
    );
    frame.properties_mut().owner_mut().clear();
    writer.write_frame(frame.view(&topology)).unwrap();
    let bytes = writer.finish().unwrap().into_inner();
    let mut reader = TrrReader::new_with(
        Cursor::new(bytes),
        Arc::clone(&topology),
        &TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("zero.trr".into()),
            ..TrajectoryOpenOptions::from(TrrReadOptions {
                lambda_policy: TrrLambdaPolicy::RequireZero,
                ..Default::default()
            })
        },
    )
    .unwrap();
    let mut destination = Geometry::default();
    reader.read_next(&mut destination).unwrap();
    assert!(destination.properties().is_empty());
}

#[test]
fn trr_malformed_sizes_truncation_limits_and_eof_are_transactional() {
    let topology = topology();
    let mut writer = TrrWriter::new_with(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        &TrajectoryWriteOptions {
            source_label: Some("memory.trr".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Trr)
        },
    )
    .unwrap();
    let first = populated_frame(&topology, 0.0, 0);
    let second = populated_frame(&topology, 1.0, 1);
    writer.write_frame(first.view(&topology)).unwrap();
    writer.write_frame(second.view(&topology)).unwrap();
    let valid = writer.finish().unwrap().into_inner();

    let mut invalid_size = valid.clone();
    invalid_size[52..56].copy_from_slice(&5_i32.to_be_bytes());
    let error = TrrReader::new_with(
        Cursor::new(invalid_size),
        Arc::clone(&topology),
        &TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("size.trr".into()),
            ..Default::default()
        },
    )
    .err()
    .unwrap();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::InvalidRecordLength)
    );

    let mut truncated = valid.clone();
    truncated.pop();
    let mut reader = TrrReader::new_with(
        Cursor::new(truncated),
        Arc::clone(&topology),
        &TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("truncated.trr".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut destination = Geometry::default();
    assert!(reader.read_next(&mut destination).unwrap());
    let before = xs(&destination);
    let error = reader.read_next(&mut destination).unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::TruncatedRecord)
    );
    let context = &error;
    assert_eq!(context.frame(), Some(1));
    assert!(context.byte_offset().is_some());
    assert_eq!(xs(&destination), before);

    let limits = TrajectoryIoLimits {
        max_frame_bytes: 128,
        ..Default::default()
    };
    let mut reader = TrrReader::new_with(
        Cursor::new(valid),
        Arc::clone(&topology),
        &TrajectoryOpenOptions {
            limits,
            source_label: Some("limited.trr".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let error = reader.read_next(&mut destination).unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
}

#[test]
fn trr_triplet_fields_reject_nonfinite_input_without_publishing_partial_frames() {
    let topology = topology();
    for (precision, width) in [
        (TrrScalarPrecision::Float32, 4),
        (TrrScalarPrecision::Float64, 8),
    ] {
        let first = populated_frame(&topology, 0.0, 0);
        let mut writer = TrrWriter::new_with(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            &TrajectoryWriteOptions {
                source_label: Some("triplets.trr".into()),
                ..TrajectoryWriteOptions::from(TrrWriteOptions {
                    precision,
                    ..Default::default()
                })
            },
        )
        .unwrap();
        writer.write_frame(first.view(&topology)).unwrap();
        let valid = writer.finish().unwrap().into_inner();
        for (field_index, field) in ["position", "velocity", "force"].into_iter().enumerate() {
            let mut invalid = valid.clone();
            // These three atom-array blocks end the TRR frame. Corrupt the last
            // scalar of each block to exercise late failure in each shared loop.
            let offset = invalid.len() - (2 - field_index) * 9 * width - width;
            let nan = match precision {
                TrrScalarPrecision::Float32 => f32::NAN.to_be_bytes().to_vec(),
                TrrScalarPrecision::Float64 => f64::NAN.to_be_bytes().to_vec(),
            };
            invalid[offset..offset + width].copy_from_slice(&nan);
            let mut reader = TrrReader::new_with(
                Cursor::new(invalid),
                Arc::clone(&topology),
                &TrajectoryOpenOptions {
                    source_label: Some("triplets.trr".into()),
                    ..Default::default()
                },
            )
            .unwrap();
            let mut destination = populated_frame(&topology, 10.0, 7);
            let snapshot = buffer_snapshot(&destination);
            let error = reader.read_next(&mut destination).unwrap_err();
            assert!(error
                .to_string()
                .contains(&format!("A {field} value is not finite.")));
            assert_eq!(buffer_snapshot(&destination), snapshot);
        }
    }

    for field in ["position", "velocity", "force"] {
        let mut frame = populated_frame(&topology, 0.0, 0);
        let huge_vectors = [Vector3::new(0.0, 0.0, 1.0e39); 3];
        match field {
            "position" => frame
                .set_positions(&[Point3::new(0.0, 0.0, 1.0e39); 3])
                .unwrap(),
            "velocity" => frame
                .set_velocities(Some(Velocities::new(huge_vectors).unwrap()))
                .unwrap(),
            "force" => frame
                .set_forces(Some(Forces::new(huge_vectors).unwrap()))
                .unwrap(),
            _ => unreachable!(),
        }
        let mut writer = TrrWriter::new_with(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            &TrajectoryWriteOptions {
                source_label: Some("triplets.trr".into()),
                ..TrajectoryWriteOptions::from(TrrWriteOptions {
                    precision: TrrScalarPrecision::Float32,
                    ..Default::default()
                })
            },
        )
        .unwrap();
        assert_eq!(
            writer.write_frame(frame.view(&topology)).map_err(seen),
            Err(codec_error(
                TrajectoryIoErrorKind::InvalidFrame,
                TrajectoryIoOperation::WriteFrame,
                TrajectoryFormat::Trr,
                "triplets.trr",
                None,
                &format!("A {field} value does not fit the selected precision."),
            ))
        );
        assert_eq!(writer.writer().get_ref(), &Vec::<u8>::new());
    }
}

#[test]
fn trr_writer_validates_the_complete_frame_before_writing_its_header() {
    let topology = topology();
    let mut writer = TrrWriter::new_with(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        &TrajectoryWriteOptions {
            source_label: Some("late-invalid.trr".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Trr)
        },
    )
    .unwrap();
    let mut frame = populated_frame(&topology, 0.0, 0);
    frame
        .set_positions(&[
            Point3::new(1.0e39, 0.0, 0.0),
            Point3::new(1.0, 1.0, 1.0),
            Point3::new(2.0, 2.0, 2.0),
        ])
        .unwrap();
    assert_eq!(
        writer.write_frame(frame.view(&topology)).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::InvalidFrame,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Trr,
            "late-invalid.trr",
            None,
            "A position value does not fit the selected precision.",
        ))
    );
    assert!(writer.writer().get_ref().is_empty());
}

#[test]
fn indexed_trr_accepts_per_frame_precision_and_verifies_both_payloads() {
    let topology = topology();
    let mut combined = Vec::new();
    for (precision, shift, step) in [
        (TrrScalarPrecision::Float32, 0.0, 0),
        (TrrScalarPrecision::Float64, 1.0, 1),
    ] {
        let mut writer = TrrWriter::new_with(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            &TrajectoryWriteOptions {
                source_label: Some("mixed.trr".into()),
                ..TrajectoryWriteOptions::from(TrrWriteOptions {
                    precision,
                    ..Default::default()
                })
            },
        )
        .unwrap();
        let frame = populated_frame(&topology, shift, step);
        writer.write_frame(frame.view(&topology)).unwrap();
        combined.extend(writer.finish().unwrap().into_inner());
    }
    let mut reader = IndexedTrrReader::new_with(
        Cursor::new(combined),
        Arc::clone(&topology),
        &TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("mixed.trr".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut destination = Geometry::default();
    assert_eq!(reader.frame_count(), Some(2));
    reader.read_frame(1, &mut destination).unwrap();
    assert_xs_close(&destination, &[1.0, 4.0, 7.0]);
}

#[test]
fn indexed_trr_addresses_frames_from_the_stream_position_it_was_opened_at() {
    let topology = topology();
    let mut writer = TrrWriter::new_with(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        &TrajectoryWriteOptions {
            source_label: Some("memory.trr".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Trr)
        },
    )
    .unwrap();
    for step in 0..3 {
        writer
            .write_frame(populated_frame(&topology, step as f64, step).view(&topology))
            .unwrap();
    }
    let bytes = writer.finish().unwrap().into_inner();
    let expected = support::read_all(
        &mut TrrReader::new(Cursor::new(bytes.clone()), Arc::clone(&topology)).unwrap(),
    );
    assert_eq!(
        expected
            .iter()
            .map(|frame| frame.step())
            .collect::<Vec<_>>(),
        [Some(0), Some(1), Some(2)]
    );
    let mut indexed =
        IndexedTrrReader::new(support::cursor_after_leading_bytes(&bytes), topology).unwrap();
    support::assert_indexes_every_frame_from_its_start(&mut indexed, &expected);
}

#[test]
fn format_agnostic_trr_metadata_tracks_mixed_precision_sequentially_and_indexed() {
    let topology = topology();
    let mut combined = Vec::new();
    for (precision, shift, step) in [
        (TrrScalarPrecision::Float32, 0.0, 0),
        (TrrScalarPrecision::Float64, 1.0, 1),
    ] {
        let mut writer = TrrWriter::new_with(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            &TrajectoryWriteOptions {
                source_label: Some("mixed-metadata.trr".into()),
                ..TrajectoryWriteOptions::from(TrrWriteOptions {
                    precision,
                    ..Default::default()
                })
            },
        )
        .unwrap();
        writer
            .write_frame(populated_frame(&topology, shift, step).view(&topology))
            .unwrap();
        combined.extend(writer.finish().unwrap().into_inner());
    }
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let path: PathBuf = std::env::temp_dir().join(format!(
        "kekule-mixed-metadata-{}-{nonce}.trr",
        std::process::id()
    ));
    fs::write(&path, combined).unwrap();
    let options = TrajectoryOpenOptions {
        format_hint: TrajectoryFormatHint::Explicit(kekule_traj::TrajectoryFormat::Trr),
        ..Default::default()
    };

    let mut sequential = open_trajectory_with(&path, Arc::clone(&topology), &options).unwrap();
    assert_eq!(
        sequential.metadata().coordinate_encoding,
        CoordinateEncoding::Lossless {
            precision: ScalarPrecision::Float32
        }
    );
    let mut destination = Geometry::default();
    assert!(sequential.read_next(&mut destination).unwrap());
    assert_eq!(
        sequential.metadata().coordinate_encoding,
        CoordinateEncoding::Lossless {
            precision: ScalarPrecision::Float32
        }
    );
    assert!(sequential.read_next(&mut destination).unwrap());
    assert_eq!(
        sequential.metadata().coordinate_encoding,
        CoordinateEncoding::Lossless {
            precision: ScalarPrecision::Mixed
        }
    );

    let indexed =
        open_indexed_trajectory_with(&path, Arc::clone(&topology), &options.into()).unwrap();
    assert_eq!(
        indexed.metadata().coordinate_encoding,
        CoordinateEncoding::Lossless {
            precision: ScalarPrecision::Mixed
        }
    );
    fs::remove_file(path).unwrap();
}

#[test]
fn independently_generated_mdanalysis_trr_preserves_all_supported_fields() {
    let topology = topology();
    let fixture = include_bytes!("../../fixtures/traj/mdanalysis-2.9.0-three-atoms.trr");
    let digest = Sha256::digest(fixture);
    let actual_digest = digest
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect::<String>();
    assert_eq!(
        actual_digest,
        "ff960f93b192e71f9b8962a7f8fe70c0aae23fd842e15aa65f3d3fd26a6b07c0"
    );
    let mut reader = TrrReader::new_with(
        Cursor::new(fixture),
        Arc::clone(&topology),
        &TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("mdanalysis-2.9.0-three-atoms.trr".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut buffer = super::blank(&topology);
    assert!(reader.read_next(&mut buffer).unwrap());
    assert_xs_close(&buffer, &[0.0, 0.3, 0.6]);
    assert!(buffer.cell().is_some());
    assert!(buffer.velocities().is_some());
    assert!(buffer.forces().is_some());
    assert_eq!(buffer.step(), Some(0));
    assert_eq!(
        buffer.properties().owner().get(&lambda_key()),
        Some(&lambda(0.125))
    );
    assert!(reader.read_next(&mut buffer).unwrap());
    assert_xs_close(&buffer, &[0.1, 0.4, 0.7]);
    assert_eq!(buffer.step(), Some(1));
    assert_eq!(
        buffer.properties().owner().get(&lambda_key()),
        Some(&lambda(0.25))
    );
    assert!(!reader.read_next(&mut buffer).unwrap());
}

/// A single-precision TRR frame of three atoms at `step`, with a box of
/// `cell` values, positions when `positions`, and velocities when
/// `velocities`; position and velocity component `i` of the frame is
/// `step + i`.
fn raw_frame(step: i32, cell: Option<[f32; 9]>, positions: bool, velocities: bool) -> Vec<u8> {
    let vectors = 3 * 3 * 4;
    let block = |present: bool, size: i32| if present { size } else { 0 };
    // The sizes of the input record, energy, box, virial, pressure,
    // topology, symbol, position, velocity, and force blocks.
    let sizes = [
        0,
        0,
        block(cell.is_some(), 36),
        0,
        0,
        0,
        0,
        block(positions, vectors),
        block(velocities, vectors),
        0,
    ];
    let mut bytes = Vec::new();
    for value in [1993_i32, 13, 12] {
        bytes.extend_from_slice(&value.to_be_bytes());
    }
    bytes.extend_from_slice(b"GMX_trn_file");
    // The block sizes, the atom count, the step, and no energy terms.
    for value in sizes.into_iter().chain([3, step, 0]) {
        bytes.extend_from_slice(&value.to_be_bytes());
    }
    for value in [step as f32, 0.0] {
        bytes.extend_from_slice(&value.to_be_bytes());
    }
    for value in cell.into_iter().flatten() {
        bytes.extend_from_slice(&value.to_be_bytes());
    }
    for present in [positions, velocities] {
        if present {
            for component in 0..9 {
                bytes.extend_from_slice(&(step as f32 + component as f32).to_be_bytes());
            }
        }
    }
    bytes
}

#[test]
fn trr_zero_box_reads_as_a_frame_without_a_cell_under_the_no_cell_policy() {
    // GROMACS mdrun writes a box of zeros into every frame of a run without
    // periodic boundaries.
    let topology = topology();
    let mut bytes = raw_frame(0, Some([0.0; 9]), true, false);
    bytes.extend(raw_frame(1, None, true, false));

    let mut strict = TrrReader::new_with(
        Cursor::new(bytes.clone()),
        Arc::clone(&topology),
        &TrajectoryOpenOptions {
            source_label: Some("zero-box.trr".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut buffer = Geometry::default();
    let error = strict.read_next(&mut buffer).unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::UnsupportedVariant)
    );
    assert!(error.to_string().contains("The box is a zero matrix."));

    let options = TrajectoryOpenOptions::from(TrrReadOptions {
        zero_box: ZeroBoxPolicy::NoCell,
        ..Default::default()
    });
    let mut reader = TrrReader::new_with(
        Cursor::new(bytes.clone()),
        Arc::clone(&topology),
        &options.clone(),
    )
    .unwrap();
    let mut buffer = Geometry::default();
    assert!(reader.read_next(&mut buffer).unwrap());
    assert!(buffer.cell().is_none());
    assert!(reader.read_next(&mut buffer).unwrap());
    assert!(!reader.read_next(&mut buffer).unwrap());

    let mut indexed = IndexedTrrReader::new_with(Cursor::new(bytes), topology, &options).unwrap();
    assert_eq!(indexed.frame_count(), Some(2));
    indexed.read_frame(0, &mut buffer).unwrap();
    assert!(buffer.cell().is_none());
}

#[test]
fn trr_frames_without_positions_are_skipped_when_the_options_report_them() {
    // With nstvout below nstxout, GROMACS writes frames of velocities alone
    // between the frames with positions.
    let topology = topology();
    let mut bytes = raw_frame(0, None, true, true);
    for step in [5, 10] {
        bytes.extend(raw_frame(step, None, false, true));
    }
    bytes.extend(raw_frame(15, None, true, true));
    bytes.extend(raw_frame(20, None, false, true));

    let mut strict = TrrReader::new_with(
        Cursor::new(bytes.clone()),
        Arc::clone(&topology),
        &TrajectoryOpenOptions {
            source_label: Some("velocities.trr".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut buffer = Geometry::default();
    assert!(strict.read_next(&mut buffer).unwrap());
    let error = strict.read_next(&mut buffer).unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::UnsupportedVariant)
    );
    assert_eq!(error.frame(), Some(1));
    assert!(error.to_string().contains("The frame has no positions."));
    let leading = raw_frame(5, None, false, true);
    assert_eq!(
        codec_kind(&TrrReader::new(Cursor::new(leading), Arc::clone(&topology)).unwrap_err()),
        Some(TrajectoryIoErrorKind::UnsupportedVariant)
    );

    let options = TrajectoryOpenOptions::from(TrrReadOptions {
        frames_without_positions: UnsupportedContent::Report,
        ..Default::default()
    });
    let mut reader = TrrReader::new_with(
        Cursor::new(bytes.clone()),
        Arc::clone(&topology),
        &options.clone(),
    )
    .unwrap();
    let mut steps = Vec::new();
    let mut velocities = Vec::new();
    while reader.read_next(&mut buffer).unwrap() {
        let view = buffer.view(&topology);
        steps.push(view.step().unwrap());
        velocities.push(view.velocities().unwrap().values()[0].y);
    }
    assert_eq!(steps, [0, 15]);
    // Each frame keeps its own velocities: component 1 is the step plus 1.
    assert!((velocities[1] / velocities[0] - 16.0).abs() < 1e-9);

    let mut indexed = IndexedTrrReader::new_with(
        Cursor::new(bytes.clone()),
        Arc::clone(&topology),
        &options.clone(),
    )
    .unwrap();
    assert_eq!(indexed.frame_count(), Some(2));
    indexed.read_frame(1, &mut buffer).unwrap();
    assert_eq!(buffer.step(), Some(15));
    indexed.read_frame(0, &mut buffer).unwrap();
    assert_eq!(buffer.step(), Some(0));

    // The open report counts the frames skipped, those after the last
    // frame with positions included.
    let path = std::env::temp_dir().join(format!(
        "kekule-trr-without-positions-{}.trr",
        std::process::id()
    ));
    fs::write(&path, &bytes).unwrap();
    let reader = open_indexed_trajectory_with(&path, Arc::clone(&topology), &options.into());
    fs::remove_file(&path).unwrap();
    let reader = reader.unwrap();
    assert_eq!(reader.frame_count(), Some(2));
    assert!(reader
        .open_report()
        .notes
        .contains(&TrajectoryOpenNote::TrrFramesWithoutPositions(3)));
}

#[test]
fn trr_frames_without_positions_count_against_the_frame_limit() {
    let topology = topology();
    let mut bytes = Vec::new();
    for step in 0..3 {
        bytes.extend(raw_frame(step, None, false, true));
    }
    let third_offset = 2 * raw_frame(0, None, false, true).len() as u64;
    bytes.extend(raw_frame(3, None, true, true));
    let options = |max_frames| TrajectoryOpenOptions {
        limits: TrajectoryIoLimits {
            max_frames,
            ..Default::default()
        },
        ..TrajectoryOpenOptions::from(TrrReadOptions {
            frames_without_positions: UnsupportedContent::Report,
            ..Default::default()
        })
    };

    // Four frames in the file fit a limit of four.
    let mut reader = TrrReader::new_with(
        Cursor::new(bytes.clone()),
        Arc::clone(&topology),
        &options(4),
    )
    .unwrap();
    let mut buffer = Geometry::default();
    assert!(reader.read_next(&mut buffer).unwrap());
    assert!(!reader.read_next(&mut buffer).unwrap());
    let mut indexed = IndexedTrrReader::new_with(
        Cursor::new(bytes.clone()),
        Arc::clone(&topology),
        &options(4),
    )
    .unwrap();
    assert_eq!(indexed.frame_count(), Some(1));
    indexed.read_frame(0, &mut buffer).unwrap();
    assert_eq!(buffer.step(), Some(3));

    // With a limit of two, both readers stop before the third frame.
    let (stream, control) = GuardedCursor::new(bytes.clone(), third_offset);
    let mut reader = TrrReader::new_with(stream, Arc::clone(&topology), &options(2)).unwrap();
    assert_eq!(
        codec_kind(&reader.read_next(&mut buffer).unwrap_err()),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
    assert!(!control.violated());
    let (stream, control) = GuardedCursor::new(bytes, third_offset);
    let error = IndexedTrrReader::new_with(stream, Arc::clone(&topology), &options(2))
        .err()
        .unwrap();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
    assert!(!control.violated());
}

fn skipping_options() -> TrajectoryOpenOptions {
    TrajectoryOpenOptions::from(TrrReadOptions {
        frames_without_positions: UnsupportedContent::Report,
        ..Default::default()
    })
}

#[test]
fn trr_frames_without_positions_after_a_full_index_need_no_entry() {
    let topology = topology();
    let mut bytes = raw_frame(0, None, true, true);
    bytes.extend(raw_frame(5, None, false, true));
    let options = TrajectoryOpenOptions {
        limits: TrajectoryIoLimits {
            max_index_entries: 1,
            ..Default::default()
        },
        ..skipping_options()
    };
    let path =
        std::env::temp_dir().join(format!("kekule-trr-full-index-{}.trr", std::process::id()));
    fs::write(&path, &bytes).unwrap();
    let reader =
        open_indexed_trajectory_with(&path, Arc::clone(&topology), &options.clone().into());
    fs::remove_file(&path).unwrap();
    let reader = reader.unwrap();
    assert_eq!(reader.frame_count(), Some(1));
    assert!(reader
        .open_report()
        .notes
        .contains(&TrajectoryOpenNote::TrrFramesWithoutPositions(1)));

    // A further frame with positions needs the entry the index lacks.
    bytes.extend(raw_frame(10, None, true, true));
    let error = IndexedTrrReader::new_with(Cursor::new(bytes), Arc::clone(&topology), &options)
        .err()
        .unwrap();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
}

#[test]
fn a_cancelled_trr_scan_stops_in_frames_without_positions() {
    let topology = topology();
    let mut bytes = raw_frame(0, None, true, true);
    for step in 1..4 {
        bytes.extend(raw_frame(step, None, false, true));
    }
    let path = std::env::temp_dir().join(format!(
        "kekule-trr-cancelled-skip-{}.trr",
        std::process::id()
    ));
    fs::write(&path, &bytes).unwrap();
    // The scan polls before frame 0 and after it. The third poll follows
    // the first frame it skips.
    let polls = Arc::new(AtomicUsize::new(0));
    let counted = Arc::clone(&polls);
    let cancellation = Cancellation::new(move || counted.fetch_add(1, Ordering::Relaxed) >= 2);
    let cancelled = open_indexed_trajectory_with(
        &path,
        Arc::clone(&topology),
        &IndexedOpenOptions {
            open: skipping_options(),
            cancellation: Some(cancellation),
            ..Default::default()
        },
    );
    let never = Cancellation::new(|| false);
    let finished = open_indexed_trajectory_with(
        &path,
        Arc::clone(&topology),
        &IndexedOpenOptions {
            open: skipping_options(),
            cancellation: Some(never),
            ..Default::default()
        },
    );
    fs::remove_file(&path).unwrap();
    let error = cancelled.err().unwrap();
    assert_eq!(error.kind(), TrajectoryIoErrorKind::Cancelled);
    assert_eq!(error.operation(), Some(TrajectoryIoOperation::Index));
    assert_eq!(polls.load(Ordering::Relaxed), 3);
    assert_eq!(finished.unwrap().frame_count(), Some(1));
}

#[test]
fn a_growing_trr_with_a_full_index_keeps_an_unfinished_tail_pending() {
    let topology = topology();
    let complete = raw_frame(0, None, true, true);
    let tail = raw_frame(5, None, false, true);
    let options = TrajectoryOpenOptions {
        growing: true,
        limits: TrajectoryIoLimits {
            max_index_entries: 1,
            ..Default::default()
        },
        ..skipping_options()
    };
    let path = std::env::temp_dir().join(format!(
        "kekule-trr-growing-full-{}.trr",
        std::process::id()
    ));
    // The tail ends inside its header, then inside its velocities.
    let mut opened = Vec::new();
    for cut in [8, tail.len() - 4] {
        let mut bytes = complete.clone();
        bytes.extend(&tail[..cut]);
        fs::write(&path, &bytes).unwrap();
        let reader =
            open_indexed_trajectory_with(&path, Arc::clone(&topology), &options.clone().into());
        opened.push((
            cut,
            reader.map(|reader| (reader.frame_count(), reader.pending_byte_count())),
        ));
    }
    fs::remove_file(&path).unwrap();
    for (cut, opened) in opened {
        assert_eq!(opened.unwrap(), (Some(1), cut as u64), "{cut}");
    }
}

#[test]
fn a_trr_reopened_from_its_index_keeps_the_frames_without_positions_it_covers() {
    let topology = topology();
    let mut bytes = raw_frame(0, None, true, true);
    bytes.extend(raw_frame(5, None, false, true));
    bytes.extend(raw_frame(10, None, true, true));
    let limited = |max_frames| TrajectoryOpenOptions {
        limits: TrajectoryIoLimits {
            max_frames,
            ..Default::default()
        },
        ..skipping_options()
    };
    let path = std::env::temp_dir().join(format!("kekule-trr-reopened-{}.trr", std::process::id()));
    fs::write(&path, &bytes).unwrap();
    let index = open_indexed_trajectory_with(&path, Arc::clone(&topology), &limited(3).into())
        .unwrap()
        .to_frame_index()
        .to_bytes();
    let reopen = |options: TrajectoryOpenOptions| {
        open_indexed_trajectory_with(
            &path,
            Arc::clone(&topology),
            &TrajectoryOpenOptions {
                frame_index: Some(index.as_slice().into()),
                ..options
            }
            .into(),
        )
    };
    // The reopened reader notes the skipped frame and reads the frame after it.
    let reopened = reopen(limited(3)).map(|mut reader| {
        let noted = reader
            .open_report()
            .notes
            .contains(&TrajectoryOpenNote::TrrFramesWithoutPositions(1));
        let mut buffer = Geometry::default();
        let read = reader.read_frame(1, &mut buffer).map(|_| buffer.step());
        (noted, read.ok().flatten())
    });
    // Options that reject frames without positions refuse the index, and a
    // limit below the three frames it covers refuses it as it fails a scan.
    let strict = reopen(TrajectoryOpenOptions::default()).err();
    let covered = [
        open_indexed_trajectory_with(&path, Arc::clone(&topology), &limited(2).into()).err(),
        reopen(limited(2)).err(),
    ];
    // A frame appended past the limit fails the reopen as it fails a scan.
    bytes.extend(raw_frame(15, None, true, true));
    fs::write(&path, &bytes).unwrap();
    let scanned =
        open_indexed_trajectory_with(&path, Arc::clone(&topology), &limited(3).into()).err();
    let grown = reopen(limited(3)).err();
    fs::remove_file(&path).unwrap();
    assert_eq!(reopened.unwrap(), (true, Some(10)));
    let strict = strict.unwrap();
    assert_eq!(strict.kind(), TrajectoryIoErrorKind::UnsupportedVariant);
    assert!(strict
        .to_string()
        .contains("covers 1 frames without positions"));
    for error in covered.into_iter().chain([scanned, grown]) {
        assert_eq!(
            error.map(|error| error.kind()),
            Some(TrajectoryIoErrorKind::LimitExceeded)
        );
    }
}

#[test]
fn a_shared_indexed_trr_trajectory_refreshes_with_the_frames_its_index_skipped() {
    // A clone of the trajectory shares its reader, so the refresh forks one.
    let topology = topology();
    let mut bytes = raw_frame(0, None, false, true);
    bytes.extend(raw_frame(5, None, true, true));
    let path =
        std::env::temp_dir().join(format!("kekule-trr-shared-set-{}.trr", std::process::id()));
    fs::write(&path, &bytes).unwrap();
    let options = TrajectoryOpenOptions {
        growing: true,
        limits: TrajectoryIoLimits {
            max_frames: 2,
            ..Default::default()
        },
        ..skipping_options()
    };
    let mut trajectory =
        open_indexed_trajectory_with(&path, Arc::clone(&topology), &options.into())
            .map(IndexedFileTrajectoryReader::into_indexed_trajectory)
            .unwrap();
    let shared = trajectory.clone();
    bytes.extend(raw_frame(10, None, true, true));
    fs::write(&path, &bytes).unwrap();
    let refreshed = trajectory.refresh();
    drop((trajectory, shared));
    fs::remove_file(&path).unwrap();
    assert_eq!(
        refreshed.err().map(|error| error.kind()),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
}

#[test]
fn trr_steps_read_as_the_unsigned_low_32_bits_gromacs_writes() {
    let topology = topology();
    let mut bytes = raw_frame(i32::MAX, None, true, false);
    bytes.extend(raw_frame(i32::MIN, None, true, false));
    bytes.extend(raw_frame(-1, None, true, false));
    let mut reader = TrrReader::new(Cursor::new(bytes), Arc::clone(&topology)).unwrap();
    let mut buffer = Geometry::default();
    let mut steps = Vec::new();
    while reader.read_next(&mut buffer).unwrap() {
        steps.push(buffer.step().unwrap());
    }
    assert_eq!(steps, [(1 << 31) - 1, 1 << 31, u64::from(u32::MAX)]);

    for (step, written) in [(u64::from(u32::MAX), Some(-1_i32)), (1 << 32, None)] {
        let frame = populated_frame(&topology, 0.0, step);
        let mut writer = TrrWriter::new_with(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            &TrajectoryWriteOptions::from(TrrWriteOptions::default()),
        )
        .unwrap();
        match written {
            Some(written) => {
                writer.write_frame(frame.view(&topology)).unwrap();
                let bytes = writer.finish().unwrap().into_inner();
                // The step follows the version string and ten block sizes.
                let at = 12 + 12 + 40 + 4;
                assert_eq!(
                    i32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()),
                    written
                );
            }
            None => assert_eq!(
                codec_kind(&writer.write_frame(frame.view(&topology)).unwrap_err()),
                Some(TrajectoryIoErrorKind::NegativeOrUnrepresentableStep)
            ),
        }
    }
}

#[test]
fn trr_writer_refuses_cells_outside_the_gromacs_orientation() {
    let topology = topology();
    let mut frame = populated_frame(&topology, 0.0, 0);
    // The cell of the populated frame turned by 90 degrees about z.
    frame.set_cell(Some(
        PeriodicCell::new(
            [
                Vector3::new(0.0, 2.0, 0.0),
                Vector3::new(-2.1, 0.2, 0.0),
                Vector3::new(-0.4, 0.3, 2.2),
            ],
            [true; 3],
        )
        .unwrap(),
    ));
    let mut writer = TrrWriter::new_with(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        &TrajectoryWriteOptions {
            source_label: Some("rotated.trr".into()),
            ..TrajectoryWriteOptions::from(TrrWriteOptions::default())
        },
    )
    .unwrap();
    let error = writer.write_frame(frame.view(&topology)).unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::UnsupportedVariant)
    );
    assert!(writer.writer().get_ref().is_empty());
}
