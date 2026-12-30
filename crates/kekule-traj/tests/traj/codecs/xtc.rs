use std::io::Cursor;
use std::sync::Arc;

use kekule::diagnostics::GeometryField;
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::properties::{PropertyKey, PropertyValue};
use kekule::topology::Topology;
use kekule::units::Time;
use kekule_traj::io::xtc::{
    IndexedXtcReader, XtcMagic, XtcReadOptions, XtcReader, XtcWriteOptions, XtcWriter,
};
use kekule_traj::io::{
    TrajectoryIoLimits, TrajectoryOpenOptions, TrajectoryWriteOptions, ZeroBoxPolicy,
};
use kekule_traj::{
    SeekableTrajectoryReader, TrajectoryFormat, TrajectoryIoErrorKind, TrajectoryIoOperation,
    TrajectoryReader, TrajectoryWriter,
};
use sha2::{Digest, Sha256};

use crate::support;
use crate::support::FrameExt as _;
use kekule::structure::Geometry;
use support::{
    buffer_snapshot, codec_error, codec_kind, linear_carbon_topology as topology, seen,
    x_coordinates as x_values, Frame, GuardedCursor, RestoreSeekFailure,
};

fn source_frame(topology: &Arc<Topology>, shift: f64, step: u64) -> Geometry {
    let mut frame = super::blank(topology);
    let positions = (0..topology.atom_count())
        .map(|index| {
            let index = index as f64;
            Point3::new(
                0.1 * index + shift,
                0.2 * index + shift,
                0.3 * index + shift,
            )
        })
        .collect::<Vec<_>>();
    frame.set_positions(&positions).unwrap();
    frame.set_cell(Some(
        PeriodicCell::new(
            [
                Vector3::new(2.0, 0.0, 0.0),
                Vector3::new(0.1, 2.1, 0.0),
                Vector3::new(0.2, 0.3, 2.2),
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
}

fn assert_x_close(buffer: &Geometry, expected: &[f64], tolerance: f64) {
    let actual = x_values(buffer);
    assert_eq!(actual.len(), expected.len());
    for (actual, expected) in actual.into_iter().zip(expected) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{actual} differs from {expected}"
        );
    }
}

fn encoded(atom_count: usize, magic: XtcMagic) -> (Arc<Topology>, Vec<u8>) {
    let topology = topology(atom_count);
    let options = XtcWriteOptions {
        magic,
        precision: 1000.0,
        ..Default::default()
    };
    let mut writer = XtcWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions {
            source_label: Some("memory.xtc".into()),
            ..TrajectoryWriteOptions::from(options)
        },
    )
    .unwrap();
    let first = source_frame(&topology, 0.0, 4);
    let second = source_frame(&topology, 0.01, 5);
    writer.write_frame(first.view(&topology)).unwrap();
    writer.write_frame(second.view(&topology)).unwrap();
    (topology, writer.finish().unwrap().into_inner())
}

fn encoded_frame(
    topology: &Arc<Topology>,
    magic: XtcMagic,
    precision: f32,
    shift: f64,
    step: u64,
) -> Vec<u8> {
    let options = XtcWriteOptions {
        magic,
        precision,
        ..Default::default()
    };
    let mut writer = XtcWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(topology),
        TrajectoryWriteOptions {
            source_label: Some("one-frame.xtc".into()),
            ..TrajectoryWriteOptions::from(options)
        },
    )
    .unwrap();
    writer
        .write_frame(source_frame(topology, shift, step).view(topology))
        .unwrap();
    writer.finish().unwrap().into_inner()
}

#[test]
fn xtc_rejects_cells_degenerate_after_f32_rounding_before_appending_bytes() {
    let topology = topology(4);
    let mut writer = XtcWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions {
            source_label: Some("box-rounding.xtc".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Xtc)
        },
    )
    .unwrap();
    let mut frame = source_frame(&topology, 0.0, 0);
    let valid_cell = frame.cell().copied();
    writer.write_frame(frame.view(&topology)).unwrap();
    let before = writer.writer().clone();
    frame.set_cell(Some(
        PeriodicCell::new(
            [
                Vector3::new(1.0, 0.0, 0.0),
                Vector3::new(0.0, 1.0, 0.0),
                // Just above the smallest volume a cell may have; f32
                // rounds it to that volume.
                Vector3::new(0.0, 0.0, f64::EPSILON * (1.0 + 2.0_f64.powi(-30))),
            ],
            [true; 3],
        )
        .unwrap(),
    ));
    assert_eq!(
        writer.write_frame(frame.view(&topology)).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::InvalidFrame,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Xtc,
            "box-rounding.xtc",
            None,
            "The cell does not fit single precision.",
        )
        .with_source("The periodic cell is invalid."))
    );
    assert_eq!(writer.writer(), &before);
    frame.set_cell(valid_cell);
    frame.set_step(Some(1));
    writer.write_frame(frame.view(&topology)).unwrap();
    let mut reader = XtcReader::new(
        Cursor::new(writer.finish().unwrap().into_inner()),
        topology,
        XtcReadOptions::default(),
    )
    .unwrap();
    let mut destination = Geometry::default();
    for step in [0, 1] {
        assert!(reader.read_next(&mut destination).unwrap());
        assert_eq!(destination.step(), Some(step));
        assert!(destination.cell().is_some());
    }
    assert!(!reader.read_next(&mut destination).unwrap());
}

#[test]
fn xtc_aggregate_scratch_is_bounded_for_small_compressed_and_indexed_reads() {
    for atom_count in [4, 12] {
        for magic in [XtcMagic::Xtc1995, XtcMagic::Xtc2023] {
            let topology = topology(atom_count);
            let mut combined = Vec::new();
            let mut raw_sizes = Vec::new();
            for step in 0..3 {
                let mut frame = source_frame(&topology, step as f64 * 0.01, step);
                if step == 1 {
                    frame
                        .set_positions(
                            &(0..atom_count)
                                .map(|i| {
                                    Point3::new(
                                        (i * 37 % 101) as f64,
                                        (i * 53 % 97) as f64,
                                        (i * 71 % 89) as f64,
                                    )
                                })
                                .collect::<Vec<_>>(),
                        )
                        .unwrap();
                }
                let mut writer = XtcWriter::new(
                    Cursor::new(Vec::new()),
                    Arc::clone(&topology),
                    TrajectoryWriteOptions {
                        source_label: Some("scratch.xtc".into()),
                        ..TrajectoryWriteOptions::from(XtcWriteOptions {
                            magic,
                            ..Default::default()
                        })
                    },
                )
                .unwrap();
                writer.write_frame(frame.view(&topology)).unwrap();
                let bytes = writer.finish().unwrap().into_inner();
                let raw_size = if atom_count <= 9 {
                    atom_count * 12
                } else {
                    match magic {
                        XtcMagic::Xtc1995 => {
                            u32::from_be_bytes(bytes[88..92].try_into().unwrap()) as usize
                        }
                        XtcMagic::Xtc2023 => {
                            usize::try_from(u64::from_be_bytes(bytes[88..96].try_into().unwrap()))
                                .unwrap()
                        }
                    }
                };
                raw_sizes.push(raw_size);
                combined.extend(bytes);
            }
            let dense_bytes =
                atom_count * (std::mem::size_of::<Point3>() + 3 * std::mem::size_of::<f32>());
            let first_total = dense_bytes + raw_sizes[0];
            let total = dense_bytes + raw_sizes.iter().max().unwrap();
            let options = |limit| TrajectoryOpenOptions {
                limits: TrajectoryIoLimits {
                    max_scratch_bytes: limit,
                    ..Default::default()
                },
                ..Default::default()
            };
            let open = |limit| {
                XtcReader::new(
                    Cursor::new(combined.clone()),
                    Arc::clone(&topology),
                    options(limit),
                )
            };
            let open_indexed = |limit| {
                IndexedXtcReader::new(
                    Cursor::new(combined.clone()),
                    Arc::clone(&topology),
                    options(limit),
                )
            };
            let payload_start = if atom_count <= 9 {
                56
            } else if magic == XtcMagic::Xtc1995 {
                92
            } else {
                96
            };
            let (stream, control) = GuardedCursor::new(combined.clone(), payload_start);
            let error = XtcReader::new(stream, Arc::clone(&topology), options(first_total - 1))
                .err()
                .unwrap();
            assert_eq!(
                codec_kind(&error),
                Some(TrajectoryIoErrorKind::LimitExceeded)
            );
            assert!(!control.violated(), "over-budget payload must not be read");

            let mut sequential = open(total).unwrap();
            let mut destination = Geometry::default();
            let mut expected = Vec::new();
            while sequential.read_next(&mut destination).unwrap() {
                expected.push(Frame::of(&destination));
            }
            if atom_count > 9 {
                assert!(
                    raw_sizes[1] > raw_sizes[0],
                    "the second compressed payload exercises capacity growth"
                );
                let mut bounded = open(total - 1).unwrap();
                assert!(bounded.read_next(&mut destination).unwrap());
                let before = buffer_snapshot(&destination);
                assert_eq!(
                    codec_kind(&bounded.read_next(&mut destination).unwrap_err()),
                    Some(TrajectoryIoErrorKind::LimitExceeded)
                );
                assert_eq!(buffer_snapshot(&destination), before);
                assert_eq!(
                    codec_kind(&open_indexed(total - 1).err().unwrap()),
                    Some(TrajectoryIoErrorKind::LimitExceeded)
                );
            }
            let mut indexed = open_indexed(total).unwrap();
            // A smaller frame follows the largest payload, so its retained raw
            // capacity still counts. Random reads must not duplicate any array
            // or reuse cached coordinates for the wrong pending frame.
            for (random, next) in [(1, 0), (0, 1), (1, 2)] {
                indexed.read_frame(random, &mut destination).unwrap();
                assert_eq!(Frame::of(&destination), expected[random]);
                assert!(indexed.read_next(&mut destination).unwrap());
                assert_eq!(Frame::of(&destination), expected[next]);
            }
            indexed.read_frame(0, &mut destination).unwrap();
            assert!(!indexed.read_next(&mut destination).unwrap());
        }
    }
}

#[test]
fn indexed_xtc_rejects_changed_metadata_when_refreshing_a_pending_frame() {
    let (topology, bytes) = encoded(4, XtcMagic::Xtc1995);
    let stream = support::SharedCursor::new(bytes);
    let mut reader =
        IndexedXtcReader::new(stream.clone(), topology, XtcReadOptions::default()).unwrap();
    let mut destination = Geometry::default();
    // Indexing cached the first frame's original box. Random access replaces
    // its coordinate cache; the pending sequential frame must be revalidated.
    reader.read_frame(1, &mut destination).unwrap();
    stream.overwrite(16, &3.0_f32.to_be_bytes());
    let before = buffer_snapshot(&destination);
    assert!(reader.read_next(&mut destination).is_err());
    assert_eq!(buffer_snapshot(&destination), before);
}

#[test]
fn indexed_xtc_addresses_frames_from_the_stream_position_it_was_opened_at() {
    // Ten atoms take the compressed path, whose frames vary in length.
    let topology = topology(10);
    let mut writer = XtcWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions {
            source_label: Some("memory.xtc".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Xtc)
        },
    )
    .unwrap();
    for step in 0..3 {
        writer
            .write_frame(source_frame(&topology, 0.5 * step as f64, step).view(&topology))
            .unwrap();
    }
    let bytes = writer.finish().unwrap().into_inner();
    let expected = support::read_all(
        &mut XtcReader::new(
            Cursor::new(bytes.clone()),
            Arc::clone(&topology),
            XtcReadOptions::default(),
        )
        .unwrap(),
    );
    assert_eq!(
        expected
            .iter()
            .map(|frame| frame.step())
            .collect::<Vec<_>>(),
        [Some(0), Some(1), Some(2)]
    );
    let mut indexed = IndexedXtcReader::new(
        support::cursor_after_leading_bytes(&bytes),
        topology,
        XtcReadOptions::default(),
    )
    .unwrap();
    support::assert_indexes_every_frame_from_its_start(&mut indexed, &expected);
}

#[test]
fn xtc_round_trips_small_and_compressed_frames_with_both_magic_variants() {
    for (atom_count, magic) in [
        (3, XtcMagic::Xtc1995),
        (12, XtcMagic::Xtc1995),
        (12, XtcMagic::Xtc2023),
    ] {
        let (topology, bytes) = encoded(atom_count, magic);
        let mut reader = XtcReader::new(
            Cursor::new(bytes.clone()),
            Arc::clone(&topology),
            TrajectoryOpenOptions {
                limits: TrajectoryIoLimits::default(),
                source_label: Some("memory.xtc".into()),
                ..Default::default()
            },
        )
        .unwrap();
        let mut destination = super::blank(&topology);
        let pointer = destination.positions().values().as_ptr();
        assert!(reader.read_next(&mut destination).unwrap());
        let expected = (0..atom_count)
            .map(|index| 0.1 * index as f64)
            .collect::<Vec<_>>();
        assert_x_close(&destination, &expected, 0.0011);
        assert_eq!(destination.step(), Some(4));
        assert_eq!(destination.time().unwrap().as_ps(), 1.0);
        assert!(destination.cell().is_some());
        assert!(reader.read_next(&mut destination).unwrap());
        let expected = (0..atom_count)
            .map(|index| 0.1 * index as f64 + 0.01)
            .collect::<Vec<_>>();
        assert_x_close(&destination, &expected, 0.0011);
        assert_eq!(destination.positions().values().as_ptr(), pointer);
        assert!(!reader.read_next(&mut destination).unwrap());

        let mut indexed = IndexedXtcReader::new(
            Cursor::new(bytes),
            Arc::clone(&topology),
            TrajectoryOpenOptions {
                limits: TrajectoryIoLimits::default(),
                source_label: Some("memory.xtc".into()),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(indexed.frame_count(), Some(2));
        indexed.read_frame(1, &mut destination).unwrap();
        assert_x_close(&destination, &expected, 0.0011);
        assert!(indexed.read_next(&mut destination).unwrap());
        let expected = (0..atom_count)
            .map(|index| 0.1 * index as f64)
            .collect::<Vec<_>>();
        assert_x_close(&destination, &expected, 0.0011);
    }
}

#[test]
fn xtc_round_trips_frames_whose_packed_integers_exceed_64_bits() {
    // At 2^14 per nm, spans of 660 nm give axis sizes near 2^23.4, so a
    // packed coordinate needs 71 bits; atoms 155 nm apart start the delta
    // size at magic index 65, so run deltas need 65 bits or more. Powers of
    // two keep scaling and decoding exact.
    let topology = topology(12);
    let positions = (0..12)
        .map(|atom| {
            let atom = f64::from(atom);
            Point3::new(60.0 * atom, 45.0 * atom + 7.0, 600.0 - 50.0 * atom)
        })
        .collect::<Vec<_>>();
    let mut frame = source_frame(&topology, 0.0, 3);
    frame.set_positions(&positions.clone()).unwrap();
    for magic in [XtcMagic::Xtc1995, XtcMagic::Xtc2023] {
        let options = XtcWriteOptions {
            magic,
            precision: 16384.0,
            ..Default::default()
        };
        let mut writer = XtcWriter::new(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            TrajectoryWriteOptions {
                source_label: Some("wide.xtc".into()),
                ..TrajectoryWriteOptions::from(options)
            },
        )
        .unwrap();
        writer.write_frame(frame.view(&topology)).unwrap();
        let mut reader = XtcReader::new(
            Cursor::new(writer.finish().unwrap().into_inner()),
            Arc::clone(&topology),
            XtcReadOptions::default(),
        )
        .unwrap();
        let mut destination = Geometry::default();
        assert!(reader.read_next(&mut destination).unwrap());
        assert_eq!(
            destination.positions().values(),
            &positions[..],
            "{magic:?}"
        );
        assert!(!reader.read_next(&mut destination).unwrap());
    }
}

#[test]
fn xtc_exact_frame_and_index_limits_still_allow_clean_eof() {
    let (topology, bytes) = encoded(12, XtcMagic::Xtc1995);
    let limits = TrajectoryIoLimits {
        max_frames: 2,
        max_index_entries: 2,
        max_index_bytes: 2 * std::mem::size_of::<u64>(),
        ..Default::default()
    };
    let mut reader = XtcReader::new(
        Cursor::new(bytes.clone()),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: limits.clone(),
            source_label: Some("exact-limit.xtc".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut buffer = super::blank(&topology);
    assert!(reader.read_next(&mut buffer).unwrap());
    assert!(reader.read_next(&mut buffer).unwrap());
    assert!(!reader.read_next(&mut buffer).unwrap());

    let indexed = IndexedXtcReader::new(
        Cursor::new(bytes),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits,
            source_label: Some("exact-index-limit.xtc".into()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(indexed.frame_count(), Some(2));
}

#[test]
fn xtc_signed_xdr_counts_and_unsigned_steps_are_validated_before_private_adaptation() {
    let topology = topology(3);
    let valid = encoded_frame(&topology, XtcMagic::Xtc1995, 1000.0, 0.0, 4);

    for (range, expected_offset, label) in [
        (4..8, 4, "negative-count.xtc"),
        (52..56, 52, "negative-repeat.xtc"),
    ] {
        let mut negative = valid.clone();
        negative[range].copy_from_slice(&(-1_i32).to_be_bytes());
        let error = XtcReader::new(
            Cursor::new(negative),
            Arc::clone(&topology),
            TrajectoryOpenOptions {
                limits: TrajectoryIoLimits::default(),
                source_label: Some(label.into()),
                ..Default::default()
            },
        )
        .err()
        .unwrap();
        assert_eq!(
            codec_kind(&error),
            Some(TrajectoryIoErrorKind::InvalidHeader)
        );
        let context = error;
        assert_eq!(context.frame(), Some(0));
        assert_eq!(context.byte_offset(), Some(expected_offset));
    }

    // GROMACS writes the low 32 bits of a step from 2^31 on, which read as
    // a negative signed field.
    let mut wrapped_step = valid.clone();
    wrapped_step[8..12].copy_from_slice(&i32::MIN.to_be_bytes());
    let mut reader = XtcReader::new(
        Cursor::new(wrapped_step),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("wrapped-step.xtc".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut destination = Geometry::default();
    assert!(reader.read_next(&mut destination).unwrap());
    assert_eq!(destination.step(), Some(1 << 31));

    let mut maximum_step = valid.clone();
    maximum_step[8..12].copy_from_slice(&(-1_i32).to_be_bytes());
    let mut reader = XtcReader::new(
        Cursor::new(maximum_step),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("maximum-step.xtc".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut destination = Geometry::default();
    assert!(reader.read_next(&mut destination).unwrap());
    assert_eq!(destination.step(), Some(u64::from(u32::MAX)));

    let mut maximum_count = valid.clone();
    maximum_count[4..8].copy_from_slice(&i32::MAX.to_be_bytes());
    maximum_count[52..56].copy_from_slice(&i32::MAX.to_be_bytes());
    let error = XtcReader::new(
        Cursor::new(maximum_count),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits {
                max_atoms: i32::MAX as usize,
                ..Default::default()
            },
            source_label: Some("maximum-count.xtc".into()),
            ..Default::default()
        },
    )
    .err()
    .unwrap();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::InconsistentAtomCount)
    );

    let mut writer = XtcWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions {
            source_label: Some("signed-writer.xtc".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Xtc)
        },
    )
    .unwrap();
    let maximum = source_frame(&topology, 0.0, u64::from(u32::MAX));
    writer.write_frame(maximum.view(&topology)).unwrap();
    let bytes = writer.finish().unwrap().into_inner();
    assert_eq!(
        u32::from_be_bytes(bytes[8..12].try_into().unwrap()),
        u32::MAX
    );

    let mut writer = XtcWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions {
            source_label: Some("overflow-writer.xtc".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Xtc)
        },
    )
    .unwrap();
    let overflow = source_frame(&topology, 0.0, u64::from(u32::MAX) + 1);
    assert_eq!(
        writer.write_frame(overflow.view(&topology)).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::NegativeOrUnrepresentableStep,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Xtc,
            "overflow-writer.xtc",
            None,
            "The frame's step exceeds the 32-bit step field.",
        ))
    );
    assert!(writer.writer().get_ref().is_empty());
}

#[test]
fn indexed_xtc_restoration_failure_does_not_publish_or_change_destination() {
    let (topology, bytes) = encoded(12, XtcMagic::Xtc1995);
    let (stream, control) = RestoreSeekFailure::new(bytes);
    let mut indexed = IndexedXtcReader::new(
        stream,
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("restore-failure.xtc".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut destination = source_frame(&topology, 9.0, 99);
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
fn xtc_limits_probe_but_do_not_decode_or_consume_frame_n_plus_one() {
    let topology = topology(12);
    let options = XtcWriteOptions {
        precision: 1000.0,
        ..Default::default()
    };
    let mut writer = XtcWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions {
            source_label: Some("guarded.xtc".into()),
            ..TrajectoryWriteOptions::from(options)
        },
    )
    .unwrap();
    writer
        .write_frame(source_frame(&topology, 0.0, 0).view(&topology))
        .unwrap();
    let second_offset = writer.writer().position();
    writer
        .write_frame(source_frame(&topology, 0.01, 1).view(&topology))
        .unwrap();
    let bytes = writer.finish().unwrap().into_inner();

    let (stream, control) = GuardedCursor::new(bytes.clone(), second_offset);
    let mut reader = XtcReader::new(
        stream,
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits {
                max_frames: 1,
                ..Default::default()
            },
            source_label: Some("guarded-sequential.xtc".into()),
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
        let error = IndexedXtcReader::new(
            stream,
            Arc::clone(&topology),
            TrajectoryOpenOptions {
                limits,
                source_label: Some("guarded-index.xtc".into()),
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
fn xtc_fuzz_regression_rejects_compressed_bitstream_underflow_without_panic() {
    let topology = topology(12);
    let fuzz_artifact = [
        0x00, 0x00, 0x07, 0xcb, 0x00, 0x00, 0x00, 0x0c, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x40, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x3f, 0x0b,
        0x24, 0x21, 0x40, 0x01, 0xd2, 0x08, 0x00, 0x00, 0x00, 0x00, 0x3e, 0x44, 0x58, 0x2f, 0x3e,
        0xb0, 0x31, 0x2b, 0x40, 0x0a, 0x86, 0x3b, 0x00, 0x00, 0x00, 0x0c, 0x44, 0x7a, 0x00, 0x00,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x6e, 0x00, 0x00, 0x00, 0xdc, 0x00, 0x00, 0x01, 0x4a, 0x00, 0x00, 0x00, 0x12, 0x00, 0x00,
        0x00, 0x24, 0x70, 0x43, 0x17, 0x20, 0x13, 0x1a, 0xa1, 0x94, 0x86, 0x50, 0x26, 0x34, 0xc1,
        0x45, 0xc4, 0x00, 0x00, 0x00, 0x12, 0x00, 0x00, 0x00, 0x24, 0x70, 0x43, 0x17, 0x20, 0x13,
        0x1a, 0xa1, 0x94, 0x86, 0x50, 0x26, 0x34, 0xc1, 0x45, 0xc4, 0xa9, 0x5e, 0x88, 0x43, 0x62,
        0x74, 0xba, 0x48, 0xad, 0xe0, 0xbd, 0x96, 0xb2, 0x29, 0x66, 0xbe, 0x1a, 0x55, 0x7a, 0xaa,
        0x40,
    ];
    let error = XtcReader::new(
        Cursor::new(fuzz_artifact),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("fuzz-underflow.xtc".into()),
            ..Default::default()
        },
    )
    .expect_err("fuzz artifact must be rejected during preflight");
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::CorruptCompressedData)
    );
}

#[test]
fn xtc_preflight_rejects_header_precision_truncation_corruption_and_limits() {
    let (topology, valid) = encoded(12, XtcMagic::Xtc1995);

    let mut repeated = valid.clone();
    repeated[52..56].copy_from_slice(&11_u32.to_be_bytes());
    let error = XtcReader::new(
        Cursor::new(repeated),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("count.xtc".into()),
            ..Default::default()
        },
    )
    .err()
    .unwrap();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::InconsistentAtomCount)
    );

    let mut precision = valid.clone();
    precision[56..60].copy_from_slice(&0_f32.to_be_bytes());
    let error = XtcReader::new(
        Cursor::new(precision),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("precision.xtc".into()),
            ..Default::default()
        },
    )
    .err()
    .unwrap();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::InvalidPrecision)
    );

    let mut small_index = valid.clone();
    small_index[84..88].copy_from_slice(&73_u32.to_be_bytes());
    let error = XtcReader::new(
        Cursor::new(small_index),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("corrupt.xtc".into()),
            ..Default::default()
        },
    )
    .err()
    .unwrap();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::CorruptCompressedData)
    );

    let mut truncated = valid.clone();
    truncated.pop();
    let error = IndexedXtcReader::new(
        Cursor::new(truncated),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("truncated.xtc".into()),
            ..Default::default()
        },
    )
    .err()
    .unwrap();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::TruncatedRecord)
    );

    let limits = TrajectoryIoLimits {
        max_frame_bytes: 100,
        ..Default::default()
    };
    let error = XtcReader::new(
        Cursor::new(valid),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits,
            source_label: Some("limited.xtc".into()),
            ..Default::default()
        },
    )
    .err()
    .unwrap();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
}

#[test]
fn xtc_rejects_trailing_compressed_data_and_mixed_file_profiles() {
    let topology = topology(12);
    let mut trailing = encoded_frame(&topology, XtcMagic::Xtc1995, 1000.0, 0.0, 0);
    let payload_bytes =
        usize::try_from(u32::from_be_bytes(trailing[88..92].try_into().unwrap())).unwrap();
    let payload_start = 92;
    trailing.splice(
        payload_start + payload_bytes..payload_start + payload_bytes,
        [0_u8; 4],
    );
    trailing[88..92].copy_from_slice(&u32::try_from(payload_bytes + 4).unwrap().to_be_bytes());
    let error = XtcReader::new(
        Cursor::new(trailing),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("trailing.xtc".into()),
            ..Default::default()
        },
    )
    .err()
    .unwrap();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::CorruptCompressedData)
    );
    let context = &error;
    assert_eq!(context.frame(), Some(0));
    assert_eq!(context.byte_offset(), Some(0));

    for second in [
        encoded_frame(&topology, XtcMagic::Xtc1995, 100.0, 0.01, 1),
        encoded_frame(&topology, XtcMagic::Xtc2023, 1000.0, 0.01, 1),
    ] {
        let mut mixed = encoded_frame(&topology, XtcMagic::Xtc1995, 1000.0, 0.0, 0);
        mixed.extend(second);
        let mut reader = XtcReader::new(
            Cursor::new(mixed),
            Arc::clone(&topology),
            TrajectoryOpenOptions {
                limits: TrajectoryIoLimits::default(),
                source_label: Some("mixed-profile.xtc".into()),
                ..Default::default()
            },
        )
        .unwrap();
        let mut destination = Geometry::default();
        assert!(reader.read_next(&mut destination).unwrap());
        let before = x_values(&destination);
        let error = reader.read_next(&mut destination).unwrap_err();
        assert_eq!(
            codec_kind(&error),
            Some(TrajectoryIoErrorKind::InconsistentMetadata)
        );
        assert_eq!(x_values(&destination), before);
    }
}

#[test]
fn xtc_writer_rejects_unrepresentable_or_unpreserved_state() {
    let topology = topology(12);
    for precision in [0.0, -1.0, f32::NAN, f32::INFINITY] {
        let options = TrajectoryWriteOptions::from(XtcWriteOptions {
            precision,
            ..Default::default()
        });
        assert_eq!(
            XtcWriter::new(Cursor::new(Vec::new()), Arc::clone(&topology), options)
                .map(|_| ())
                .map_err(seen),
            Err(codec_error(
                TrajectoryIoErrorKind::InvalidPrecision,
                TrajectoryIoOperation::Open,
                TrajectoryFormat::Xtc,
                "xtc stream",
                None,
                "The precision is not a finite, positive number.",
            )),
            "{precision}"
        );
    }
    let mut writer = XtcWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions {
            source_label: Some("strict.xtc".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Xtc)
        },
    )
    .unwrap();
    let mut frame = source_frame(&topology, 0.0, 0);
    frame.set_cell(None);
    assert_eq!(
        writer.write_frame(frame.view(&topology)).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::InconsistentMetadata,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Xtc,
            "strict.xtc",
            None,
            "The frame has no periodic cell. XTC frames need one.",
        ))
    );
    frame.set_cell(source_frame(&topology, 0.0, 0).cell().copied());
    frame
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("unsupported").unwrap(),
            PropertyValue::Bool(true),
        )
        .unwrap();
    assert_eq!(
        writer.write_frame(frame.view(&topology)).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::UnsupportedField,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Xtc,
            "strict.xtc",
            Some(0),
            "XTC cannot store the geometry properties.",
        )
        .with_field(GeometryField::Properties))
    );
}

#[test]
fn xtc_writer_bounds_scaled_coordinates_and_axis_spans_like_gromacs() {
    // At 10^6 per nm, 1500 nm scales to 1.5e9, which fits i32, but the span
    // from -1500 to 1500 nm (3e9) does not. GROMACS bounds both by
    // i32::MAX - 2; an unchecked span wrapped into a corrupt frame.
    const SPAN: &str =
        "The coordinates span more along one axis than the integer range of the selected precision holds.";
    const MAGNITUDE: &str = "A coordinate exceeds the integer range of the selected precision.";
    let topology = topology(10);
    let options = XtcWriteOptions {
        precision: 1.0e6,
        ..Default::default()
    };
    let frame_with_x = |first: f64, rest: f64| {
        let mut frame = source_frame(&topology, 0.0, 0);
        let positions = (0..topology.atom_count())
            .map(|atom| Point3::new(if atom == 0 { first } else { rest }, 0.0, 0.0))
            .collect::<Vec<_>>();
        frame.set_positions(&positions).unwrap();
        frame
    };
    for (first, rest, rejection) in [
        (-1500.0, 1500.0, Some(SPAN)),
        (0.0, 2200.0, Some(MAGNITUDE)),
        (-2147.0, -2147.0, None),
        (-1000.0, 1000.0, None),
    ] {
        let mut writer = XtcWriter::new(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            TrajectoryWriteOptions {
                source_label: Some("span.xtc".into()),
                ..TrajectoryWriteOptions::from(options)
            },
        )
        .unwrap();
        let frame = frame_with_x(first, rest);
        let Some(detail) = rejection else {
            writer.write_frame(frame.view(&topology)).unwrap();
            let mut reader = XtcReader::new(
                Cursor::new(writer.finish().unwrap().into_inner()),
                Arc::clone(&topology),
                XtcReadOptions::default(),
            )
            .unwrap();
            let mut destination = Geometry::default();
            assert!(reader.read_next(&mut destination).unwrap());
            let mut expected = vec![rest; topology.atom_count()];
            expected[0] = first;
            assert_eq!(x_values(&destination), expected, "{first} {rest}");
            assert!(!reader.read_next(&mut destination).unwrap());
            continue;
        };
        assert_eq!(
            writer.write_frame(frame.view(&topology)).map_err(seen),
            Err(codec_error(
                TrajectoryIoErrorKind::InvalidFrame,
                TrajectoryIoOperation::WriteFrame,
                TrajectoryFormat::Xtc,
                "span.xtc",
                None,
                detail,
            )),
            "{first} {rest}"
        );
        assert_eq!(writer.writer().get_ref(), &Vec::<u8>::new());
        // The rejected frame left no partial bytes, so the stream continues.
        writer
            .write_frame(frame_with_x(-1.0, 1.0).view(&topology))
            .unwrap();
        writer.finish().unwrap();
    }
}

#[test]
fn xtc_zero_box_policy_round_trips_frames_without_a_cell() {
    // GROMACS writes an all-zero box for non-periodic systems; the reader's
    // NoCell zero-box policy reads it as no cell, and the writer's matching
    // policy writes it, so such trajectories round-trip.
    let topology = topology(12);
    let frames = [(0.0, 4_u64), (0.01, 5)].map(|(shift, step)| {
        let mut frame = source_frame(&topology, shift, step);
        frame.set_cell(None);
        (shift, step, frame)
    });
    let mut strict = XtcWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions {
            source_label: Some("vacuum.xtc".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Xtc)
        },
    )
    .unwrap();
    assert_eq!(
        strict
            .write_frame(frames[0].2.view(&topology))
            .map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::InconsistentMetadata,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Xtc,
            "vacuum.xtc",
            None,
            "The frame has no periodic cell. XTC frames need one.",
        ))
    );

    let mut writer = XtcWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions {
            source_label: Some("vacuum.xtc".into()),
            ..TrajectoryWriteOptions::from(XtcWriteOptions {
                zero_box: ZeroBoxPolicy::NoCell,
                ..Default::default()
            })
        },
    )
    .unwrap();
    for (_, _, frame) in &frames {
        writer.write_frame(frame.view(&topology)).unwrap();
    }
    let bytes = writer.finish().unwrap().into_inner();
    let mut reader = XtcReader::new(
        Cursor::new(bytes),
        Arc::clone(&topology),
        XtcReadOptions {
            zero_box: ZeroBoxPolicy::NoCell,
        },
    )
    .unwrap();
    let mut destination = Geometry::default();
    for (shift, step, _) in frames {
        assert!(reader.read_next(&mut destination).unwrap());
        assert!(destination.cell().is_none());
        assert_eq!(destination.step(), Some(step));
        assert_eq!(
            destination.time().map(|time| time.as_ps()),
            Some(step as f64 * 0.25)
        );
        // Precision 1000 quantizes coordinates to 0.001 nm.
        let expected = (0..12)
            .map(|index| 0.1 * index as f64 + shift)
            .collect::<Vec<_>>();
        assert_x_close(&destination, &expected, 0.0005 + 1.0e-6);
    }
    assert!(!reader.read_next(&mut destination).unwrap());
}

#[test]
fn independently_generated_mdanalysis_xtc_matches_lossy_profile() {
    let topology = topology(12);
    let fixture = include_bytes!("../../fixtures/traj/mdanalysis-2.9.0-twelve-atoms.xtc");
    let digest = Sha256::digest(fixture);
    let actual_digest = digest
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect::<String>();
    assert_eq!(
        actual_digest,
        "4983aea35f003d170bca0933942559a6d1968d6ec7030f7def0cc0fdfc757fec"
    );
    let mut reader = XtcReader::new(
        Cursor::new(fixture),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("mdanalysis-2.9.0-twelve-atoms.xtc".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut buffer = super::blank(&topology);
    assert!(reader.read_next(&mut buffer).unwrap());
    let expected = (0..12).map(|index| index as f64 * 0.01).collect::<Vec<_>>();
    assert_x_close(&buffer, &expected, 0.0011);
    assert!(buffer.cell().is_some());
    assert_eq!(buffer.step(), Some(0));
    assert!(reader.read_next(&mut buffer).unwrap());
    let expected = (0..12)
        .map(|index| index as f64 * 0.01 + 0.001)
        .collect::<Vec<_>>();
    assert_x_close(&buffer, &expected, 0.0011);
    assert_eq!(buffer.step(), Some(1));
    assert!(!reader.read_next(&mut buffer).unwrap());
}

#[test]
fn xtc_writer_refuses_cells_outside_the_gromacs_orientation() {
    // GROMACS reads only the lower triangle of the box, so it would read a
    // turned cell as another box.
    let topology = topology(12);
    let mut frame = source_frame(&topology, 0.0, 0);
    frame.set_cell(Some(
        PeriodicCell::new(
            [
                Vector3::new(0.0, 2.0, 0.0),
                Vector3::new(-2.0, 0.0, 0.0),
                Vector3::new(0.0, 0.0, 2.0),
            ],
            [true; 3],
        )
        .unwrap(),
    ));
    let mut writer = XtcWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions {
            source_label: Some("rotated.xtc".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Xtc)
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

#[test]
fn a_header_without_atoms_is_unsupported_not_a_limit() {
    let topology = topology(3);
    let mut writer = XtcWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions {
            source_label: Some("empty.xtc".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Xtc)
        },
    )
    .unwrap();
    writer
        .write_frame(source_frame(&topology, 0.0, 0).view(&topology))
        .unwrap();
    let mut bytes = writer.finish().unwrap().into_inner();
    // The frame header's atom count follows its 4-byte magic.
    bytes[4..8].copy_from_slice(&0_i32.to_be_bytes());
    let error = XtcReader::new(Cursor::new(bytes), topology, XtcReadOptions::default())
        .and_then(|mut reader| reader.read_next(&mut Geometry::default()).map(|_| ()))
        .unwrap_err();
    assert_eq!(error.kind(), TrajectoryIoErrorKind::Unsupported);
    assert_eq!(error.operation(), Some(TrajectoryIoOperation::ReadHeader));
    assert!(
        error.to_string().contains("The header declares no atoms."),
        "{error}"
    );
}
