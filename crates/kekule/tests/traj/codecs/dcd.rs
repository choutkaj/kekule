use std::io::Cursor;
use std::sync::Arc;

use kekule::diagnostics::GeometryField;
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::properties::{PropertyKey, PropertyUnit, PropertyValue};
use kekule::topology::Topology;
use kekule::traj::io::dcd::{
    DcdEndian, DcdReadOptions, DcdReader, DcdTimePolicy, DcdWriteOptions, DcdWriter,
    IndexedDcdReader,
};
use kekule::traj::io::{TrajectoryIoLimits, TrajectoryOpenOptions, TrajectoryWriteOptions};
use kekule::traj::{
    FrameBuffer, SeekableTrajectoryReader, TrajectoryFormat, TrajectoryIoErrorKind,
    TrajectoryIoOperation, TrajectoryReader, TrajectoryWriter,
};
use kekule::units::{Length, Time};
use sha2::{Digest, Sha256};

use crate::support;
use kekule::structure::Positions;
use support::{
    buffer_snapshot, codec_error, codec_kind, fixed_atom_fixture, seen, topology as build_topology,
    x_coordinates as xs, Frame, GuardedCursor, NoBackwardSeekCursor, RestoreSeekFailure,
};

fn topology() -> Arc<Topology> {
    build_topology(&["C", "H", "O"], &[(0, 1), (0, 2)])
}

fn assert_xs_close(buffer: &FrameBuffer, expected: &[f64]) {
    let actual = xs(buffer);
    assert_eq!(actual.len(), expected.len());
    for (actual, expected) in actual.into_iter().zip(expected) {
        assert!((actual - expected).abs() < 1.0e-12);
    }
}

fn set_frame(
    buffer: &mut FrameBuffer,
    coordinates: [[f64; 3]; 3],
    step: u64,
    time: Option<f64>,
    cell: Option<PeriodicCell>,
) {
    buffer
        .geometry_mut()
        .set_positions(
            &Positions::from_angstrom(coordinates.map(|[x, y, z]| Point3::new(x, y, z)))
                .unwrap()
                .into_values(),
        )
        .unwrap();
    buffer.set_step(Some(step));
    buffer.set_time(time.map(Time::from_ps)).unwrap();
    buffer.geometry_mut().set_cell(cell);
}

#[test]
fn dcd_acute_cell_angles_round_trip_without_degree_cosine_ambiguity() {
    for endian in [DcdEndian::Little, DcdEndian::Big] {
        let topology = topology();
        let mut writer = DcdWriter::new(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            TrajectoryWriteOptions::from(
                DcdWriteOptions::default()
                    .with_endian(endian)
                    .with_unit_cells(true),
            )
            .with_source_label("acute.dcd"),
        )
        .unwrap();
        let mut cells = Vec::new();
        let mut frame = FrameBuffer::new(Arc::clone(&topology));
        for (step, angle) in [0.5_f64, 1.0, 1.5, 90.0].into_iter().enumerate() {
            let cosine = angle.to_radians().cos();
            let sine = angle.to_radians().sin();
            let cy = (cosine - cosine * cosine) / sine;
            let cz = (1.0 - cosine * cosine - cy * cy).sqrt();
            let cell = PeriodicCell::new(
                ([
                    Vector3::new(10.0, 0.0, 0.0),
                    Vector3::new(10.0 * cosine, 10.0 * sine, 0.0),
                    Vector3::new(10.0 * cosine, 10.0 * cy, 10.0 * cz),
                ])
                .map(|vector| vector * Length::from_angstrom(1.0).as_nm()),
                [true; 3],
            )
            .unwrap();
            cells.push(cell);
            set_frame(&mut frame, [[0.0; 3]; 3], step as u64, None, Some(cell));
            writer.write_frame(frame.frame_view()).unwrap();
        }
        // Even a valid input cell can lose its nonzero angle in f64 cosine
        // storage. That representation must fail before appending frame bytes.
        let before = writer.writer().clone();
        let unrepresentable = PeriodicCell::new(
            ([
                Vector3::new(1.0, 0.0, 0.0),
                Vector3::new(1.0, 1e-10, 0.0),
                Vector3::new(0.0, 0.0, 1.0),
            ])
            .map(|vector| vector * Length::from_angstrom(1.0).as_nm()),
            [true; 3],
        )
        .unwrap();
        frame.set_step(Some(4));
        frame.geometry_mut().set_cell(Some(unrepresentable));
        assert_eq!(
            writer.write_frame(frame.frame_view()).map_err(seen),
            Err(codec_error(
                TrajectoryIoErrorKind::InvalidFrame,
                TrajectoryIoOperation::WriteFrame,
                TrajectoryFormat::Dcd,
                "acute.dcd",
                None,
                "The cell is degenerate when written as lengths and angles.",
            )
            .with_source("The cell angles are degenerate."))
        );
        assert_eq!(writer.writer(), &before);
        let mut reader = DcdReader::new(
            Cursor::new(writer.finish().unwrap().into_inner()),
            topology,
            DcdReadOptions::default(),
        )
        .unwrap();
        let mut destination = reader.frame_buffer();
        for (step, expected) in cells.into_iter().enumerate() {
            assert!(reader.read_next(&mut destination).unwrap());
            assert_eq!(destination.frame_view().step(), Some(step as u64));
            for (actual, expected) in destination
                .cell()
                .unwrap()
                .vectors()
                .iter()
                .zip(expected.vectors())
            {
                assert!((actual.x - expected.x).abs() < 1e-11);
                assert!((actual.y - expected.y).abs() < 1e-11);
                assert!((actual.z - expected.z).abs() < 1e-11);
            }
            assert_eq!(destination.positions(), frame.positions());
        }
        assert!(!reader.read_next(&mut destination).unwrap());
    }
}

#[test]
fn dcd_scratch_limit_includes_records_fixed_atoms_and_indexed_reuse() {
    let topology = topology();
    for fixed in [false, true] {
        let bytes = if fixed {
            fixed_atom_fixture(DcdEndian::Little)
        } else {
            let mut writer = DcdWriter::new(
                Cursor::new(Vec::new()),
                Arc::clone(&topology),
                TrajectoryWriteOptions::new(TrajectoryFormat::Dcd).with_source_label("scratch.dcd"),
            )
            .unwrap();
            let mut frame = FrameBuffer::new(Arc::clone(&topology));
            for step in 0..2 {
                set_frame(&mut frame, [[step as f64, 1.0, 2.0]; 3], step, None, None);
                writer.write_frame(frame.frame_view()).unwrap();
            }
            writer.finish().unwrap().into_inner()
        };
        // The 84-byte header/title record capacity remains retained even though
        // coordinate records are smaller. Fixed files also retain both index
        // lists and the immutable coordinates of their two fixed atoms.
        let required = 84
            + 3 * std::mem::size_of::<Point3>()
            + if fixed {
                3 * std::mem::size_of::<usize>() + 2 * std::mem::size_of::<Point3>()
            } else {
                0
            };
        let open = |limit| {
            DcdReader::new(
                Cursor::new(bytes.clone()),
                Arc::clone(&topology),
                TrajectoryOpenOptions::default()
                    .with_limits(TrajectoryIoLimits::default().with_max_scratch_bytes(limit)),
            )
        };
        let open_indexed = |limit| {
            IndexedDcdReader::new(
                Cursor::new(bytes.clone()),
                Arc::clone(&topology),
                TrajectoryOpenOptions::default()
                    .with_limits(TrajectoryIoLimits::default().with_max_scratch_bytes(limit)),
            )
        };
        assert_eq!(
            codec_kind(&open(required - 1).err().unwrap()),
            Some(TrajectoryIoErrorKind::LimitExceeded)
        );
        let mut sequential = open(required).unwrap();
        let mut destination = sequential.frame_buffer();
        let mut expected = Vec::new();
        while sequential.read_next(&mut destination).unwrap() {
            expected.push(Frame::of(&destination));
        }
        let mut indexed = open_indexed(required).unwrap();
        for (random, next) in [(1, 0), (0, 1)] {
            indexed.read_frame(random, &mut destination).unwrap();
            assert_eq!(Frame::of(&destination), expected[random]);
            assert!(indexed.read_next(&mut destination).unwrap());
            assert_eq!(Frame::of(&destination), expected[next]);
        }
        indexed.read_frame(0, &mut destination).unwrap();
        assert!(!indexed.read_next(&mut destination).unwrap());
    }
}

#[test]
fn dcd_record_growth_is_bounded_before_reading_or_publishing_coordinates() {
    let topology = support::linear_carbon_topology(30);
    let mut writer = DcdWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions::new(TrajectoryFormat::Dcd).with_source_label("growth.dcd"),
    )
    .unwrap();
    let mut frame = FrameBuffer::new(Arc::clone(&topology));
    frame.set_step(Some(0));
    writer.write_frame(frame.frame_view()).unwrap();
    let bytes = writer.finish().unwrap().into_inner();
    let dense_bytes = topology.atom_count() * std::mem::size_of::<Point3>();
    let required = dense_bytes + topology.atom_count() * std::mem::size_of::<f32>();
    let (stream, control) = GuardedCursor::new(bytes.clone(), 200);
    let mut reader = DcdReader::new(
        stream,
        Arc::clone(&topology),
        TrajectoryOpenOptions::default()
            .with_limits(TrajectoryIoLimits::default().with_max_scratch_bytes(required - 1)),
    )
    .unwrap();
    let mut destination = reader.frame_buffer();
    destination.set_step(Some(99));
    let before = buffer_snapshot(&destination);
    assert_eq!(
        codec_kind(&reader.read_next(&mut destination).unwrap_err()),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
    assert!(
        !control.violated(),
        "the oversized coordinate payload was read"
    );
    assert_eq!(buffer_snapshot(&destination), before);
    let mut reader = IndexedDcdReader::new(
        Cursor::new(bytes),
        topology,
        TrajectoryOpenOptions::default()
            .with_limits(TrajectoryIoLimits::default().with_max_scratch_bytes(required)),
    )
    .unwrap();
    reader.read_frame(0, &mut destination).unwrap();
    assert_eq!(destination.frame_view().step(), Some(0));
}

#[test]
fn failed_random_dcd_read_cannot_poison_sequential_fixed_atom_reconstruction() {
    let topology = topology();
    let stream = support::SharedCursor::new(fixed_atom_fixture(DcdEndian::Little));
    let mut reader = IndexedDcdReader::new(
        stream.clone(),
        Arc::clone(&topology),
        DcdReadOptions::default(),
    )
    .unwrap();
    let mut destination = reader.frame_buffer();
    assert!(reader.read_next(&mut destination).unwrap());
    let before = buffer_snapshot(&destination);
    // The first full frame begins at 208. Alter a fixed atom's x, then fail
    // the y record; random decoding will have partially overwritten scratch.
    stream.overwrite(212, &99.0_f32.to_le_bytes());
    stream.overwrite(232, &f32::NAN.to_le_bytes());
    assert_eq!(
        codec_kind(&reader.read_frame(0, &mut destination).unwrap_err()),
        Some(TrajectoryIoErrorKind::InvalidFrame)
    );
    assert_eq!(buffer_snapshot(&destination), before);
    assert!(reader.read_next(&mut destination).unwrap());
    assert_eq!(destination.frame_view().step(), Some(1));
    assert_xs_close(&destination, &[0.0, 1.0, 0.2]);
    assert!(!reader.read_next(&mut destination).unwrap());
}

#[test]
fn dcd_rejects_oriented_cells_before_appending_bytes_and_can_retry() {
    let topology = topology();
    let mut writer = DcdWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions::from(DcdWriteOptions::default().with_unit_cells(true))
            .with_source_label("oriented.dcd"),
    )
    .unwrap();
    let canonical = PeriodicCell::new(
        ([
            Vector3::new(10.0, 0.0, 0.0),
            Vector3::new(-2.0, 20.0, 0.0),
            Vector3::new(1.0, -3.0, 30.0),
        ])
        .map(|vector| vector * Length::from_angstrom(1.0).as_nm()),
        [true; 3],
    )
    .unwrap();
    let mut frame = FrameBuffer::new(Arc::clone(&topology));
    set_frame(
        &mut frame,
        [[0.0, 9.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]],
        0,
        None,
        Some(canonical),
    );
    writer.write_frame(frame.frame_view()).unwrap();
    frame.set_step(Some(1));
    let before = writer.writer().clone();
    for vectors in [
        // Rotated noncubic cell from the corruption regression.
        [
            Vector3::new(0.0, 10.0, 0.0),
            Vector3::new(-20.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 30.0),
        ],
        // Triangular bases with reversed axes also lose their orientation.
        [
            Vector3::new(-10.0, 0.0, 0.0),
            Vector3::new(0.0, 20.0, 0.0),
            Vector3::new(0.0, 0.0, 30.0),
        ],
        [
            Vector3::new(10.0, 0.0, 0.0),
            Vector3::new(0.0, -20.0, 0.0),
            Vector3::new(0.0, 0.0, 30.0),
        ],
        [
            Vector3::new(10.0, 0.0, 0.0),
            Vector3::new(0.0, 20.0, 0.0),
            Vector3::new(0.0, 0.0, -30.0),
        ],
    ] {
        frame.geometry_mut().set_cell(Some(
            PeriodicCell::new(
                vectors.map(|vector| vector * Length::from_angstrom(1.0).as_nm()),
                [true; 3],
            )
            .unwrap(),
        ));
        assert_eq!(
            writer.write_frame(frame.frame_view()).map_err(seen),
            Err(codec_error(
                TrajectoryIoErrorKind::UnsupportedVariant,
                TrajectoryIoOperation::WriteFrame,
                TrajectoryFormat::Dcd,
                "oriented.dcd",
                None,
                "The cell is not in standard orientation. Cell vector a lies along +x, b in the xy plane with +y, c with +z.",
            ))
        );
        assert_eq!(writer.writer(), &before);
    }
    frame.geometry_mut().set_cell(Some(canonical));
    writer.write_frame(frame.frame_view()).unwrap();
    let bytes = writer.finish().unwrap().into_inner();
    let mut reader = DcdReader::new(
        Cursor::new(bytes),
        Arc::clone(&topology),
        DcdReadOptions::default(),
    )
    .unwrap();
    let mut destination = reader.frame_buffer();
    for step in [0, 1] {
        assert!(reader.read_next(&mut destination).unwrap());
        assert_eq!(destination.frame_view().step(), Some(step));
        for (actual, expected) in destination
            .cell()
            .unwrap()
            .vectors()
            .iter()
            .zip(canonical.vectors())
        {
            assert!((actual.x - expected.x).abs() < 1.0e-12);
            assert!((actual.y - expected.y).abs() < 1.0e-12);
            assert!((actual.z - expected.z).abs() < 1.0e-12);
        }
        assert_eq!(destination.positions(), frame.positions());
    }
    assert!(!reader.read_next(&mut destination).unwrap());
}

#[test]
fn canonical_dcd_round_trips_both_endians_cells_steps_and_explicit_time() {
    for endian in [DcdEndian::Little, DcdEndian::Big] {
        let topology = topology();
        let options = DcdWriteOptions::default()
            .with_endian(endian)
            .with_unit_cells(true)
            .with_step_sequence(10, 2)
            .unwrap()
            .with_header_delta(
                Time::from_ps(0.5),
                DcdTimePolicy::HeaderDelta {
                    unit: Time::from_ps(1.0),
                },
            )
            .unwrap();
        let mut writer = DcdWriter::new(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            TrajectoryWriteOptions::from(options).with_source_label("memory.dcd"),
        )
        .unwrap();
        let cell = PeriodicCell::new(
            ([
                Vector3::new(10.0, 0.0, 0.0),
                Vector3::new(2.0, 11.0, 0.0),
                Vector3::new(1.0, 3.0, 12.0),
            ])
            .map(|vector| vector * Length::from_angstrom(1.0).as_nm()),
            [true; 3],
        )
        .unwrap();
        let mut source = FrameBuffer::new(Arc::clone(&topology));
        set_frame(
            &mut source,
            [[0.0, 1.0, 2.0], [3.0, 4.0, 5.0], [6.0, 7.0, 8.0]],
            10,
            Some(5.0),
            Some(cell),
        );
        writer.write_frame(source.frame_view()).unwrap();
        set_frame(
            &mut source,
            [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]],
            12,
            Some(6.0),
            Some(cell),
        );
        writer.write_frame(source.frame_view()).unwrap();
        let bytes = writer.finish().unwrap().into_inner();

        let options = DcdReadOptions::default()
            .with_time_policy(DcdTimePolicy::HeaderDelta {
                unit: Time::from_ps(1.0),
            })
            .unwrap();
        let mut reader = DcdReader::new(
            Cursor::new(bytes.clone()),
            Arc::clone(&topology),
            TrajectoryOpenOptions::from(options.clone())
                .with_limits(TrajectoryIoLimits::default())
                .with_source_label("memory.dcd"),
        )
        .unwrap();
        support::assert_rejects_unrelated_buffer(&mut reader);
        let mut destination = FrameBuffer::new(Arc::clone(&topology));
        assert!(reader.read_next(&mut destination).unwrap());
        assert_xs_close(&destination, &[0.0, 0.3, 0.6]);
        assert_eq!(destination.frame_view().step(), Some(10));
        assert_eq!(destination.frame_view().time().unwrap().as_ps(), 5.0);
        assert!(destination.cell().is_some());
        assert!(reader.read_next(&mut destination).unwrap());
        assert_xs_close(&destination, &[0.1, 0.4, 0.7]);
        assert_eq!(destination.frame_view().step(), Some(12));
        assert!(!reader.read_next(&mut destination).unwrap());

        let mut indexed = IndexedDcdReader::new(
            Cursor::new(bytes),
            Arc::clone(&topology),
            TrajectoryOpenOptions::from(options)
                .with_limits(TrajectoryIoLimits::default())
                .with_source_label("memory.dcd"),
        )
        .unwrap();
        assert_eq!(indexed.frame_count(), Some(2));
        indexed.read_frame(1, &mut destination).unwrap();
        assert_xs_close(&destination, &[0.1, 0.4, 0.7]);
        assert!(indexed.read_next(&mut destination).unwrap());
        assert_xs_close(&destination, &[0.0, 0.3, 0.6]);
    }
}

#[test]
fn fixed_atom_dcd_reconstructs_complete_frames_and_random_access() {
    let topology = topology();
    let bytes = fixed_atom_fixture(DcdEndian::Little);
    let mut reader = IndexedDcdReader::new(
        Cursor::new(bytes),
        Arc::clone(&topology),
        TrajectoryOpenOptions::default()
            .with_limits(TrajectoryIoLimits::default())
            .with_source_label("fixed.dcd"),
    )
    .unwrap();
    let mut buffer = FrameBuffer::new(topology);
    reader.read_frame(1, &mut buffer).unwrap();
    assert_xs_close(&buffer, &[0.0, 1.0, 0.2]);
    assert_eq!(buffer.frame_view().step(), Some(1));
    reader.read_frame(0, &mut buffer).unwrap();
    assert_xs_close(&buffer, &[0.0, 0.1, 0.2]);
}

#[test]
fn fixed_atom_dcd_reopened_from_its_index_reconstructs_later_frames_first() {
    use kekule::traj::io::{open_indexed_trajectory, TrajectoryOpenOptions};

    let topology = topology();
    let path = std::env::temp_dir().join(format!(
        "kekule-fixed-atom-index-{}.dcd",
        std::process::id()
    ));
    std::fs::write(&path, fixed_atom_fixture(DcdEndian::Big)).unwrap();
    let index = open_indexed_trajectory(&path, Arc::clone(&topology), Default::default())
        .unwrap()
        .to_frame_index()
        .to_bytes();
    let mut reader = open_indexed_trajectory(
        &path,
        Arc::clone(&topology),
        TrajectoryOpenOptions::default().with_frame_index(index.as_slice()),
    )
    .unwrap();
    // The fixed atoms' reference coordinates come from frame 0, which
    // opening verified and decoded.
    let mut buffer = FrameBuffer::new(topology);
    reader.read_frame(1, &mut buffer).unwrap();
    assert_xs_close(&buffer, &[0.0, 1.0, 0.2]);
    assert!(reader.read_next(&mut buffer).unwrap());
    assert_xs_close(&buffer, &[0.0, 0.1, 0.2]);
    std::fs::remove_file(path).unwrap();
}

#[test]
fn indexed_dcd_addresses_frames_from_the_stream_position_it_was_opened_at() {
    let topology = topology();
    let mut writer = DcdWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions::new(TrajectoryFormat::Dcd).with_source_label("memory.dcd"),
    )
    .unwrap();
    let mut source = FrameBuffer::new(Arc::clone(&topology));
    for step in 0..3 {
        let shift = step as f64;
        set_frame(
            &mut source,
            [[shift, 1.0, 2.0], [3.0, 4.0, 5.0], [6.0, 7.0, 8.0]],
            step,
            None,
            None,
        );
        writer.write_frame(source.frame_view()).unwrap();
    }
    let bytes = writer.finish().unwrap().into_inner();
    let expected = support::read_all(
        &mut DcdReader::new(
            Cursor::new(bytes.clone()),
            Arc::clone(&topology),
            DcdReadOptions::default(),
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
    let mut indexed = IndexedDcdReader::new(
        support::cursor_after_leading_bytes(&bytes),
        topology,
        DcdReadOptions::default(),
    )
    .unwrap();
    support::assert_indexes_every_frame_from_its_start(&mut indexed, &expected);
}

#[test]
fn dcd_exact_frame_and_index_limits_still_allow_clean_eof() {
    let topology = topology();
    let bytes = fixed_atom_fixture(DcdEndian::Little);
    let limits = TrajectoryIoLimits::default()
        .with_max_frames(2)
        .with_max_index_entries(2)
        .with_max_index_bytes(2 * std::mem::size_of::<u64>());
    let mut reader = DcdReader::new(
        Cursor::new(bytes.clone()),
        Arc::clone(&topology),
        TrajectoryOpenOptions::default()
            .with_limits(limits.clone())
            .with_source_label("exact-limit.dcd"),
    )
    .unwrap();
    let mut buffer = FrameBuffer::new(Arc::clone(&topology));
    assert!(reader.read_next(&mut buffer).unwrap());
    assert!(reader.read_next(&mut buffer).unwrap());
    assert!(!reader.read_next(&mut buffer).unwrap());

    let indexed = IndexedDcdReader::new(
        Cursor::new(bytes),
        Arc::clone(&topology),
        TrajectoryOpenOptions::default()
            .with_limits(limits)
            .with_source_label("exact-index-limit.dcd"),
    )
    .unwrap();
    assert_eq!(indexed.frame_count(), Some(2));
}

#[test]
fn dcd_frames_are_counted_in_the_file_whatever_nset_declares() {
    // VMD and MDAnalysis read the frames on disk too: writers that never
    // update NSET leave 0 there, and others may count frames not written.
    let topology = topology();
    let valid = fixed_atom_fixture(DcdEndian::Little);
    for declared in [0_i32, 1, 3] {
        let mut bytes = valid.clone();
        bytes[8..12].copy_from_slice(&declared.to_le_bytes());

        let mut sequential = DcdReader::new(
            Cursor::new(bytes.clone()),
            Arc::clone(&topology),
            TrajectoryOpenOptions::default()
                .with_limits(TrajectoryIoLimits::default())
                .with_source_label("declared-sequential.dcd"),
        )
        .unwrap();
        let mut destination = FrameBuffer::new(Arc::clone(&topology));
        assert!(
            sequential.read_next(&mut destination).unwrap(),
            "NSET {declared}"
        );
        assert!(
            sequential.read_next(&mut destination).unwrap(),
            "NSET {declared}"
        );
        assert!(
            !sequential.read_next(&mut destination).unwrap(),
            "NSET {declared}"
        );

        let mut indexed = IndexedDcdReader::new(
            Cursor::new(bytes),
            Arc::clone(&topology),
            TrajectoryOpenOptions::default()
                .with_limits(TrajectoryIoLimits::default())
                .with_source_label("declared-indexed.dcd"),
        )
        .unwrap();
        assert_eq!(indexed.frame_count(), Some(2), "NSET {declared}");
        indexed.read_frame(1, &mut destination).unwrap();
    }

    // A partial final frame is still truncated.
    let mut partial = valid;
    partial.truncate(partial.len() - 4);
    let error = IndexedDcdReader::new(
        Cursor::new(partial),
        Arc::clone(&topology),
        TrajectoryOpenOptions::default()
            .with_limits(TrajectoryIoLimits::default())
            .with_source_label("partial.dcd"),
    )
    .err()
    .unwrap();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::TruncatedRecord)
    );
}

#[test]
fn indexed_dcd_restoration_failure_does_not_publish_or_change_destination() {
    let topology = topology();
    let (stream, control) = RestoreSeekFailure::new(fixed_atom_fixture(DcdEndian::Little));
    let mut indexed = IndexedDcdReader::new(
        stream,
        Arc::clone(&topology),
        TrajectoryOpenOptions::default()
            .with_limits(TrajectoryIoLimits::default())
            .with_source_label("restore-failure.dcd"),
    )
    .unwrap();
    let mut destination = FrameBuffer::new(topology);
    set_frame(
        &mut destination,
        [[9.0, 8.0, 7.0], [6.0, 5.0, 4.0], [3.0, 2.0, 1.0]],
        99,
        Some(12.5),
        None,
    );
    destination
        .geometry_mut()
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
fn dcd_limits_probe_but_do_not_decode_or_consume_frame_n_plus_one() {
    let topology = topology();
    let options = DcdWriteOptions::default().with_step_sequence(0, 1).unwrap();
    let mut writer = DcdWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions::from(options).with_source_label("guarded.dcd"),
    )
    .unwrap();
    let mut frame = FrameBuffer::new(Arc::clone(&topology));
    set_frame(
        &mut frame,
        [[0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [2.0, 2.0, 2.0]],
        0,
        None,
        None,
    );
    writer.write_frame(frame.frame_view()).unwrap();
    let second_offset = writer.writer().position();
    set_frame(
        &mut frame,
        [[3.0, 3.0, 3.0], [4.0, 4.0, 4.0], [5.0, 5.0, 5.0]],
        1,
        None,
        None,
    );
    writer.write_frame(frame.frame_view()).unwrap();
    let bytes = writer.finish().unwrap().into_inner();

    let sequential_limits = TrajectoryIoLimits::default().with_max_frames(1);
    let (stream, control) = GuardedCursor::new(bytes.clone(), second_offset);
    let mut reader = DcdReader::new(
        stream,
        Arc::clone(&topology),
        TrajectoryOpenOptions::default()
            .with_limits(sequential_limits)
            .with_source_label("guarded-sequential.dcd"),
    )
    .unwrap();
    let mut destination = FrameBuffer::new(Arc::clone(&topology));
    assert!(reader.read_next(&mut destination).unwrap());
    assert_eq!(
        codec_kind(&reader.read_next(&mut destination).unwrap_err()),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
    assert!(!control.violated());
    assert_eq!(control.probed_bytes(), 1);

    for limits in [
        TrajectoryIoLimits::default().with_max_frames(1),
        TrajectoryIoLimits::default().with_max_index_entries(1),
        TrajectoryIoLimits::default().with_max_index_bytes(std::mem::size_of::<u64>()),
    ] {
        let (stream, control) = GuardedCursor::new(bytes.clone(), second_offset);
        let error = IndexedDcdReader::new(
            stream,
            Arc::clone(&topology),
            TrajectoryOpenOptions::default()
                .with_limits(limits)
                .with_source_label("guarded-index.dcd"),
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
fn dcd_ordinary_frames_do_not_require_backward_eof_probe_seeks() {
    let topology = topology();
    let mut writer = DcdWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions::new(TrajectoryFormat::Dcd).with_source_label("no-probe.dcd"),
    )
    .unwrap();
    let mut frame = FrameBuffer::new(Arc::clone(&topology));
    set_frame(&mut frame, [[0.0; 3], [1.0; 3], [2.0; 3]], 0, None, None);
    writer.write_frame(frame.frame_view()).unwrap();
    set_frame(&mut frame, [[3.0; 3], [4.0; 3], [5.0; 3]], 1, None, None);
    writer.write_frame(frame.frame_view()).unwrap();
    let bytes = writer.finish().unwrap().into_inner();

    let (stream, control) = NoBackwardSeekCursor::new(bytes);
    let mut reader = DcdReader::new(
        stream,
        Arc::clone(&topology),
        TrajectoryOpenOptions::default()
            .with_limits(TrajectoryIoLimits::default())
            .with_source_label("no-probe.dcd"),
    )
    .unwrap();
    control.arm();
    let mut destination = FrameBuffer::new(topology);
    assert!(reader.read_next(&mut destination).unwrap());
    assert!(reader.read_next(&mut destination).unwrap());
}

#[test]
fn dcd_truncation_marker_counts_limits_and_publication_are_strict() {
    let topology = topology();
    let valid = fixed_atom_fixture(DcdEndian::Big);

    let mut bad_marker = valid.clone();
    *bad_marker.last_mut().unwrap() ^= 1;
    let mut reader = DcdReader::new(
        Cursor::new(bad_marker),
        Arc::clone(&topology),
        TrajectoryOpenOptions::default()
            .with_limits(TrajectoryIoLimits::default())
            .with_source_label("marker.dcd"),
    )
    .unwrap();
    let mut buffer = FrameBuffer::new(Arc::clone(&topology));
    assert!(reader.read_next(&mut buffer).unwrap());
    let before = xs(&buffer);
    let error = reader.read_next(&mut buffer).unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::RecordMarkerMismatch)
    );
    let context = &error;
    assert_eq!(context.frame(), Some(1));
    assert!(context.byte_offset().is_some());
    assert_eq!(xs(&buffer), before);

    let mut truncated = valid.clone();
    truncated.pop();
    let error = IndexedDcdReader::new(
        Cursor::new(truncated),
        Arc::clone(&topology),
        TrajectoryOpenOptions::default()
            .with_limits(TrajectoryIoLimits::default())
            .with_source_label("truncated.dcd"),
    )
    .err()
    .unwrap();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::TruncatedRecord)
    );

    let limits = TrajectoryIoLimits::default().with_max_frame_bytes(8);
    let mut reader = DcdReader::new(
        Cursor::new(valid),
        Arc::clone(&topology),
        TrajectoryOpenOptions::default()
            .with_limits(limits)
            .with_source_label("limited.dcd"),
    )
    .unwrap();
    let error = reader.read_next(&mut buffer).unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
}

#[test]
fn dcd_writer_validates_the_complete_frame_before_writing_any_record() {
    let topology = topology();
    let options = DcdWriteOptions::default()
        .with_unit_cells(true)
        .with_step_sequence(0, 1)
        .unwrap();
    let mut writer = DcdWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions::from(options).with_source_label("late-invalid.dcd"),
    )
    .unwrap();
    let header_bytes = writer.writer().get_ref().len();
    let cell = PeriodicCell::orthorhombic(
        (Vector3::new(2.0, 2.0, 2.0)) * Length::from_angstrom(1.0).as_nm(),
        [true; 3],
    )
    .unwrap();
    let mut frame = FrameBuffer::new(Arc::clone(&topology));
    set_frame(
        &mut frame,
        [[f64::MAX, 0.0, 0.0], [1.0, 1.0, 1.0], [2.0, 2.0, 2.0]],
        0,
        None,
        Some(cell),
    );
    assert_eq!(
        writer.write_frame(frame.frame_view()).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::InvalidFrame,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Dcd,
            "late-invalid.dcd",
            None,
            "A coordinate does not fit single precision.",
        ))
    );
    assert_eq!(writer.writer().get_ref().len(), header_bytes);

    let mut bond_annotated = FrameBuffer::new(Arc::clone(&topology));
    set_frame(
        &mut bond_annotated,
        [[0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [2.0, 2.0, 2.0]],
        0,
        None,
        Some(cell),
    );
    bond_annotated
        .geometry_mut()
        .properties_mut()
        .bonds_mut()
        .insert(
            PropertyKey::new("conformational_entropy").unwrap(),
            kekule::properties::PropertyColumn::Real {
                unit: PropertyUnit::Angstrom,
                values: vec![Some(1.0); topology.bond_count()],
            },
        )
        .unwrap();
    assert_eq!(
        writer
            .write_frame(bond_annotated.frame_view())
            .map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::UnsupportedField,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Dcd,
            "late-invalid.dcd",
            Some(0),
            "DCD cannot store the per-bond geometry properties.",
        )
        .with_field(GeometryField::BondProperties))
    );
    assert_eq!(writer.writer().get_ref().len(), header_bytes);
}

#[test]
fn independently_generated_mdanalysis_fixture_is_interoperable() {
    let topology = topology();
    let fixture = include_bytes!("../../fixtures/traj/mdanalysis-2.9.0-three-atoms.dcd");
    let digest = Sha256::digest(fixture);
    let actual_digest = digest
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect::<String>();
    assert_eq!(
        actual_digest,
        "baabffaca935dff654d1466fe43ba469fb0b1b84d077b6afc3c10f5208cc7d0e"
    );
    let mut reader = DcdReader::new(
        Cursor::new(fixture),
        Arc::clone(&topology),
        TrajectoryOpenOptions::default()
            .with_limits(TrajectoryIoLimits::default())
            .with_source_label("mdanalysis-2.9.0-three-atoms.dcd"),
    )
    .unwrap();
    let mut buffer = FrameBuffer::new(topology);
    assert!(reader.read_next(&mut buffer).unwrap());
    assert_xs_close(&buffer, &[0.0, 0.3, 0.6]);
    assert!(buffer.cell().is_some());
    assert!(reader.read_next(&mut buffer).unwrap());
    assert_xs_close(&buffer, &[0.1, 0.4, 0.7]);
    assert!(!reader.read_next(&mut buffer).unwrap());
}

#[test]
fn dcd_header_delta_accepts_frame_times_that_agree_at_f32_precision() {
    // DELTA is stored as f32, so a 0.002 ps timestep becomes
    // 0.0020000000949949026 ps in the file. Frame times built from the f64
    // timestep differ from step × DELTA by that rounding, about 5e-8 relative.
    const TIMESTEP: f64 = 0.002;
    let time_policy = DcdTimePolicy::HeaderDelta {
        unit: Time::from_ps(1.0),
    };
    let topology = topology();
    let mut writer = DcdWriter::new(
        Cursor::new(Vec::new()),
        Arc::clone(&topology),
        TrajectoryWriteOptions::from(
            DcdWriteOptions::default()
                .with_step_sequence(0, 1000)
                .unwrap()
                .with_header_delta(Time::from_ps(TIMESTEP), time_policy)
                .unwrap(),
        )
        .with_source_label("timestep.dcd"),
    )
    .unwrap();
    let coordinates = [[0.0, 1.0, 2.0], [3.0, 4.0, 5.0], [6.0, 7.0, 8.0]];
    let mut source = FrameBuffer::new(Arc::clone(&topology));
    for step in [0, 1000, 2000] {
        set_frame(
            &mut source,
            coordinates,
            step,
            Some(step as f64 * TIMESTEP),
            None,
        );
        writer.write_frame(source.frame_view()).unwrap();
    }
    // A time off by more than f32 precision still contradicts DELTA.
    set_frame(
        &mut source,
        coordinates,
        3000,
        Some(3000.0 * TIMESTEP * (1.0 + 1.0e-6)),
        None,
    );
    assert_eq!(
        writer.write_frame(source.frame_view()).map_err(seen),
        Err(codec_error(
            TrajectoryIoErrorKind::InconsistentMetadata,
            TrajectoryIoOperation::WriteFrame,
            TrajectoryFormat::Dcd,
            "timestep.dcd",
            None,
            "The frame's time differs from the time the step and DELTA give.",
        ))
    );
    let bytes = writer.finish().unwrap().into_inner();

    let mut reader = DcdReader::new(
        Cursor::new(bytes),
        topology,
        DcdReadOptions::default()
            .with_time_policy(time_policy)
            .unwrap(),
    )
    .unwrap();
    let mut destination = reader.frame_buffer();
    let mut read = Vec::new();
    while reader.read_next(&mut destination).unwrap() {
        let frame = destination.frame_view();
        read.push((frame.step(), frame.time().map(|time| time.as_ps())));
    }
    let stored = f64::from(TIMESTEP as f32);
    assert_eq!(
        read,
        [
            (Some(0), Some(0.0)),
            (Some(1000), Some(1000.0 * stored)),
            (Some(2000), Some(2000.0 * stored)),
        ]
    );
}

#[test]
fn dcd_options_refuse_values_the_header_cannot_hold_when_set() {
    let writer_error = |detail: &str| {
        codec_error(
            TrajectoryIoErrorKind::InconsistentMetadata,
            TrajectoryIoOperation::Open,
            TrajectoryFormat::Dcd,
            "DCD writer options",
            None,
            detail,
        )
    };
    let options = DcdWriteOptions::default();
    assert_eq!(
        options.with_step_sequence(0, 0).map(|_| ()).map_err(seen),
        Err(writer_error("The step interval is zero."))
    );
    let beyond = i32::MAX as u64 + 1;
    for (start, interval) in [(beyond, 1), (0, beyond)] {
        assert_eq!(
            options
                .with_step_sequence(start, interval)
                .map(|_| ())
                .map_err(seen),
            Err(writer_error(
                "The first step or the step interval exceeds the 32-bit header field."
            ))
        );
    }
    let largest = i32::MAX as u64;
    assert!(options.with_step_sequence(largest, largest).is_ok());

    let policy = DcdTimePolicy::HeaderDelta {
        unit: Time::from_ps(1.0),
    };
    for (delta, shown) in [(-1.0, "-1"), (f64::NAN, "NaN"), (1e300, "inf")] {
        assert_eq!(
            options
                .with_header_delta(Time::from_ps(delta), policy)
                .map(|_| ())
                .map_err(seen),
            Err(writer_error(&format!(
                "The time step DELTA is {shown}. It is not a finite, nonnegative number."
            )))
        );
    }
    assert!(options
        .with_header_delta(Time::from_ps(0.0), policy)
        .is_ok());

    // A policy unit must be a finite, positive time.
    let error = options
        .with_header_delta(
            Time::from_ps(1.0),
            DcdTimePolicy::HeaderDelta { unit: Time::ZERO },
        )
        .unwrap_err();
    assert_eq!(
        (error.kind(), error.source_label(), error.to_string()),
        (
            TrajectoryIoErrorKind::InconsistentMetadata,
            Some("DCD writer options"),
            "Cannot open the DCD trajectory \"DCD writer options\". The DCD time-policy unit is not a finite, positive time."
                .to_owned()
        )
    );

    let error = DcdReadOptions::default()
        .with_time_policy(DcdTimePolicy::HeaderDelta {
            unit: Time::from_ps(f64::NAN),
        })
        .unwrap_err();
    assert_eq!(
        (error.kind(), error.source_label(), error.to_string()),
        (
            TrajectoryIoErrorKind::InconsistentMetadata,
            Some("DCD reader options"),
            "Cannot open the DCD trajectory \"DCD reader options\". The DCD time-policy unit is not a finite, positive time."
                .to_owned()
        )
    );
}
