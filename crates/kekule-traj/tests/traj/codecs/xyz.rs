use std::io::{self, BufRead, BufReader, Cursor, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::time::{SystemTime, UNIX_EPOCH};

use kekule::diagnostics::{
    Cancellation, LimitExceeded, Resource, UnsupportedContent, WriteOmission, WriteReport,
};
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::properties::{PropertyKey, PropertyValue};
use kekule::topology::{AtomIndex, Topology};
use kekule::units::{Length, LengthUnit, Time};
use kekule::xyz::{XyzFrameSelection, XyzWriteOptions};
use kekule_traj::io::xyz::{IndexedXyzReader, XyzReadOptions, XyzReader, XyzWriter};
use kekule_traj::io::{
    create_trajectory_writer, detect_trajectory_format, open_indexed_trajectory, open_trajectory,
    FieldAvailability, FormatDetectionEvidence, IndexedOpenOptions, RandomAccessCapability,
    TrajectoryFormatHint, TrajectoryIoLimits, TrajectoryOpenNote, TrajectoryOpenOptions,
    TrajectoryWriteOptions,
};
use kekule_traj::{
    SeekableTrajectoryReader, TrajectoryFormat, TrajectoryIoError, TrajectoryIoErrorKind,
    TrajectoryIoOperation, TrajectoryReader, TrajectoryWriter,
};
use sha2::{Digest, Sha256};

use crate::support;
use crate::support::FrameExt as _;
use kekule::structure::Positions;
use kekule::structure::{Geometry, Velocities};
use support::{
    codec_error, codec_kind, seen, topology as build_topology, x_coordinates as point_xs,
    GuardedCursor,
};

const TWO_FRAMES: &str = "2\r\nfirst\r\nC 0.0 1.0 2.0\r\nH 3.0 4.0 5.0\r\n\
2\nsecond\nC 1.0 2.0 3.0\nH 4.0 5.0 6.0";

fn topology() -> Arc<Topology> {
    build_topology(&["C", "H"], &[(0, 1)])
}

fn water_topology() -> Arc<Topology> {
    build_topology(&["O", "H", "H"], &[(0, 1), (0, 2)])
}

fn assert_xs_close(buffer: &Geometry, expected: &[f64]) {
    let actual = point_xs(buffer);
    assert_eq!(actual.len(), expected.len());
    for (actual, expected) in actual.into_iter().zip(expected) {
        assert!((actual - expected).abs() < 1.0e-12);
    }
}

fn temporary_path(extension: Option<&str>) -> PathBuf {
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let mut name = format!("kekule-traj-{}-{nonce}", std::process::id());
    if let Some(extension) = extension {
        name.push('.');
        name.push_str(extension);
    }
    std::env::temp_dir().join(name)
}

struct FailingDetectionReader {
    cursor: Cursor<Vec<u8>>,
}

impl Read for FailingDetectionReader {
    fn read(&mut self, _buffer: &mut [u8]) -> io::Result<usize> {
        Err(io::Error::new(
            io::ErrorKind::ConnectionReset,
            "injected detection read failure",
        ))
    }
}

impl Seek for FailingDetectionReader {
    fn seek(&mut self, position: SeekFrom) -> io::Result<u64> {
        self.cursor.seek(position)
    }
}

#[test]
fn sequential_xyz_is_transactional_reuses_positions_and_clears_stale_state() {
    let topology = topology();
    let mut reader = XyzReader::new(
        Cursor::new(TWO_FRAMES.as_bytes()),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("memory.xyz".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut buffer = super::blank(&topology);
    let pointer = buffer.positions().values().as_ptr();
    buffer.set_cell(Some(
        PeriodicCell::orthorhombic(Vector3::new(1.0, 1.0, 1.0), [true; 3]).unwrap(),
    ));
    buffer
        .set_velocities(Some(
            Velocities::new([Vector3::new(1.0, 0.0, 0.0), Vector3::new(2.0, 0.0, 0.0)]).unwrap(),
        ))
        .unwrap();
    buffer.set_time(Some(Time::from_ps(1.0))).unwrap();
    buffer.set_step(Some(7));
    buffer
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("stale").unwrap(),
            PropertyValue::Bool(true),
        )
        .unwrap();

    assert!(reader.read_next(&mut buffer).unwrap());
    assert_xs_close(&buffer, &[0.0, 0.3]);
    assert_eq!(buffer.positions().values().as_ptr(), pointer);
    assert!(buffer.cell().is_none());
    assert!(buffer.velocities().is_none());
    assert!(buffer.time().is_none());
    assert!(buffer.step().is_none());
    assert!(buffer.properties().is_empty());

    assert!(reader.read_next(&mut buffer).unwrap());
    assert_xs_close(&buffer, &[0.1, 0.4]);
    let before_eof = point_xs(&buffer);
    assert!(!reader.read_next(&mut buffer).unwrap());
    assert_eq!(point_xs(&buffer), before_eof);
}

#[test]
fn xyz_units_elements_limits_and_late_failures_are_explicit() {
    let topology = topology();
    let input = "2\nnm\nC 0.1 0.2 0.3\nH 0.4 0.5 0.6\n";
    let mut reader = XyzReader::new(
        Cursor::new(input.as_bytes()),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("nanometers.xyz".into()),
            ..TrajectoryOpenOptions::from(XyzReadOptions {
                length_unit: LengthUnit::Nanometer,
                ..Default::default()
            })
        },
    )
    .unwrap();
    let mut buffer = super::blank(&topology);
    reader.read_next(&mut buffer).unwrap();
    assert_xs_close(&buffer, &[0.1, 0.4]);

    for (input, expected) in [
        (
            "2\nbad\nC 0 0 0\nO 1 1 1\n",
            TrajectoryIoErrorKind::InconsistentMetadata,
        ),
        ("2\nbad\nC 0 0 0\n", TrajectoryIoErrorKind::TruncatedRecord),
        (
            "2\nbad\nC 0 0 0\nH NaN 1 1\n",
            TrajectoryIoErrorKind::InvalidFrame,
        ),
        (
            "3\nbad\nC 0 0 0\nH 1 1 1\nH 2 2 2\n",
            TrajectoryIoErrorKind::InconsistentAtomCount,
        ),
    ] {
        let mut reader = XyzReader::new(
            Cursor::new(input.as_bytes()),
            Arc::clone(&topology),
            TrajectoryOpenOptions {
                limits: TrajectoryIoLimits::default(),
                source_label: Some("bad.xyz".into()),
                ..Default::default()
            },
        )
        .unwrap();
        let mut destination = Geometry::new(
            Positions::from_angstrom([Point3::new(9.0, 0.0, 0.0), Point3::new(8.0, 0.0, 0.0)])
                .unwrap(),
        );
        let before = point_xs(&destination);
        let error = reader.read_next(&mut destination).unwrap_err();
        assert_eq!(codec_kind(&error), Some(expected));
        assert_eq!(point_xs(&destination), before);
    }

    let limits = TrajectoryIoLimits {
        max_text_line_bytes: 8,
        ..Default::default()
    };
    let mut reader = XyzReader::new(
        Cursor::new("2\ncomment\nC 000000000 0 0\nH 1 1 1\n".as_bytes()),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits,
            source_label: Some("limited.xyz".into()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(
        codec_kind(&reader.read_next(&mut super::blank(&topology)).unwrap_err()),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
}

#[test]
fn indexed_xyz_matches_sequential_and_random_reads_preserve_cursor() {
    let topology = topology();
    let mut reader = IndexedXyzReader::new(
        Cursor::new(TWO_FRAMES.as_bytes()),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("indexed.xyz".into()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(reader.frame_count(), Some(2));
    let mut buffer = super::blank(&topology);

    reader.read_frame(1, &mut buffer).unwrap();
    assert_xs_close(&buffer, &[0.1, 0.4]);
    assert!(reader.read_next(&mut buffer).unwrap());
    assert_xs_close(&buffer, &[0.0, 0.3]);
    assert!(matches!(
        reader.read_frame(2, &mut buffer),
        Err(error) if error.kind() == TrajectoryIoErrorKind::FrameIndexOutOfRange && error.frame() == Some(2)
    ));
    assert_xs_close(&buffer, &[0.0, 0.3]);
}

#[test]
fn indexed_xyz_addresses_frames_from_the_stream_position_it_was_opened_at() {
    // Nanometre input keeps the decoded coordinates exact.
    let topology = topology();
    let bytes = b"2
first
C 0.0 1.0 2.0
H 4.0 5.0 6.0
2
second
C 1.0 2.0 3.0
H 4.0 5.0 6.0
2
third
C 2.0 3.0 4.0
H 4.0 5.0 6.0
";
    let expected = support::read_all(
        &mut XyzReader::new(
            Cursor::new(bytes),
            Arc::clone(&topology),
            XyzReadOptions {
                length_unit: LengthUnit::Nanometer,
                ..Default::default()
            },
        )
        .unwrap(),
    );
    assert_eq!(
        expected
            .iter()
            .map(|frame| frame.positions().values()[0].x)
            .collect::<Vec<_>>(),
        [0.0, 1.0, 2.0]
    );
    let mut indexed = IndexedXyzReader::new(
        support::cursor_after_leading_bytes(bytes),
        topology,
        XyzReadOptions {
            length_unit: LengthUnit::Nanometer,
            ..Default::default()
        },
    )
    .unwrap();
    support::assert_indexes_every_frame_from_its_start(&mut indexed, &expected);
}

#[test]
fn xyz_writer_is_strict_and_round_trips_without_owned_frames() {
    let topology = topology();
    let points = [Point3::new(1.25, 2.5, 3.75), Point3::new(4.0, 5.0, 6.0)];
    let mut buffer = Geometry::new(Positions::from_angstrom(points).unwrap());

    let mut writer = XyzWriter::new(
        Vec::new(),
        Arc::clone(&topology),
        None,
        TrajectoryWriteOptions {
            source_label: Some("memory.xyz".into()),
            ..TrajectoryWriteOptions::from(XyzWriteOptions {
                decimal_places: 4,
                comment: "round trip".into(),
                ..Default::default()
            })
        },
    )
    .unwrap();
    writer.write_frame(buffer.view(&topology)).unwrap();
    writer.write_frame(buffer.view(&topology)).unwrap();
    let bytes = writer.finish().unwrap();

    let mut reader = XyzReader::new(
        Cursor::new(bytes),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("round-trip.xyz".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut decoded = super::blank(&topology);
    assert!(reader.read_next(&mut decoded).unwrap());
    assert_eq!(decoded.positions().values(), buffer.positions().values());
    assert!(reader.read_next(&mut decoded).unwrap());
    assert!(!reader.read_next(&mut decoded).unwrap());

    buffer.set_step(Some(1));
    let mut strict = XyzWriter::new(
        Vec::new(),
        Arc::clone(&topology),
        None,
        TrajectoryWriteOptions {
            source_label: Some("strict.xyz".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Xyz)
        },
    )
    .unwrap();
    assert_eq!(
        codec_kind(&strict.write_frame(buffer.view(&topology)).unwrap_err()),
        Some(TrajectoryIoErrorKind::UnsupportedField)
    );
}

#[test]
fn path_detection_metadata_indexing_and_atomic_finish_are_bounded() {
    let topology = topology();
    let path = temporary_path(None);
    std::fs::write(&path, TWO_FRAMES).unwrap();
    let mut sequential = open_trajectory(
        &path,
        Arc::clone(&topology),
        TrajectoryOpenOptions::default(),
    )
    .unwrap();
    let report = sequential.open_report();
    assert_eq!(report.selected_format, TrajectoryFormat::Xyz);
    assert!(report
        .detection_evidence
        .contains(&FormatDetectionEvidence::MissingExtension));
    assert_eq!(sequential.metadata().atom_count, 2);
    assert_eq!(
        sequential.metadata().fields.positions,
        FieldAvailability::Required
    );
    assert_eq!(
        sequential.metadata().random_access,
        RandomAccessCapability::SequentialOnly
    );
    assert!(sequential.read_next(&mut super::blank(&topology)).unwrap());

    let indexed =
        open_indexed_trajectory(&path, Arc::clone(&topology), Default::default()).unwrap();
    assert_eq!(indexed.frame_count(), Some(2));
    assert_eq!(indexed.metadata().indexed_frame_count, Some(2));
    assert_eq!(
        indexed.metadata().random_access,
        RandomAccessCapability::Indexed
    );

    let mismatch = path.with_extension("dcd");
    std::fs::write(&mismatch, TWO_FRAMES).unwrap();
    assert_eq!(
        codec_kind(
            &open_trajectory(
                &mismatch,
                Arc::clone(&topology),
                TrajectoryOpenOptions::default()
            )
            .err()
            .unwrap()
        ),
        Some(TrajectoryIoErrorKind::FormatMismatch)
    );
    open_trajectory(
        &mismatch,
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            format_hint: TrajectoryFormatHint::Explicit(TrajectoryFormat::Xyz),
            ..Default::default()
        },
    )
    .unwrap();

    let output = temporary_path(Some("xyz"));
    let points = [Point3::new(1.0, 2.0, 3.0), Point3::new(4.0, 5.0, 6.0)];
    let buffer = Geometry::new(Positions::from_angstrom(points).unwrap());
    let mut writer = create_trajectory_writer(
        &output,
        Arc::clone(&topology),
        TrajectoryWriteOptions::new(TrajectoryFormat::Xyz),
    )
    .unwrap();
    writer.write_frame(buffer.view(&topology)).unwrap();
    assert!(!output.exists());
    writer.finish().unwrap();
    assert!(output.exists());
    open_trajectory(
        &output,
        Arc::clone(&topology),
        TrajectoryOpenOptions::default(),
    )
    .unwrap();

    let unfinished = temporary_path(Some("xyz"));
    {
        let mut writer = create_trajectory_writer(
            &unfinished,
            Arc::clone(&topology),
            TrajectoryWriteOptions::new(TrajectoryFormat::Xyz),
        )
        .unwrap();
        writer.write_frame(buffer.view(&topology)).unwrap();
    }
    assert!(!unfinished.exists());

    for file in [&path, &mismatch, &output, &unfinished] {
        let _ = std::fs::remove_file(file);
    }
}

#[test]
fn detection_restores_position_on_read_failure_and_honors_a_zero_byte_limit() {
    let mut reader = FailingDetectionReader {
        cursor: Cursor::new(b"prefix".to_vec()),
    };
    reader.seek(SeekFrom::Start(3)).unwrap();
    let error = detect_trajectory_format(
        &mut reader,
        "failing.xyz",
        TrajectoryFormatHint::Auto,
        &TrajectoryIoLimits::default(),
    )
    .unwrap_err();
    assert!(matches!(
        error,
        error if error.io_error_kind() == Some(io::ErrorKind::ConnectionReset)
    ));
    assert_eq!(reader.stream_position().unwrap(), 3);

    let mut cursor = Cursor::new(TWO_FRAMES.as_bytes());
    cursor.seek(SeekFrom::Start(2)).unwrap();
    let error = detect_trajectory_format(
        &mut cursor,
        "limited.xyz",
        TrajectoryFormatHint::Auto,
        &TrajectoryIoLimits {
            max_detection_bytes: 0,
            ..Default::default()
        },
    )
    .unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::LimitExceeded)
    );
    assert_eq!(cursor.stream_position().unwrap(), 2);
}

#[test]
fn xyz_exact_frame_and_index_limits_still_allow_clean_eof() {
    let topology = topology();
    let limits = TrajectoryIoLimits {
        max_frames: 2,
        max_index_entries: 2,
        max_index_bytes: 2 * std::mem::size_of::<u64>(),
        ..Default::default()
    };
    let mut reader = XyzReader::new(
        Cursor::new(TWO_FRAMES.as_bytes()),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: limits.clone(),
            source_label: Some("exact-limit.xyz".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut buffer = super::blank(&topology);
    assert!(reader.read_next(&mut buffer).unwrap());
    assert!(reader.read_next(&mut buffer).unwrap());
    assert!(!reader.read_next(&mut buffer).unwrap());

    let indexed = IndexedXyzReader::new(
        Cursor::new(TWO_FRAMES.as_bytes()),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits,
            source_label: Some("exact-index-limit.xyz".into()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(indexed.frame_count(), Some(2));
}

#[test]
fn xyz_frame_byte_limit_charges_exact_source_bytes_including_terminators() {
    let topology = support::linear_carbon_topology(1);
    // Each row is (input, its exact byte length); the frame is accepted at
    // that limit and rejected one byte below it.
    for (input, frame_bytes) in [
        ("1\r\n\r\nC 0 0 0\r\n", 14),
        ("1\n\nC 0 0 0\n", 11),
        ("1\n\nC 0 0 0", 10),
    ] {
        assert_eq!(input.len() as u64, frame_bytes);
        let read = |max_frame_bytes| {
            let mut reader = XyzReader::new(
                Cursor::new(input.as_bytes()),
                Arc::clone(&topology),
                TrajectoryOpenOptions {
                    limits: TrajectoryIoLimits {
                        max_frame_bytes,
                        ..Default::default()
                    },
                    source_label: Some("frame-bytes.xyz".into()),
                    ..Default::default()
                },
            )
            .unwrap();
            let mut buffer = super::blank(&topology);
            let first = reader.read_next(&mut buffer);
            (first, point_xs(&buffer), reader.read_next(&mut buffer))
        };

        let (first, xs, eof) = read(frame_bytes);
        assert!(first.unwrap(), "{input:?}");
        assert_eq!(xs, [0.0]);
        assert!(!eof.unwrap(), "{input:?}");

        let (first, _, _) = read(frame_bytes - 1);
        assert_eq!(
            first.map_err(seen),
            Err(codec_error(
                TrajectoryIoErrorKind::LimitExceeded,
                TrajectoryIoOperation::ReadHeader,
                TrajectoryFormat::Xyz,
                "frame-bytes.xyz",
                Some(0),
                &format!(
                    "The frame exceeds its record size limit: {frame_bytes} bytes of {}.",
                    frame_bytes - 1
                ),
            )
            .with_limit(LimitExceeded::new(
                Resource::RecordBytes,
                usize::try_from(frame_bytes - 1).unwrap(),
                usize::try_from(frame_bytes).unwrap(),
            ))),
            "{input:?}"
        );
    }
}

fn read_first_xyz_frame<R: BufRead>(
    stream: R,
    topology: &Arc<Topology>,
    max_scratch_bytes: usize,
) -> (Result<bool, TrajectoryIoError>, Geometry) {
    let mut reader = XyzReader::new(
        stream,
        Arc::clone(topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits {
                max_scratch_bytes,
                ..Default::default()
            },
            source_label: Some("scratch.xyz".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut destination = Geometry::default();
    let result = reader.read_next(&mut destination);
    if result == Ok(true) {
        assert_eq!(reader.read_next(&mut destination), Ok(false));
    }
    (result, destination)
}

#[test]
fn xyz_line_buffer_shares_the_scratch_budget_with_positions() {
    let topology = support::linear_carbon_topology(1);
    let comment = "x".repeat(4096);
    let input = format!("1\n{comment}\nC 0 0 0\n").into_bytes();
    let positions = std::mem::size_of::<Point3>();
    // The retained line buffer must hold the longest line, here the comment
    // with its terminator; the count and atom lines alone would fit.
    let required = positions + comment.len() + 1;
    let exceeded = |limit: usize| {
        codec_error(
            TrajectoryIoErrorKind::LimitExceeded,
            TrajectoryIoOperation::ReadHeader,
            TrajectoryFormat::Xyz,
            "scratch.xyz",
            Some(0),
            &format!(
                "The line buffer cannot grow. The buffers would exceed their limit of {limit} bytes."
            ),
        )
    };
    let untouched = support::buffer_snapshot(&Geometry::default());

    // A seven-byte buffer splits the comment across many chunks; the result
    // must not depend on how the stream is buffered.
    let streams = || -> [Box<dyn BufRead>; 2] {
        [
            Box::new(Cursor::new(input.clone())),
            Box::new(BufReader::with_capacity(7, Cursor::new(input.clone()))),
        ]
    };
    for max_scratch_bytes in [positions, required - 1] {
        for stream in streams() {
            let (result, destination) = read_first_xyz_frame(stream, &topology, max_scratch_bytes);
            assert_eq!(
                result.map_err(seen),
                Err(exceeded(max_scratch_bytes)),
                "{max_scratch_bytes}"
            );
            assert_eq!(support::buffer_snapshot(&destination), untouched);
        }
        let indexed = IndexedXyzReader::new(
            Cursor::new(input.clone()),
            Arc::clone(&topology),
            TrajectoryOpenOptions {
                limits: TrajectoryIoLimits {
                    max_scratch_bytes,
                    ..Default::default()
                },
                source_label: Some("scratch.xyz".into()),
                ..Default::default()
            },
        );
        assert_eq!(
            indexed.err().map(seen),
            Some(exceeded(max_scratch_bytes)),
            "{max_scratch_bytes}"
        );
    }
    for stream in streams() {
        let (result, destination) = read_first_xyz_frame(stream, &topology, required);
        assert_eq!(result, Ok(true));
        assert_eq!(point_xs(&destination), [0.0]);
    }
}

#[test]
fn xyz_limits_probe_but_do_not_parse_or_consume_frame_n_plus_one() {
    let topology = topology();
    let first = "2\nfirst\nC 0 1 2\nH 3 4 5\n";
    let second = "not-an-atom-count\nthis frame must never be parsed\n";
    let bytes = format!("{first}{second}").into_bytes();
    let second_offset = first.len() as u64;

    let (stream, control) = GuardedCursor::new(bytes.clone(), second_offset);
    let mut reader = XyzReader::new(
        stream,
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits {
                max_frames: 1,
                ..Default::default()
            },
            source_label: Some("guarded-sequential.xyz".into()),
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
    assert_eq!(control.probed_bytes(), 0);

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
        let error = IndexedXyzReader::new(
            stream,
            Arc::clone(&topology),
            TrajectoryOpenOptions {
                limits,
                source_label: Some("guarded-index.xyz".into()),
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
        assert_eq!(control.probed_bytes(), 0);
    }
}

#[test]
fn compressed_wrappers_and_insufficient_signatures_are_not_extension_dispatched() {
    let topology = topology();
    for (bytes, extension) in [(&b"\x1f\x8bgarbage"[..], "xyz"), (&b"not xyz"[..], "xyz")] {
        let path = temporary_path(Some(extension));
        std::fs::write(&path, bytes).unwrap();
        let error = open_trajectory(
            &path,
            Arc::clone(&topology),
            TrajectoryOpenOptions::default(),
        )
        .err()
        .unwrap();
        assert!(matches!(
            codec_kind(&error),
            Some(TrajectoryIoErrorKind::UnsupportedVariant | TrajectoryIoErrorKind::UnknownFormat)
        ));
        let _ = std::fs::remove_file(path);
    }
}

#[test]
fn independently_generated_ase_fixture_matches_expected_frames() {
    let topology = water_topology();
    let fixture = include_str!("../../fixtures/traj/ase-3.26.0-water.xyz");
    let digest = Sha256::digest(fixture.as_bytes());
    let actual_digest = digest
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect::<String>();
    assert_eq!(
        actual_digest,
        "91c41f2f0b02034c507bf564dc4084be991f4cc21418604fcb4864e0f2e805ea"
    );
    let mut reader = XyzReader::new(
        Cursor::new(fixture.as_bytes()),
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            limits: TrajectoryIoLimits::default(),
            source_label: Some("ase-3.26.0-water.xyz".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let mut buffer = super::blank(&topology);
    assert!(reader.read_next(&mut buffer).unwrap());
    assert_xs_close(&buffer, &[0.0, 0.09572, -0.0239987]);
    assert!(reader.read_next(&mut buffer).unwrap());
    assert_xs_close(&buffer, &[0.01, 0.10572, -0.0139987]);
    assert!(!reader.read_next(&mut buffer).unwrap());
}

#[allow(dead_code)]
fn assert_path_is_inside_temp(path: &Path) {
    assert!(path.starts_with(std::env::temp_dir()));
}

#[test]
fn xyz_streams_debug_their_options_and_progress_without_their_stream() {
    let topology = topology();
    let options = XyzReadOptions::default();
    let open_options = TrajectoryOpenOptions {
        source_label: Some("memory.xyz".into()),
        ..TrajectoryOpenOptions::from(options.clone())
    };
    let mut reader = XyzReader::new(
        Cursor::new(TWO_FRAMES.as_bytes()),
        Arc::clone(&topology),
        open_options.clone(),
    )
    .unwrap();
    let mut buffer = super::blank(&topology);
    assert!(reader.read_next(&mut buffer).unwrap());
    assert_eq!(
        format!("{reader:?}"),
        format!(
            "XyzReader {{ atom_count: 2, options: {options:?}, source_label: \"memory.xyz\", \
             frame_cursor: 1, .. }}"
        )
    );

    let indexed = IndexedXyzReader::new(
        Cursor::new(TWO_FRAMES.as_bytes()),
        Arc::clone(&topology),
        open_options,
    )
    .unwrap();
    assert_eq!(
        format!("{indexed:?}"),
        format!(
            "IndexedXyzReader {{ reader: XyzReader {{ atom_count: 2, options: {options:?}, \
             source_label: \"memory.xyz\", frame_cursor: 0, .. }}, frame_count: 2, .. }}"
        )
    );

    let write_options = XyzWriteOptions::default();
    let writer = XyzWriter::new(
        Vec::new(),
        Arc::clone(&topology),
        None,
        TrajectoryWriteOptions {
            source_label: Some("out.xyz".into()),
            ..TrajectoryWriteOptions::from(write_options.clone())
        },
    )
    .unwrap();
    assert_eq!(
        format!("{writer:?}"),
        format!(
            "XyzWriter {{ atom_count: 2, options: {write_options:?}, source_label: \"out.xyz\", \
             frame_count: 0, partial: false, .. }}"
        )
    );
}

#[test]
fn interpreted_xyz_topology_streams_every_frame_of_its_file() {
    // `kekule::xyz` interprets one frame into a topology in atom-line order;
    // the streaming reader then decodes all frames against it.
    let text = "3\nfirst\nO 0 0 0\nH 0.957 0 0\nH -0.24 0.927 0\n\
                3\nsecond\nO 0 0 0.1\nH 0.96 0 0.1\nH -0.25 0.93 0.1\n";
    let read = kekule::xyz::read(
        text,
        &kekule::xyz::XyzReadOptions {
            frame: kekule::xyz::XyzFrameSelection::First,
            ..Default::default()
        },
    )
    .unwrap();
    let topology = read.structure.shared_topology();
    assert_eq!(topology.bond_count(), 2);
    let mut reader = XyzReader::new(
        Cursor::new(text.as_bytes()),
        topology,
        XyzReadOptions::default(),
    )
    .unwrap();
    let mut frame = Geometry::default();
    let mut z = Vec::new();
    while reader.read_next(&mut frame).unwrap() {
        z.push(
            frame
                .positions()
                .get(0)
                .unwrap()
                .scaled(Length::from_nm(1.0).as_angstrom())
                .z,
        );
    }
    assert_eq!(z.len(), 2);
    assert!((z[1] - 0.1).abs() < 1e-12);
}

const WATER: &str = "3\nwater\nO 0.000 0.000 0.000\nH 0.957 0.000 0.000\nH -0.240 0.927 0.000\n";

/// Frame `frame` of `text`, read by `kekule::xyz` as a structure.
fn xyz_frame(text: &str, frame: usize) -> kekule::xyz::XyzRead {
    kekule::xyz::read(
        text,
        &kekule::xyz::XyzReadOptions {
            frame: XyzFrameSelection::Index(frame),
            ..Default::default()
        },
    )
    .unwrap()
}

/// Asserts that `positions` are the decimal coordinates `expected` of an XYZ
/// file, in angstroms, up to the rounding of their storage in nanometres.
fn assert_angstrom(positions: &Positions, expected: [[f64; 3]; 3]) {
    assert_eq!(positions.len(), expected.len());
    for (index, expected) in expected.into_iter().enumerate() {
        let point = positions
            .get(index)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom());
        for (actual, expected) in [point.x, point.y, point.z].into_iter().zip(expected) {
            assert!((actual - expected).abs() <= 1e-12, "{actual} != {expected}");
        }
    }
}

#[test]
fn multi_frame_xyz_reads_against_the_topology_of_its_first_frame() {
    let stretched = "3\nstretched\nO 0 0 0\nH 1.0 0 0\nH -0.25 0.95 0\n";
    let text = format!("{WATER}{stretched}");
    let topology = xyz_frame(&text, 0).structure.shared_topology();
    assert_eq!(topology.atom_count(), 3);
    assert_eq!(topology.bond_count(), 2);
    let mut reader = XyzReader::new(
        Cursor::new(text.as_bytes()),
        Arc::clone(&topology),
        XyzReadOptions::default(),
    )
    .unwrap();
    let frames = support::read_all(&mut reader);
    assert_eq!(frames.len(), 2);
    // An XYZ file states no time or step; each frame's coordinates are its
    // geometry's.
    assert!(frames
        .iter()
        .all(|frame| frame.time().is_none() && frame.step().is_none()));
    let expected = [
        [[0.0, 0.0, 0.0], [0.957, 0.0, 0.0], [-0.24, 0.927, 0.0]],
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-0.25, 0.95, 0.0]],
    ];
    for (frame, expected) in frames.iter().zip(expected) {
        assert_angstrom(frame.positions(), expected);
    }

    // One frame of the file: its comment and coordinates as `kekule::xyz`
    // reads it, and the same coordinates from an indexed reader.
    let second = xyz_frame(&text, 1);
    assert_eq!((second.frame, second.comment.as_str()), (1, "stretched"));
    assert_angstrom(second.structure.positions(), expected[1]);
    let mut indexed = IndexedXyzReader::new(
        Cursor::new(text.as_bytes()),
        topology,
        XyzReadOptions::default(),
    )
    .unwrap();
    let mut frame = Geometry::default();
    indexed.read_frame(1, &mut frame).unwrap();
    assert_angstrom(frame.positions(), expected[1]);
}

#[test]
fn later_xyz_frames_must_list_the_atoms_of_the_topology() {
    let read_second = |frame: &str| {
        let text = format!("{WATER}{frame}");
        let topology = xyz_frame(&text, 0).structure.shared_topology();
        let mut reader = XyzReader::new(
            Cursor::new(text.into_bytes()),
            topology,
            XyzReadOptions::default(),
        )
        .unwrap();
        let mut buffer = Geometry::default();
        assert!(reader.read_next(&mut buffer).unwrap());
        reader.read_next(&mut buffer)
    };
    // Other elements fail, naming the frame.
    let error = read_second("3\n\nS 0 0 0\nH 0.957 0 0\nH -0.24 0.927 0\n").unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::InconsistentMetadata)
    );
    assert_eq!(error.frame(), Some(1));
    // An invalid element in a later frame fails as it would in the first.
    let error = read_second("3\n\nXx 0 0 0\nH 1 0 0\nH 0 1 0\n").unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::InvalidFrame)
    );
    assert_eq!(error.frame(), Some(1));
    assert!(error.to_string().contains("neither an element symbol"));
    // The frames are not interpreted again: distances that give other bonds
    // read against the topology of the first frame.
    assert!(read_second("3\n\nO 0 0 0\nH 0.957 0 0\nH -2.4 9.3 0\n").unwrap());
}

/// A reader that counts the bytes taken from it.
struct Counting<'a> {
    bytes: &'a [u8],
    taken: std::rc::Rc<std::cell::Cell<usize>>,
}

impl Read for Counting<'_> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let read = Read::read(&mut self.bytes, buffer)?;
        self.taken.set(self.taken.get() + read);
        Ok(read)
    }
}

#[test]
fn the_first_xyz_frame_streams_without_the_rest_of_the_input() {
    // A complete frame, a frame cut short, and a long tail.
    let first = "1\nhelium\nHe 0 0 0\n";
    let text = format!("{first}2\n\nHe 0 0 0\n{}", "x".repeat(1 << 20));
    // The whole input does not parse, so `kekule::xyz` reads none of it.
    let error = kekule::xyz::read(
        &text,
        &kekule::xyz::XyzReadOptions {
            frame: XyzFrameSelection::First,
            ..Default::default()
        },
    )
    .unwrap_err();
    assert_eq!(error.kind(), kekule::diagnostics::DiagnosticKind::Syntax);
    assert_eq!(error.location().map(|at| at.line()), Some(7));
    let helium = kekule::xyz::read(first, &Default::default()).unwrap();
    assert_eq!(helium.comment, "helium");
    let taken = std::rc::Rc::new(std::cell::Cell::new(0));
    let stream = BufReader::new(Counting {
        bytes: text.as_bytes(),
        taken: std::rc::Rc::clone(&taken),
    });
    let mut reader = XyzReader::new(
        stream,
        helium.structure.shared_topology(),
        XyzReadOptions::default(),
    )
    .unwrap();
    let mut frame = Geometry::default();
    assert!(reader.read_next(&mut frame).unwrap());
    assert_eq!(frame.positions().len(), 1);
    // One buffer's worth at most.
    assert!(taken.get() <= 8 * 1024, "{} bytes read", taken.get());
    // The second frame fails.
    let error = reader.read_next(&mut frame).unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::InconsistentAtomCount)
    );
    assert_eq!(error.frame(), Some(1));
}

#[test]
fn xyz_writer_reads_inferred_hydrogens_from_its_perception() {
    use kekule::diagnostics::{DiagnosticKind, TopologyMismatch};
    use kekule::perception::Perception;
    use kekule::xyz::XyzSource;

    // Acetaldehyde: both carbons have inferred hydrogens, the oxygen none.
    let structure = |source: &str| {
        let topology = kekule::smiles::read(source, &Default::default())
            .unwrap()
            .topology;
        let points = vec![Point3::new(0.0, 0.0, 0.0); topology.atom_count()];
        kekule::structure::Structure::new(topology, Positions::from_angstrom(points).unwrap())
            .unwrap()
    };
    let acetaldehyde = structure("CC=O");
    let topology = acetaldehyde.shared_topology();
    let omissions = |hydrogens| {
        [
            WriteOmission::Bonds { bonds: 2 },
            WriteOmission::ImplicitHydrogens { atoms: hydrogens },
        ]
    };
    let write = |perception: Option<&Perception>| {
        let mut writer = XyzWriter::new(
            Vec::new(),
            Arc::clone(&topology),
            perception,
            XyzWriteOptions::default(),
        )?;
        writer.write_frame(acetaldehyde.as_structure_view())?;
        let report = writer.report().clone();
        Ok::<_, TrajectoryIoError>((String::from_utf8(writer.finish()?).unwrap(), report))
    };

    // Without a perception every inferred count is unknown, so possibly
    // omitted, as the format-agnostic writers report it.
    let (text, report) = write(None).unwrap();
    assert_eq!(report.omissions, omissions(3));
    let mut stream = Cursor::new(Vec::new());
    let set = kekule::structure::StructureSet::from_structures([acetaldehyde.clone()]).unwrap();
    let generic = kekule_traj::io::write_structure_set_to(
        &mut stream,
        &set,
        TrajectoryWriteOptions::from(XyzWriteOptions::default()),
    )
    .unwrap();
    assert_eq!(generic, report);
    assert_eq!(String::from_utf8(stream.into_inner()).unwrap(), text);

    // A perception gives the counts: the oxygen has no hydrogens. The text
    // and the report are those of `kekule::xyz::write` with the same
    // perception.
    let perception = Perception::of(&topology).unwrap();
    let (perceived_text, perceived) = write(Some(&perception)).unwrap();
    assert_eq!(perceived.omissions, omissions(2));
    assert_eq!(perceived_text, text);
    let mut source = XyzSource::structure(&acetaldehyde);
    source.perception = Some(&perception);
    let (structure_text, structure_report) =
        kekule::xyz::write(source, XyzWriteOptions::default()).unwrap();
    assert_eq!((structure_text, structure_report), (text, perceived));

    // The perception of another topology does not fit, and nothing is
    // written.
    let other = structure("CC=O");
    let foreign = Perception::of(other.topology()).unwrap();
    let mut sink = Vec::new();
    let error = XyzWriter::new(
        &mut sink,
        Arc::clone(&topology),
        Some(&foreign),
        XyzWriteOptions::default(),
    )
    .unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::InvalidFrame)
    );
    assert_eq!(error.operation(), Some(TrajectoryIoOperation::Open));
    let mut source = XyzSource::structure(&acetaldehyde);
    source.perception = Some(&foreign);
    let structure_error = kekule::xyz::write(source, XyzWriteOptions::default()).unwrap_err();
    assert_eq!(structure_error.kind(), DiagnosticKind::Inconsistent);
    assert_eq!(
        std::error::Error::source(&structure_error)
            .and_then(|source| source.downcast_ref::<TopologyMismatch>())
            .copied(),
        Some(TopologyMismatch::Perception)
    );
    // The trajectory error words the structure writer's failure and keeps
    // its cause.
    assert_eq!(
        error.to_string(),
        format!("Cannot open the XYZ trajectory \"xyz stream\". {structure_error}")
    );
    assert_eq!(
        std::error::Error::source(&error)
            .and_then(|source| source.downcast_ref::<TopologyMismatch>())
            .copied(),
        Some(TopologyMismatch::Perception)
    );
    assert!(sink.is_empty());
}

/// Writes one all-zero frame of `topology` and returns the text and report.
fn write_one_frame(topology: Arc<Topology>) -> (String, WriteReport) {
    let points = vec![Point3::new(0.0, 0.0, 0.0); topology.atom_count()];
    let buffer = Geometry::new(Positions::from_angstrom(points).unwrap());
    let mut writer = XyzWriter::new(
        Vec::new(),
        Arc::clone(&topology),
        None,
        TrajectoryWriteOptions {
            source_label: Some("report.xyz".into()),
            ..TrajectoryWriteOptions::from(XyzWriteOptions {
                decimal_places: 1,
                comment: "report".into(),
                ..Default::default()
            })
        },
    )
    .unwrap();
    writer.write_frame(buffer.view(&topology)).unwrap();
    let report = writer.report().clone();
    let text = String::from_utf8(writer.finish().unwrap()).unwrap();
    (text, report)
}

#[test]
fn xyz_writer_reports_the_charges_isotopes_and_hydrogens_it_leaves_out() {
    // Acetate labeled with carbon-13.
    let topology = Arc::new(
        kekule::smiles::read("[13CH3]C(=O)[O-]", &Default::default())
            .unwrap()
            .topology,
    );
    let oxide = AtomIndex::new(3);
    let (text, report) = write_one_frame(Arc::clone(&topology));
    // The writer holds no perception, so the carbonyl carbon and oxygen have
    // unknown inferred counts, which XYZ readers would fix at zero, as well as the methyl's
    // three fixed hydrogens.
    assert_eq!(
        report.omissions,
        [
            WriteOmission::Bonds { bonds: 3 },
            WriteOmission::ImplicitHydrogens { atoms: 3 },
            WriteOmission::FormalCharges {
                atoms: 1,
                first: Some(oxide),
            },
            WriteOmission::Isotopes { atoms: 1 },
        ]
    );
    // The text is elements and coordinates only, whatever the report says.
    assert_eq!(
        text,
        "4
report
C 0.0 0.0 0.0
C 0.0 0.0 0.0
O 0.0 0.0 0.0
O 0.0 0.0 0.0
"
    );
}

const DIPEPTIDE: &str =
    "ATOM      1  N   ALA A   1      -0.677  -1.230  -0.491  1.00  0.00           N
ATOM      2  CA  ALA A   1      -0.001   0.064  -0.491  1.00  0.00           C
ATOM      3  C   ALA A   1       1.499  -0.110  -0.491  1.00  0.00           C
ATOM      4  O   ALA A   1       2.030  -1.227  -0.502  1.00  0.00           O
ATOM      5  CB  ALA A   1      -0.509   0.856   0.727  1.00  0.00           C
ATOM      6  N   GLY A   2       2.250   0.989  -0.479  1.00  0.00           N
ATOM      7  CA  GLY A   2       3.700   0.871  -0.479  1.00  0.00           C
ATOM      8  C   GLY A   2       4.250   2.290  -0.479  1.00  0.00           C
ATOM      9  O   GLY A   2       3.500   3.250  -0.479  1.00  0.00           O
ATOM     10  OXT GLY A   2       5.480   2.400  -0.479  1.00  0.00           O
END
";

#[test]
fn xyz_writer_reports_the_atom_sites_and_hydrogens_of_a_protein() {
    let interpretation = kekule::pdb::parse_str(DIPEPTIDE, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    let topology = interpretation.structure().shared_topology();
    let amine = AtomIndex::new(0);
    let (_, report) = write_one_frame(Arc::clone(&topology));
    // Heavy atoms only: every implicit count is inferred and unknown to the
    // writer, which holds no perception,
    // and the termini take their pH 7 charges.
    assert_eq!(
        report.omissions,
        [
            WriteOmission::Bonds { bonds: 9 },
            WriteOmission::ImplicitHydrogens { atoms: 10 },
            WriteOmission::FormalCharges {
                atoms: 2,
                first: Some(amine),
            },
            WriteOmission::AtomSites { atoms: 10 },
        ]
    );
}

#[test]
fn an_interpreted_xyz_structure_loses_only_its_bonds() {
    let text = "3
water
O 0 0 0
H 0.957 0 0
H -0.24 0.927 0
";
    let read = kekule::xyz::read(text, &Default::default()).unwrap();
    let topology = read.structure.shared_topology();
    // Interpretation fixes every count at zero and gives unnamed sites.
    let bonds = [WriteOmission::Bonds { bonds: 2 }];
    let (_, report) = write_one_frame(Arc::clone(&topology));
    assert_eq!(report.omissions, bonds);

    // Path writers and `write_structure_set` return the codec's report; DCD
    // stores coordinates for a separately supplied topology, so it omits
    // nothing.
    for (extension, expected) in [("xyz", &bonds[..]), ("dcd", &[])] {
        let path = temporary_path(Some(extension));
        let writer =
            create_trajectory_writer(&path, Arc::clone(&topology), Default::default()).unwrap();
        assert_eq!(writer.report().omissions, expected);
    }
    let set = support::time_ordered(
        Arc::clone(&topology),
        [support::Frame::new(read.structure.positions().clone())],
    );
    let path = temporary_path(Some("xyz"));
    let saved = kekule_traj::io::write_structure_set(&path, &set, Default::default());
    let _ = std::fs::remove_file(&path);
    assert_eq!(saved.unwrap().omissions, bonds);
}

#[test]
fn xyz_options_refuse_invalid_values_when_a_writer_opens() {
    use kekule::diagnostics::{
        DiagnosticKind, Format, FormatError, FormatStage, LimitExceeded, Resource,
    };

    // The format, stage, kind, record, exceeded limit, and message.
    let failure = |error: FormatError| {
        (
            (error.format(), error.stage(), error.kind(), error.record()),
            error.limit_exceeded(),
            error.to_string(),
        )
    };
    let refused = |kind, limit: Option<LimitExceeded>, message: &str| {
        (
            (Format::Xyz, FormatStage::Write, kind, None),
            limit,
            format!("Cannot write the XYZ output. {message}"),
        )
    };
    let topology = build_topology(&["C", "Cl"], &[(0, 1)]);
    let open = |options: XyzWriteOptions| {
        kekule::xyz::XyzFrameWriter::new(Arc::clone(&topology), options, None).map(|_| ())
    };
    let decimal_places = |decimal_places| XyzWriteOptions {
        decimal_places,
        ..XyzWriteOptions::default()
    };
    let comment = |comment: String| XyzWriteOptions {
        comment,
        ..XyzWriteOptions::default()
    };
    assert_eq!(
        failure(open(decimal_places(18)).unwrap_err()),
        refused(
            DiagnosticKind::InvalidValue,
            None,
            "The decimal precision is 18 places, more than 17."
        )
    );
    assert!(open(decimal_places(17)).is_ok());
    for text in ["two\nlines", "two\rlines"] {
        assert_eq!(
            failure(open(comment(text.into())).unwrap_err()),
            refused(
                DiagnosticKind::InvalidValue,
                None,
                "The comment contains a line break."
            )
        );
    }
    assert_eq!(
        failure(open(comment("x".repeat(1_048_577))).unwrap_err()),
        refused(
            DiagnosticKind::Limit,
            Some(LimitExceeded::new(
                Resource::ValueBytes,
                1_048_576,
                1_048_577
            )),
            "The comment exceeds its value size limit: 1,048,577 bytes of 1,048,576."
        )
    );
    assert!(open(comment("x".repeat(1_048_576))).is_ok());
}

/// The x coordinates, in nanometres, of every frame `text` holds, read
/// sequentially and indexed under `options`, after checking that the
/// structure reader takes the text too and finds as many frames.
fn frame_xs(text: &str, options: &XyzReadOptions) -> Result<Vec<Vec<f64>>, TrajectoryIoError> {
    let topology = build_topology(&["C", "Cl"], &[(0, 1)]);
    let mut reader = XyzReader::new(
        Cursor::new(text.as_bytes()),
        Arc::clone(&topology),
        TrajectoryOpenOptions::from(options.clone()),
    )?;
    let mut buffer = Geometry::default();
    let mut frames = Vec::new();
    while reader.read_next(&mut buffer)? {
        frames.push(point_xs(&buffer));
    }
    let mut indexed = IndexedXyzReader::new(
        Cursor::new(text.as_bytes()),
        topology,
        TrajectoryOpenOptions::from(options.clone()),
    )?;
    assert_eq!(indexed.frame_count(), Some(frames.len()), "{text:?}");
    for (index, xs) in frames.iter().enumerate() {
        indexed.read_frame(index, &mut buffer)?;
        assert_eq!(&point_xs(&buffer), xs, "{text:?}");
    }
    assert_eq!(structure_frame_count(text), frames.len(), "{text:?}");
    Ok(frames)
}

/// The number of frames `kekule::xyz::read` finds in `text`, which it must
/// parse: the last frame it reads, plus one, as the next is not in the input.
fn structure_frame_count(text: &str) -> usize {
    let read = |frame| {
        kekule::xyz::read(
            text,
            &kekule::xyz::XyzReadOptions {
                frame: XyzFrameSelection::Index(frame),
                lenient: true,
                ..Default::default()
            },
        )
    };
    let mut count = 0;
    loop {
        match read(count) {
            Ok(read) => assert_eq!(read.frame, count, "{text:?}"),
            Err(error) => {
                assert!(
                    matches!(
                        error.detail(),
                        Some(
                            kekule::diagnostics::FormatErrorDetail::UnknownRequestedModel { .. }
                                | kekule::diagnostics::FormatErrorDetail::NoCoordinateModels
                        )
                    ),
                    "{text:?}: {error}"
                );
                return count;
            }
        }
        count += 1;
    }
}

/// Fails unless `frames` holds the x coordinates `expected`, in angstrom.
fn assert_frames(frames: &[Vec<f64>], expected: &[[f64; 2]], context: &str) {
    assert_eq!(frames.len(), expected.len(), "{context}");
    for (frame, expected) in frames.iter().zip(expected) {
        assert_eq!(frame.len(), 2, "{context}");
        for (x, expected) in frame.iter().zip(expected) {
            assert!((x * 10.0 - expected).abs() < 1e-12, "{context}: {frame:?}");
        }
    }
}

#[test]
fn xyz_trajectories_read_the_atom_lines_the_structure_parser_reads() {
    let strict = XyzReadOptions::default();
    for text in [
        // Blank lines after the last frame.
        "2\nfirst\nC 0 0 0\nCl 1 0 0\n\n \n",
        // Element symbols in any letter case, and atomic numbers.
        "2\nfirst\nc 0 0 0\nCL 1 0 0\n",
        "2\nfirst\n6 0 0 0\n17 1 0 0\n",
        // Lines that end with CR alone, or a mix.
        "2\rfirst\rC 0 0 0\rCl 1 0 0\r",
        "2\r\nfirst\rC 0 0 0\nCl 1 0 0",
    ] {
        assert_frames(&frame_xs(text, &strict).unwrap(), &[[0.0, 1.0]], text);
    }
    let two = "2\rfirst\rC 0 0 0\rCl 1 0 0\r2\r\nsecond\r\nC 2 0 0\r\nCl 3 0 0\r\n";
    assert_frames(
        &frame_xs(two, &strict).unwrap(),
        &[[0.0, 1.0], [2.0, 3.0]],
        two,
    );

    // Columns after the coordinates, as extended XYZ writes them.
    let extended = "2\nProperties=species:S:1:pos:R:3:charge:R:1\nC 0 0 0 0.5\nCl 1 0 0 -0.5\n";
    let error = frame_xs(extended, &strict).unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::UnsupportedVariant)
    );
    assert!(error
        .to_string()
        .contains("Atom line 1 has columns after its coordinates."));
    let report = XyzReadOptions {
        extra_columns: UnsupportedContent::Report,
        ..Default::default()
    };
    assert_frames(
        &frame_xs(extended, &report).unwrap(),
        &[[0.0, 1.0]],
        extended,
    );

    // Content after a blank line is not a frame.
    let error = frame_xs("2\nfirst\nC 0 0 0\nCl 1 0 0\n\n2\n", &strict).unwrap_err();
    assert_eq!(
        codec_kind(&error),
        Some(TrajectoryIoErrorKind::InvalidFrame)
    );
    assert!(error
        .to_string()
        .contains("Content follows a blank line after the last frame."));
    let error = frame_xs("2\nfirst\nXx 0 0 0\nCl 1 0 0\n", &strict).unwrap_err();
    assert!(error.to_string().contains("neither an element symbol"));
}

#[test]
fn xyz_trajectories_reject_the_frames_the_structure_parser_rejects() {
    use kekule::diagnostics::DiagnosticKind::{InvalidValue, Syntax};
    use TrajectoryIoErrorKind::{InvalidFrame, TruncatedRecord};
    let strict = || TrajectoryOpenOptions::from(XyzReadOptions::default());
    for (text, parse, stream) in [
        ("two\nfirst\nC 0 0 0\nCl 1 0 0\n", Syntax, InvalidFrame),
        ("0\nfirst\n", InvalidValue, InvalidFrame),
        ("2\n", Syntax, TruncatedRecord),
        ("2\nfirst\nC 0 0 0\n", Syntax, TruncatedRecord),
        ("2\nfirst\nC 0 0\nCl 1 0 0\n", Syntax, InvalidFrame),
        (
            "2\nfirst\nC 0 zero 0\nCl 1 0 0\n",
            InvalidValue,
            InvalidFrame,
        ),
        (
            "2\nfirst\nC 0 0 inf\nCl 1 0 0\n",
            InvalidValue,
            InvalidFrame,
        ),
        ("2\nfirst\nC 0 0 0\nCl 1 0 0\n\nC\n", Syntax, InvalidFrame),
    ] {
        let first = kekule::xyz::XyzReadOptions {
            frame: XyzFrameSelection::First,
            ..Default::default()
        };
        let error = kekule::xyz::read(text, &first).unwrap_err();
        assert_eq!(
            error.stage(),
            kekule::diagnostics::FormatStage::Parse,
            "{text:?}"
        );
        assert_eq!(error.kind(), parse, "{text:?}");
        let topology = build_topology(&["C", "Cl"], &[(0, 1)]);
        let mut reader = XyzReader::new(
            Cursor::new(text.as_bytes()),
            Arc::clone(&topology),
            strict(),
        )
        .unwrap();
        let mut buffer = Geometry::default();
        let error = loop {
            match reader.read_next(&mut buffer) {
                Ok(true) => {}
                Ok(false) => panic!("{text:?} reads"),
                Err(error) => break error,
            }
        };
        assert_eq!(codec_kind(&error), Some(stream), "{text:?}");
        let error = IndexedXyzReader::new(Cursor::new(text.as_bytes()), topology, strict())
            .err()
            .unwrap();
        assert_eq!(codec_kind(&error), Some(stream), "{text:?}");
    }
}

#[test]
fn xyz_open_reports_count_the_frames_with_extra_columns() {
    let path = temporary_path(Some("xyz"));
    std::fs::write(
        &path,
        "2\none\nC 0 0 0 a\nCl 1 0 0\n2\ntwo\nC 0 0 0\nCl 1 0 0\n2\nthree\nC 0 0 0\nCl 1 0 0 b\n",
    )
    .unwrap();
    let topology = build_topology(&["C", "Cl"], &[(0, 1)]);
    let options = TrajectoryOpenOptions::from(XyzReadOptions {
        extra_columns: UnsupportedContent::Report,
        ..Default::default()
    });
    let reader = open_indexed_trajectory(&path, Arc::clone(&topology), options.clone().into());
    // Reopened from its index, the file is noted alike, and options that
    // reject the columns refuse the index.
    let reopen = |options: TrajectoryOpenOptions| {
        let bytes = reader.as_ref().unwrap().to_frame_index().to_bytes();
        open_indexed_trajectory(
            &path,
            Arc::clone(&topology),
            TrajectoryOpenOptions {
                frame_index: Some(bytes.as_slice().into()),
                ..options
            }
            .into(),
        )
    };
    let reopened = reopen(options).map(|reader| reader.open_report().notes.to_vec());
    let strict = reopen(TrajectoryOpenOptions::default()).err();
    std::fs::remove_file(&path).unwrap();
    let reader = reader.unwrap();
    assert_eq!(reader.frame_count(), Some(3));
    assert!(reader
        .open_report()
        .notes
        .contains(&TrajectoryOpenNote::XyzExtraColumns(2)));
    assert!(reopened
        .unwrap()
        .contains(&TrajectoryOpenNote::XyzExtraColumns(2)));
    let strict = strict.unwrap();
    assert_eq!(strict.kind(), TrajectoryIoErrorKind::UnsupportedVariant);
    assert!(strict.to_string().contains("covers 2 frames with columns"));
}

#[test]
fn a_growing_xyz_line_ending_in_cr_waits_for_its_lf() {
    let path = temporary_path(Some("xyz"));
    std::fs::write(&path, "2\r\nfirst\r\nC 0 0 0\r\nCl 1 0 0\r").unwrap();
    let topology = build_topology(&["C", "Cl"], &[(0, 1)]);
    let growing = TrajectoryOpenOptions {
        growing: true,
        ..Default::default()
    };
    let reader = open_indexed_trajectory(&path, Arc::clone(&topology), growing.clone().into());
    let complete = open_indexed_trajectory(&path, topology, Default::default());
    std::fs::remove_file(&path).unwrap();
    // The writer may not have written the LF of the last CRLF yet.
    assert_eq!(
        reader.unwrap_err().kind(),
        TrajectoryIoErrorKind::Incomplete
    );
    assert_eq!(complete.unwrap().frame_count(), Some(1));
}

#[test]
fn a_cancelled_xyz_scan_stops_in_the_blank_lines_after_the_last_frame() {
    let path = temporary_path(Some("xyz"));
    std::fs::write(&path, "2\nframe\nC 0 0 0\nH 1 0 0\n\n\n\n\n").unwrap();
    // The scan polls before frame 0 and after it. The third poll follows a
    // blank line, read for the next frame or, in a full index, for the end.
    let mut stopped = Vec::new();
    for limits in [
        TrajectoryIoLimits::default(),
        TrajectoryIoLimits {
            max_index_entries: 1,
            ..Default::default()
        },
    ] {
        let options = TrajectoryOpenOptions {
            limits,
            ..Default::default()
        };
        let polls = Arc::new(AtomicUsize::new(0));
        let counted = Arc::clone(&polls);
        let cancellation = Cancellation::new(move || counted.fetch_add(1, Ordering::Relaxed) >= 2);
        let cancelled = open_indexed_trajectory(
            &path,
            topology(),
            IndexedOpenOptions {
                open: options.clone(),
                cancellation: Some(cancellation),
                ..Default::default()
            },
        );
        let never = Cancellation::new(|| false);
        let finished = open_indexed_trajectory(
            &path,
            topology(),
            IndexedOpenOptions {
                open: options,
                cancellation: Some(never),
                ..Default::default()
            },
        );
        stopped.push((
            cancelled.err().map(|error| error.kind()),
            polls.load(Ordering::Relaxed),
            finished.map(|reader| reader.frame_count()).ok(),
        ));
    }
    std::fs::remove_file(&path).unwrap();
    for outcome in stopped {
        assert_eq!(
            outcome,
            (Some(TrajectoryIoErrorKind::Cancelled), 3, Some(Some(1)))
        );
    }
}
