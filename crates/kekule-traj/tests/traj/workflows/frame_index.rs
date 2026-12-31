use std::fs::{self, File, OpenOptions};
use std::io::{Cursor, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use kekule::diagnostics::{Cancellation, Cancelled, Progress, ProgressCallback};
use kekule::math::Point3;
use kekule::structure::{Geometry, Positions};
use kekule::topology::Topology;
use kekule::units::Time;
use kekule_traj::io::dcd::{DcdReadOptions, DcdTimePolicy};
use kekule_traj::io::trr::{TrrLambdaPolicy, TrrScalarPrecision, TrrWriteOptions, TrrWriter};
use kekule_traj::io::TrajectoryWriteOptions;
use kekule_traj::io::{
    open_indexed_trajectory, CoordinateEncoding, IndexedFileTrajectoryReader, IndexedOpenOptions,
    ScalarPrecision, TrajectoryFileFingerprint, TrajectoryFrameIndex, TrajectoryIoLimits,
    TrajectoryOpenNote, TrajectoryOpenOptions,
};
use kekule_traj::{
    SeekableTrajectoryReader, TrajectoryFormat, TrajectoryIoError, TrajectoryIoErrorKind,
    TrajectoryIoOperation, TrajectoryWriter,
};

use crate::support;
use support::{linear_carbon_topology, topology, Frame, FrameExt};

/// A scratch directory removed on drop.
struct Directory(PathBuf);

impl Directory {
    fn new() -> Self {
        static SEQUENCE: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "kekule-frame-index-{}-{}",
            std::process::id(),
            SEQUENCE.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }

    /// A copy of the named fixture in this directory.
    fn fixture(&self, name: &str) -> PathBuf {
        let path = self.0.join(name);
        fs::copy(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/traj")
                .join(name),
            &path,
        )
        .unwrap();
        path
    }
}

impl Drop for Directory {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

/// The externally supplied fixture of every format with its topology.
fn fixtures() -> [(&'static str, Arc<Topology>); 4] {
    [
        (
            "ase-3.26.0-water.xyz",
            topology(&["O", "H", "H"], &[(0, 1), (0, 2)]),
        ),
        (
            "mdanalysis-2.9.0-three-atoms.dcd",
            topology(&["C", "H", "O"], &[(0, 1), (0, 2)]),
        ),
        (
            "mdanalysis-2.9.0-three-atoms.trr",
            topology(&["C", "H", "O"], &[(0, 1), (0, 2)]),
        ),
        (
            "mdanalysis-2.9.0-twelve-atoms.xtc",
            linear_carbon_topology(12),
        ),
    ]
}

fn frames(reader: &mut IndexedFileTrajectoryReader) -> Vec<Frame> {
    let mut buffer = Geometry::default();
    (0..reader.frame_count().unwrap())
        .map(|index| {
            reader.read_frame(index, &mut buffer).unwrap();
            Frame::of(&buffer)
        })
        .collect()
}

fn reopen(
    path: &Path,
    topology: &Arc<Topology>,
    bytes: &[u8],
) -> Result<IndexedFileTrajectoryReader, TrajectoryIoError> {
    open_indexed_trajectory(
        path,
        Arc::clone(topology),
        TrajectoryOpenOptions {
            frame_index: Some(bytes.into()),
            ..Default::default()
        }
        .into(),
    )
}

/// Whether the reader scanned the file rather than use the cached index.
fn scanned(reader: &IndexedFileTrajectoryReader) -> bool {
    reader
        .open_report()
        .notes
        .iter()
        .any(|note| matches!(note, TrajectoryOpenNote::IndexVerified(_)))
}

/// The documented FNV-1a 64 checksum, so tests can forge valid encodings.
fn fnv1a(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |hash, &byte| {
        (hash ^ u64::from(byte)).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

/// Re-encodes `index` with `starts` as its frame offsets, the steps and times
/// of its first `starts.len()` frames, and a valid checksum.
fn forge(index: &TrajectoryFrameIndex, starts: &[u64]) -> Vec<u8> {
    let bytes = index.to_bytes();
    let mut forged = bytes[..48].to_vec();
    forged.extend_from_slice(&(starts.len() as u64).to_le_bytes());
    // The counts of skipped and extra-column frames.
    forged.extend_from_slice(&bytes[56..72]);
    for start in starts {
        forged.extend_from_slice(&start.to_le_bytes());
    }
    for step in index
        .steps()
        .map(|steps| &steps[..starts.len()])
        .unwrap_or_default()
    {
        forged.extend_from_slice(&step.to_le_bytes());
    }
    let times = index.times();
    for time in times
        .as_ref()
        .map(|times| &times[..starts.len()])
        .unwrap_or_default()
    {
        forged.extend_from_slice(&time.to_le_bytes());
    }
    let checksum = fnv1a(&forged);
    forged.extend_from_slice(&checksum.to_le_bytes());
    forged
}

/// Recomputes the checksum of an edited encoding.
fn reencode(bytes: &mut [u8]) {
    let body = bytes.len() - 8;
    let checksum = fnv1a(&bytes[..body]);
    bytes[body..].copy_from_slice(&checksum.to_le_bytes());
}

/// Checks that `index` holds exactly the steps and times, in picoseconds, of
/// `frames`.
fn assert_stamps(index: &TrajectoryFrameIndex, frames: &[Frame]) {
    let (steps, times): (Vec<_>, Vec<_>) = frames
        .iter()
        .map(|frame| (frame.step(), frame.time().map(|time| time.as_ps())))
        .unzip();
    let indexed_steps = index.steps().map_or_else(
        || vec![None; frames.len()],
        |steps| steps.iter().copied().map(Some).collect(),
    );
    let indexed_times = index.times().map_or_else(
        || vec![None; frames.len()],
        |times| times.iter().copied().map(Some).collect(),
    );
    assert_eq!(indexed_steps, steps);
    assert_eq!(indexed_times, times);
}

fn kind<T>(result: Result<T, TrajectoryIoError>) -> TrajectoryIoErrorKind {
    match result {
        Ok(_) => panic!("expected an error"),
        Err(error) => error.kind(),
    }
}

/// A progress callback and the reports it records.
fn recorder() -> (Arc<Mutex<Vec<Progress>>>, ProgressCallback) {
    let steps = Arc::new(Mutex::new(Vec::new()));
    let recorded = Arc::clone(&steps);
    let record = ProgressCallback::new(move |step| recorded.lock().unwrap().push(step));
    (steps, record)
}

#[test]
fn exported_indexes_reopen_every_format_with_identical_frames_and_metadata() {
    let directory = Directory::new();
    for (name, topology) in fixtures() {
        let path = directory.fixture(name);
        let size = fs::metadata(&path).unwrap().len();
        let (steps, record) = recorder();
        let options = IndexedOpenOptions {
            progress: Some(record),
            ..Default::default()
        };
        let mut built = open_indexed_trajectory(&path, Arc::clone(&topology), options).unwrap();
        let expected = frames(&mut built);
        assert!(expected.len() >= 2, "{name}");

        // Progress starts before the first frame, then advances one verified
        // frame at a time to the whole file: report `count` ends where frame
        // `count` starts, after `count` frames indexed.
        let steps = steps.lock().unwrap().clone();
        assert_eq!(steps.len(), expected.len() + 1, "{name}");
        let starts = built.to_frame_index().frame_offsets().to_vec();
        for (count, step) in steps.iter().enumerate() {
            assert_eq!(
                step.completed,
                starts.get(count).copied().unwrap_or(size),
                "{name}: report {count}"
            );
            assert_eq!(step.total, size);
            assert_eq!(step.items, Some(count as u64), "{name}: report {count}");
        }
        assert!(steps
            .windows(2)
            .all(|pair| pair[0].completed < pair[1].completed));
        assert_eq!(steps.last().unwrap().completed, size);

        let index = built.to_frame_index();
        assert_eq!(index.format(), built.metadata().format);
        assert_eq!(index.frame_count(), expected.len());
        assert_eq!(index.fingerprint().byte_count(), size);
        assert_eq!(
            index.fingerprint().modified(),
            fs::metadata(&path).unwrap().modified().ok()
        );
        // Steps and times are those the frames record, and survive encoding.
        let (has_steps, has_times) = match index.format() {
            TrajectoryFormat::Xyz => (false, false),
            TrajectoryFormat::Dcd => (true, false),
            _ => (true, true),
        };
        assert_eq!(index.steps().is_some(), has_steps, "{name}");
        assert_eq!(index.times().is_some(), has_times, "{name}");
        assert_stamps(&index, &expected);
        let bytes = index.to_bytes();
        let decoded =
            TrajectoryFrameIndex::from_bytes(&bytes, &TrajectoryIoLimits::default()).unwrap();
        assert_eq!(decoded, index);
        assert_stamps(&decoded, &expected);

        let mut reopened = reopen(&path, &topology, &bytes).unwrap();
        assert_eq!(reopened.metadata(), built.metadata(), "{name}");
        assert_eq!(reopened.to_frame_index(), index);
        assert_eq!(
            reopened.open_report().notes,
            [TrajectoryOpenNote::IndexImported {
                format: index.format(),
                appended_frames: 0,
            }]
        );
        // Random reads in any order, then sequential reads, match the scan.
        let mut buffer = Geometry::default();
        for index in (0..expected.len()).rev() {
            reopened.read_frame(index, &mut buffer).unwrap();
            assert_eq!(Frame::of(&buffer), expected[index], "{name}");
        }
        assert_eq!(support::read_all(&mut reopened), expected, "{name}");
        assert_eq!(
            reopened
                .read_frame(expected.len(), &mut buffer)
                .unwrap_err()
                .kind(),
            TrajectoryIoErrorKind::FrameIndexOutOfRange
        );
    }
}

#[test]
fn an_index_of_a_changed_or_different_file_is_ignored() {
    let directory = Directory::new();
    let xtc = directory.fixture("mdanalysis-2.9.0-twelve-atoms.xtc");
    let trr = directory.fixture("mdanalysis-2.9.0-three-atoms.trr");
    let xtc_topology = linear_carbon_topology(12);
    let trr_topology = topology(&["C", "H", "O"], &[(0, 1), (0, 2)]);
    let bytes = open_indexed_trajectory(&xtc, Arc::clone(&xtc_topology), Default::default())
        .unwrap()
        .to_frame_index()
        .to_bytes();
    // The file is scanned instead, with the scan's result.
    let ignored = |path: &Path, topology: &Arc<Topology>| {
        let fresh = open_indexed_trajectory(path, Arc::clone(topology), Default::default());
        match (reopen(path, topology, &bytes), fresh) {
            (Ok(mut reopened), Ok(mut fresh)) => {
                assert!(scanned(&reopened));
                assert_eq!(reopened.to_frame_index(), fresh.to_frame_index());
                assert_eq!(frames(&mut reopened), frames(&mut fresh));
            }
            (Err(error), Err(fresh)) => assert_eq!(error.to_string(), fresh.to_string()),
            (reopened, fresh) => panic!("{:?} and {:?}", reopened.err(), fresh.err()),
        }
    };

    // Another format.
    ignored(&trr, &trr_topology);
    let reopened = reopen(&trr, &trr_topology, &bytes).unwrap();
    assert_eq!(reopened.metadata().format, TrajectoryFormat::Trr);

    // The same content rewritten in place keeps its size; restoring the
    // modification time leaves only the content hash to notice.
    let modified = fs::metadata(&xtc).unwrap().modified().unwrap();
    let original = fs::read(&xtc).unwrap();
    let mut changed = original.clone();
    let middle = changed.len() / 2;
    changed[middle] ^= 0x40;
    fs::write(&xtc, &changed).unwrap();
    File::options()
        .write(true)
        .open(&xtc)
        .unwrap()
        .set_modified(modified)
        .unwrap();
    ignored(&xtc, &xtc_topology);

    // Restoring the bytes makes the index fit again, whatever the
    // modification time: an index matches content.
    fs::write(&xtc, &original).unwrap();
    assert!(!scanned(&reopen(&xtc, &xtc_topology, &bytes).unwrap()));

    // A file shorter than the indexed bytes is not the indexed file.
    fs::write(&xtc, &original[..original.len() - 1]).unwrap();
    ignored(&xtc, &xtc_topology);
}

#[test]
fn damaged_or_absent_index_bytes_are_ignored() {
    let directory = Directory::new();
    for (name, topology) in fixtures() {
        let path = directory.fixture(name);
        let index = open_indexed_trajectory(&path, Arc::clone(&topology), Default::default())
            .unwrap()
            .to_frame_index();
        let bytes = index.to_bytes();
        let mut damaged = bytes.clone();
        damaged[bytes.len() / 2] ^= 1;
        let mut newer = bytes.clone();
        newer[8..12].copy_from_slice(&u32::MAX.to_le_bytes());
        reencode(&mut newer);
        for cache in [
            Vec::new(),
            b"not an index".to_vec(),
            bytes[..bytes.len() - 1].to_vec(),
            damaged,
            newer,
        ] {
            let reopened = reopen(&path, &topology, &cache).unwrap();
            assert!(scanned(&reopened), "{name}");
            assert_eq!(reopened.to_frame_index(), index, "{name}");
        }
    }
}

#[test]
fn an_index_opens_the_file_grown_by_appending_and_indexes_only_the_new_frames() {
    let directory = Directory::new();
    for (name, topology) in fixtures() {
        let path = directory.fixture(name);
        let original = fs::read(&path).unwrap();
        let index = open_indexed_trajectory(&path, Arc::clone(&topology), Default::default())
            .unwrap()
            .to_frame_index();
        let starts = index.frame_offsets().to_vec();
        // Append a copy of the first frame, as a writer would, and count it
        // in a DCD header, whose count the fingerprint leaves out.
        let first = usize::try_from(starts[0]).unwrap()..usize::try_from(starts[1]).unwrap();
        let mut file = OpenOptions::new().append(true).open(&path).unwrap();
        file.write_all(&original[first.clone()]).unwrap();
        drop(file);
        if name.ends_with(".dcd") {
            let mut grown = fs::read(&path).unwrap();
            let count = u32::from_le_bytes(grown[8..12].try_into().unwrap()) + 1;
            grown[8..12].copy_from_slice(&count.to_le_bytes());
            fs::write(&path, &grown).unwrap();
        }
        // What a full scan of the grown file finds.
        let expected = frames(
            &mut open_indexed_trajectory(&path, Arc::clone(&topology), Default::default()).unwrap(),
        );
        assert_eq!(expected.len(), starts.len() + 1, "{name}");

        let (steps, record) = recorder();
        let result = open_indexed_trajectory(
            &path,
            Arc::clone(&topology),
            IndexedOpenOptions {
                open: TrajectoryOpenOptions {
                    frame_index: Some(index.to_bytes().into()),
                    ..Default::default()
                },
                progress: Some(record),
                ..Default::default()
            },
        );
        let mut reopened = result.unwrap();
        // Only the appended frame was scanned: from the end of the indexed
        // frames to the end of the file.
        let steps = steps.lock().unwrap().clone();
        assert_eq!(
            steps.iter().map(|step| step.completed).collect::<Vec<_>>(),
            [
                index.fingerprint().byte_count(),
                fs::metadata(&path).unwrap().len()
            ],
            "{name}"
        );
        // The frames counted include the imported ones.
        let indexed = index.frame_count() as u64;
        assert_eq!(
            steps.iter().map(|step| step.items).collect::<Vec<_>>(),
            [Some(indexed), Some(indexed + 1)],
            "{name}"
        );
        assert_eq!(frames(&mut reopened), expected, "{name}");
        assert_eq!(reopened.pending_byte_count(), 0);
        assert_eq!(
            reopened.open_report().notes,
            [TrajectoryOpenNote::IndexImported {
                format: index.format(),
                appended_frames: 1,
            }]
        );
        let extended = reopened.to_frame_index();
        assert_eq!(&extended.frame_offsets()[..starts.len()], &starts[..]);
        assert_eq!(
            extended.fingerprint(),
            &TrajectoryFileFingerprint::of_path(&path).unwrap()
        );
        assert!(index.fingerprint().is_prefix_of_path(&path).unwrap());
        assert!(!extended.fingerprint().same_content(index.fingerprint()));

        // A strict reader refuses a partial frame after the indexed ones;
        // a growing one leaves it pending.
        let partial = &original[first.start..first.end - 1];
        let mut file = OpenOptions::new().append(true).open(&path).unwrap();
        file.write_all(partial).unwrap();
        drop(file);
        let strict = open_indexed_trajectory(
            &path,
            Arc::clone(&topology),
            TrajectoryOpenOptions {
                frame_index: Some(extended.to_bytes().into()),
                ..Default::default()
            }
            .into(),
        );
        match name.rsplit('.').next() {
            // XYZ accepts a last line without its line break.
            Some("xyz") => {}
            _ => assert_eq!(
                strict.unwrap_err().kind(),
                TrajectoryIoErrorKind::TruncatedRecord,
                "{name}"
            ),
        }
        let growing = open_indexed_trajectory(
            &path,
            Arc::clone(&topology),
            TrajectoryOpenOptions {
                growing: true,
                frame_index: Some(extended.to_bytes().into()),
                ..Default::default()
            }
            .into(),
        )
        .unwrap();
        assert_eq!(growing.frame_count(), Some(expected.len()), "{name}");
        assert_eq!(growing.pending_byte_count(), partial.len() as u64, "{name}");
    }
}

#[test]
fn a_host_computes_stores_and_checks_file_fingerprints() {
    let directory = Directory::new();
    for (name, topology) in fixtures() {
        let path = directory.fixture(name);
        let index = open_indexed_trajectory(&path, topology, Default::default())
            .unwrap()
            .to_frame_index();
        let fingerprint = TrajectoryFileFingerprint::of_path(&path).unwrap();
        assert_eq!(&fingerprint, index.fingerprint(), "{name}");
        assert!(fingerprint.matches_path(&path).unwrap());

        // The stored forms decode to the same fingerprint.
        let text = fingerprint.to_string();
        assert_eq!(
            text.parse::<TrajectoryFileFingerprint>().unwrap(),
            fingerprint
        );
        assert_eq!(
            TrajectoryFileFingerprint::from_bytes(&fingerprint.to_bytes()).unwrap(),
            fingerprint
        );
    }

    // A relinked copy with another modification time has the same content
    // but no longer matches; a changed file has neither.
    let original = directory.fixture("mdanalysis-2.9.0-twelve-atoms.xtc");
    let recorded = TrajectoryFileFingerprint::of_path(&original).unwrap();
    let copy = directory.0.join("moved.xtc");
    fs::copy(&original, &copy).unwrap();
    let modified = fs::metadata(&original).unwrap().modified().unwrap();
    File::options()
        .write(true)
        .open(&copy)
        .unwrap()
        .set_modified(modified + std::time::Duration::from_secs(60))
        .unwrap();
    let relinked = TrajectoryFileFingerprint::of_path(&copy).unwrap();
    assert!(recorded.same_content(&relinked));
    assert!(!recorded.matches_path(&copy).unwrap());

    let mut changed = fs::read(&original).unwrap();
    let middle = changed.len() / 2;
    changed[middle] ^= 0x40;
    fs::write(&copy, &changed).unwrap();
    assert!(!recorded.same_content(&TrajectoryFileFingerprint::of_path(&copy).unwrap()));

    let missing = directory.0.join("missing.xtc");
    let error = TrajectoryFileFingerprint::of_path(&missing).unwrap_err();
    assert_eq!(error.kind(), TrajectoryIoErrorKind::Io);
    assert_eq!(error.operation(), Some(TrajectoryIoOperation::Open));
    assert_eq!(
        error.source_label(),
        Some(missing.display().to_string().as_str())
    );
    assert_eq!(
        kind(recorded.matches_path(&missing)),
        TrajectoryIoErrorKind::Io
    );
}

#[test]
fn forged_offsets_fail_the_frames_they_misplace_and_no_other() {
    let directory = Directory::new();
    for (name, topology) in fixtures() {
        let path = directory.fixture(name);
        let mut built =
            open_indexed_trajectory(&path, Arc::clone(&topology), Default::default()).unwrap();
        let expected = frames(&mut built);
        let index = built.to_frame_index();
        let starts = index.frame_offsets().to_vec();

        // A first offset that is not the file's first frame does not fit:
        // the file is scanned.
        for delta in [1_u64, 4] {
            let mut forged = starts.clone();
            forged[0] += delta;
            let mut reader = reopen(&path, &topology, &forge(&index, &forged)).unwrap();
            assert!(scanned(&reader), "{name}");
            assert_eq!(frames(&mut reader), expected, "{name}");
        }

        // A later offset moved off its frame boundary fails the frame before
        // it, which no longer ends there, and the frame itself, which does
        // not decode; every other frame still reads correctly.
        for moved in 1..starts.len() {
            for delta in [-4_i64, -1, 1, 4] {
                let mut forged = starts.clone();
                forged[moved] = forged[moved].checked_add_signed(delta).unwrap();
                let mut reader = reopen(&path, &topology, &forge(&index, &forged)).unwrap();
                let mut buffer = Geometry::default();
                for (frame, expected) in expected.iter().enumerate() {
                    let result = reader.read_frame(frame, &mut buffer);
                    if frame == moved - 1 {
                        let error = result.unwrap_err();
                        assert_eq!(error.kind(), TrajectoryIoErrorKind::IndexMismatch, "{name}");
                        assert_eq!(error.frame(), Some(frame));
                    } else if frame == moved {
                        assert!(result.is_err(), "{name} frame {frame} delta {delta}");
                    } else {
                        result.unwrap();
                        assert_eq!(&Frame::of(&buffer), expected, "{name}");
                    }
                }
            }
        }

        // Out-of-order offsets never decode, so the file is scanned.
        let mut swapped = starts.clone();
        swapped.swap(0, 1);
        let forged = forge(&index, &swapped);
        assert_eq!(
            kind(TrajectoryFrameIndex::from_bytes(
                &forged,
                &TrajectoryIoLimits::default()
            )),
            TrajectoryIoErrorKind::InvalidIndex
        );
        let mut reader = reopen(&path, &topology, &forged).unwrap();
        assert!(scanned(&reader), "{name}");
        assert_eq!(frames(&mut reader), expected, "{name}");
    }
}

#[test]
fn a_dcd_index_missing_a_frame_fails_the_frame_it_misplaces() {
    // The header's frame count is not checked: the index covers the whole
    // file, so its one frame does not end where the index says.
    let directory = Directory::new();
    let path = directory.fixture("mdanalysis-2.9.0-three-atoms.dcd");
    let topology = topology(&["C", "H", "O"], &[(0, 1), (0, 2)]);
    let index = open_indexed_trajectory(&path, Arc::clone(&topology), Default::default())
        .unwrap()
        .to_frame_index();
    let bytes = forge(&index, &index.frame_offsets()[..1]);
    let mut reader = reopen(&path, &topology, &bytes).unwrap();
    assert_eq!(reader.frame_count(), Some(1));
    let mut buffer = Geometry::default();
    assert_eq!(
        reader.read_frame(0, &mut buffer).unwrap_err().kind(),
        TrajectoryIoErrorKind::IndexMismatch
    );
}

#[test]
fn indexes_of_the_previous_version_are_rebuilt() {
    let directory = Directory::new();
    for (name, topology) in fixtures() {
        let path = directory.fixture(name);
        let index = open_indexed_trajectory(&path, Arc::clone(&topology), Default::default())
            .unwrap()
            .to_frame_index();
        // Version 1 had the header without step and time flags or frame
        // counts, then the offsets alone.
        let bytes = index.to_bytes();
        let mut previous = bytes[..56].to_vec();
        previous.extend_from_slice(&bytes[72..72 + 8 * index.frame_count()]);
        previous[8..12].copy_from_slice(&1_u32.to_le_bytes());
        previous[13] &= 1;
        previous.extend_from_slice(&[0; 8]);
        reencode(&mut previous);
        let error = TrajectoryFrameIndex::from_bytes(&previous, &TrajectoryIoLimits::default())
            .unwrap_err();
        assert_eq!(error.kind(), TrajectoryIoErrorKind::InvalidIndex, "{name}");
        assert!(error.to_string().contains("version 1"), "{name}");
        let reopened = reopen(&path, &topology, &previous).unwrap();
        assert!(scanned(&reopened), "{name}");
        assert_eq!(reopened.to_frame_index(), index, "{name}");
    }
}

#[test]
fn forged_times_and_steps_fail_their_frame_and_no_other() {
    let directory = Directory::new();
    for (name, topology) in &fixtures()[2..] {
        let path = directory.fixture(name);
        let mut built =
            open_indexed_trajectory(&path, Arc::clone(topology), Default::default()).unwrap();
        let expected = frames(&mut built);
        let bytes = built.to_frame_index().to_bytes();
        let count = expected.len();
        let steps_at = 72 + 8 * count;
        let times_at = steps_at + 8 * count;
        for (table, frame) in [(steps_at, 1), (times_at, count - 1)] {
            let mut forged = bytes.clone();
            forged[table + 8 * frame] ^= 1;
            reencode(&mut forged);
            let mut reader = reopen(&path, topology, &forged).unwrap();
            let mut buffer = Geometry::default();
            for (index, expected) in expected.iter().enumerate() {
                let result = reader.read_frame(index, &mut buffer);
                if index == frame {
                    let error = result.unwrap_err();
                    assert_eq!(error.kind(), TrajectoryIoErrorKind::IndexMismatch, "{name}");
                    assert_eq!(error.operation(), Some(TrajectoryIoOperation::ReadFrame));
                    assert_eq!(error.frame(), Some(frame));
                } else {
                    result.unwrap();
                    assert_eq!(&Frame::of(&buffer), expected, "{name}");
                }
            }
        }
    }
}

#[test]
fn dcd_indexes_record_times_under_the_header_delta_policy_they_were_built_with() {
    let directory = Directory::new();
    let path = directory.fixture("mdanalysis-2.9.0-three-atoms.dcd");
    let topology = topology(&["C", "H", "O"], &[(0, 1), (0, 2)]);
    let with_policy = |policy| TrajectoryOpenOptions {
        dcd_options: DcdReadOptions {
            time_policy: policy,
        },
        ..Default::default()
    };
    let timed = with_policy(DcdTimePolicy::HeaderDelta {
        unit: Time::from_fs(1.0),
    });
    let mut built =
        open_indexed_trajectory(&path, Arc::clone(&topology), timed.clone().into()).unwrap();
    let expected = frames(&mut built);
    let index = built.to_frame_index();
    assert!(index.times().is_some());
    assert_stamps(&index, &expected);
    let bytes = index.to_bytes();
    assert_eq!(bytes[13], 0b110);
    let decoded = TrajectoryFrameIndex::from_bytes(&bytes, &TrajectoryIoLimits::default()).unwrap();
    assert_stamps(&decoded, &expected);

    // The same policy reopens it with the same frames.
    let mut reopened = open_indexed_trajectory(
        &path,
        Arc::clone(&topology),
        TrajectoryOpenOptions {
            frame_index: Some(bytes.as_slice().into()),
            ..timed
        }
        .into(),
    )
    .unwrap();
    assert!(!scanned(&reopened));
    assert_eq!(frames(&mut reopened), expected);
    assert_eq!(reopened.to_frame_index(), index);

    // Another policy would give the frames other times than the index, so
    // the file is scanned under it.
    for policy in [
        DcdTimePolicy::Absent,
        DcdTimePolicy::HeaderDelta {
            unit: Time::from_ps(1.0),
        },
    ] {
        let mut reopened = open_indexed_trajectory(
            &path,
            Arc::clone(&topology),
            TrajectoryOpenOptions {
                frame_index: Some(bytes.as_slice().into()),
                ..with_policy(policy)
            }
            .into(),
        )
        .unwrap();
        assert!(scanned(&reopened));
        let mut fresh =
            open_indexed_trajectory(&path, Arc::clone(&topology), with_policy(policy).into())
                .unwrap();
        assert_eq!(frames(&mut reopened), frames(&mut fresh));
        assert_ne!(reopened.to_frame_index(), index);
    }
}

#[test]
fn opening_from_an_index_respects_the_index_limits() {
    let directory = Directory::new();
    let path = directory.fixture("mdanalysis-2.9.0-twelve-atoms.xtc");
    let topology = linear_carbon_topology(12);
    let index = open_indexed_trajectory(&path, Arc::clone(&topology), Default::default())
        .unwrap()
        .to_frame_index();
    let limits = TrajectoryIoLimits {
        max_index_entries: index.frame_count() - 1,
        ..Default::default()
    };
    assert_eq!(
        kind(TrajectoryFrameIndex::from_bytes(&index.to_bytes(), &limits)),
        TrajectoryIoErrorKind::LimitExceeded
    );
    let error = open_indexed_trajectory(
        &path,
        topology,
        TrajectoryOpenOptions {
            limits,
            frame_index: Some(index.to_bytes().into()),
            ..Default::default()
        }
        .into(),
    )
    .unwrap_err();
    assert_eq!(error.kind(), TrajectoryIoErrorKind::LimitExceeded);
    assert!(error.limit_exceeded().is_some());
}

#[test]
fn cancellation_stops_the_index_build_without_a_reader() {
    let directory = Directory::new();
    for (name, topology) in fixtures() {
        let path = directory.fixture(name);
        for after_frames in [0, 1] {
            // Progress is reported before the first frame and after each
            // verified frame, so the frames verified are one fewer.
            let reports = Arc::new(AtomicUsize::new(0));
            let observed = Arc::clone(&reports);
            let polls = Arc::new(AtomicUsize::new(0));
            let counted = Arc::clone(&polls);
            let reported = Arc::clone(&reports);
            let progress = ProgressCallback::new(move |_| {
                reported.fetch_add(1, Ordering::Relaxed);
            });
            let cancellation = Cancellation::new(move || {
                counted.fetch_add(1, Ordering::Relaxed);
                observed.load(Ordering::Relaxed) > after_frames
            });
            let options = IndexedOpenOptions {
                cancellation: Some(cancellation),
                progress: Some(progress),
                ..Default::default()
            };
            let error = open_indexed_trajectory(&path, Arc::clone(&topology), options).unwrap_err();
            assert_eq!(error.kind(), TrajectoryIoErrorKind::Cancelled, "{name}");
            assert_eq!(error.operation(), Some(TrajectoryIoOperation::Index));
            assert_eq!(error.frame(), Some(after_frames));
            assert!(std::error::Error::source(&error)
                .unwrap()
                .downcast_ref::<Cancelled>()
                .is_some());
            assert_eq!(polls.load(Ordering::Relaxed), after_frames + 1);
        }
        // A cancellation that is never requested lets the build finish.
        let options = IndexedOpenOptions {
            cancellation: Some(Cancellation::new(|| false)),
            ..Default::default()
        };
        open_indexed_trajectory(&path, Arc::clone(&topology), options).unwrap();
    }
}

fn mixed_precision_trr(path: &Path) -> Arc<Topology> {
    let topology = topology(&["C", "H", "O"], &[(0, 1), (0, 2)]);
    let mut combined = Vec::new();
    for (step, precision) in [
        TrrScalarPrecision::Float32,
        TrrScalarPrecision::Float64,
        TrrScalarPrecision::Float32,
    ]
    .into_iter()
    .enumerate()
    {
        let mut writer = TrrWriter::new(
            Cursor::new(Vec::new()),
            Arc::clone(&topology),
            TrajectoryWriteOptions {
                source_label: Some("mixed.trr".into()),
                ..TrajectoryWriteOptions::from(TrrWriteOptions {
                    precision,
                    lambda_policy: TrrLambdaPolicy::RequireZero,
                    ..Default::default()
                })
            },
        )
        .unwrap();
        let mut frame =
            Frame::new(Positions::from_nm(vec![Point3::new(step as f64, 0.0, 0.0); 3]).unwrap());
        frame.set_step(Some(step as u64));
        frame.set_time(Some(Time::from_ps(step as f64))).unwrap();
        let frame = frame;
        writer.write_frame(frame.view(&topology)).unwrap();
        combined.extend(writer.finish().unwrap().into_inner());
    }
    fs::write(path, combined).unwrap();
    topology
}

#[test]
fn trr_indexes_keep_mixed_precision_and_verify_it_per_frame() {
    let directory = Directory::new();
    let path = directory.0.join("mixed.trr");
    let topology = mixed_precision_trr(&path);
    let mut built =
        open_indexed_trajectory(&path, Arc::clone(&topology), Default::default()).unwrap();
    let expected = frames(&mut built);
    let mixed = CoordinateEncoding::Lossless {
        precision: ScalarPrecision::Mixed,
    };
    assert_eq!(built.metadata().coordinate_encoding, mixed);
    let bytes = built.to_frame_index().to_bytes();
    assert_eq!(bytes[13] & 1, 1);
    let mut reopened = reopen(&path, &topology, &bytes).unwrap();
    assert_eq!(reopened.metadata().coordinate_encoding, mixed);
    assert_eq!(frames(&mut reopened), expected);

    // An index claiming uniform width rejects the f64 frame.
    let mut uniform = bytes.clone();
    uniform[13] &= !1;
    reencode(&mut uniform);
    let mut reader = reopen(&path, &topology, &uniform).unwrap();
    let mut buffer = Geometry::default();
    reader.read_frame(0, &mut buffer).unwrap();
    reader.read_frame(2, &mut buffer).unwrap();
    let error = reader.read_frame(1, &mut buffer).unwrap_err();
    assert_eq!(error.kind(), TrajectoryIoErrorKind::IndexMismatch);
    assert_eq!(error.frame(), Some(1));
}

#[test]
fn a_file_that_grows_while_indexed_keeps_the_frames_appended_meanwhile() {
    let directory = Directory::new();
    let path = directory.fixture("mdanalysis-2.9.0-twelve-atoms.xtc");
    let topology = linear_carbon_topology(12);
    let original = fs::read(&path).unwrap();
    let reports = AtomicUsize::new(0);
    let written = path.clone();
    let progress = ProgressCallback::new(move |step: Progress| {
        // The second report follows the first verified frame.
        if reports.fetch_add(1, Ordering::Relaxed) == 1 {
            // Append one more copy of the first frame's bytes after the scan
            // has passed the start, as a running simulation would.
            let mut file = OpenOptions::new().write(true).open(&written).unwrap();
            file.seek(SeekFrom::End(0)).unwrap();
            file.write_all(&original[..usize::try_from(step.completed).unwrap()])
                .unwrap();
        }
    });
    let options = IndexedOpenOptions {
        progress: Some(progress),
        ..Default::default()
    };
    let mut reader = open_indexed_trajectory(&path, topology, options).unwrap();
    let frames = frames(&mut reader);
    assert_eq!(frames.first(), frames.last());
    let index = reader.to_frame_index();
    assert_eq!(
        index.fingerprint(),
        &TrajectoryFileFingerprint::of_path(&path).unwrap()
    );
}

#[test]
fn a_file_whose_bytes_change_while_indexed_is_rejected() {
    let directory = Directory::new();
    let path = directory.fixture("mdanalysis-2.9.0-twelve-atoms.xtc");
    let topology = linear_carbon_topology(12);
    let reports = AtomicUsize::new(0);
    let written = path.clone();
    let progress = ProgressCallback::new(move |step: Progress| {
        // The second report follows the first verified frame.
        if reports.fetch_add(1, Ordering::Relaxed) == 1 {
            // Rewrite a byte the scan has already verified.
            let mut file = OpenOptions::new().write(true).open(&written).unwrap();
            file.seek(SeekFrom::Start(step.completed - 1)).unwrap();
            file.write_all(&[0x5a]).unwrap();
        }
    });
    let options = IndexedOpenOptions {
        progress: Some(progress),
        ..Default::default()
    };
    let error = open_indexed_trajectory(&path, topology, options).unwrap_err();
    assert_eq!(error.kind(), TrajectoryIoErrorKind::IndexMismatch);
    assert_eq!(error.operation(), Some(TrajectoryIoOperation::Index));
}
