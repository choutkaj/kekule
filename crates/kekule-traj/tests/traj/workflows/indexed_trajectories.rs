//! Indexed trajectories: every read is the indexed reader's frame with its
//! time and step, reads run from many threads at once, loading gives chosen
//! frames as a set, a refresh takes the frames a writer appended, a changed
//! or cut file fails the frames it no longer holds, and a released file
//! reopens elsewhere.

use std::fs::{self, OpenOptions};
use std::io::{Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;
use std::thread;

use kekule::alignment::rmsf;
use kekule::diagnostics::GeometryErrorKind;
use kekule::diagnostics::UnrepresentablePolicy;
use kekule::math::{Matrix3, PeriodicCell, Point3, RigidTransform, Vector3};
use kekule::structure::{Geometry, Positions, StructureSet};
use kekule::topology::{AtomSelection, Topology};
use kekule::units::Time;
use kekule::xyz::XyzWriteOptions;
use kekule_traj::io::dcd::{DcdEndian, DcdWriteOptions};
use kekule_traj::io::trr::{TrrLambdaPolicy, TrrWriteOptions};
use kekule_traj::io::{
    append_trajectory_with, open_indexed_trajectory, open_indexed_trajectory_with,
    read_structure_set, write_structure_set_with, IndexedFileTrajectoryReader, KeepFrames,
    TrajectoryIoLimits, TrajectoryOpenOptions, TrajectoryWriteOptions,
};
use kekule_traj::{
    IndexedTrajectory, SeekableTrajectoryReader, TrajectoryFormat, TrajectoryIoError,
    TrajectoryIoErrorKind, TrajectoryWriter,
};

use crate::support::{
    fixed_atom_fixture, frames_of, linear_carbon_topology, time_ordered, topology, Frame, FrameExt,
};

/// The externally supplied fixture of every format with its topology.
fn fixtures() -> [(PathBuf, Arc<Topology>); 4] {
    let path = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/traj")
            .join(name)
    };
    [
        (
            path("ase-3.26.0-water.xyz"),
            topology(&["O", "H", "H"], &[(0, 1), (0, 2)]),
        ),
        (
            path("mdanalysis-2.9.0-three-atoms.dcd"),
            topology(&["C", "H", "O"], &[(0, 1), (0, 2)]),
        ),
        (
            path("mdanalysis-2.9.0-three-atoms.trr"),
            topology(&["C", "H", "O"], &[(0, 1), (0, 2)]),
        ),
        (
            path("mdanalysis-2.9.0-twelve-atoms.xtc"),
            linear_carbon_topology(12),
        ),
    ]
}

/// A scratch directory removed on drop.
struct Directory(PathBuf);

impl Directory {
    fn new() -> Self {
        static SEQUENCE: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "kekule-indexed-trajectories-{}-{}",
            std::process::id(),
            SEQUENCE.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for Directory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// The indexed trajectory of the file at `path`.
fn open(
    path: &Path,
    topology: &Arc<Topology>,
    options: TrajectoryOpenOptions,
) -> IndexedTrajectory {
    open_indexed_trajectory_with(path, Arc::clone(topology), &options.into())
        .map(IndexedFileTrajectoryReader::into_indexed_trajectory)
        .unwrap()
}

/// [`open`] for a file that may grow.
fn open_growing(path: &Path, topology: &Arc<Topology>) -> IndexedTrajectory {
    open(
        path,
        topology,
        TrajectoryOpenOptions {
            growing: true,
            ..Default::default()
        },
    )
}

/// `count` frames of a moving 12-carbon chain in a cell, with times and
/// steps.
fn chain(topology: &Arc<Topology>, count: u64) -> StructureSet {
    let frames = (0..count).map(|step| {
        let shift = step as f64;
        let points = (0..12)
            .map(|atom| {
                let atom = atom as f64;
                Point3::new(
                    0.15 * atom + 0.011 * shift,
                    0.2 + 0.007 * shift * atom.sin(),
                    0.3 - 0.005 * shift,
                )
            })
            .collect::<Vec<_>>();
        let cell = PeriodicCell::orthorhombic(Vector3::new(3.0, 3.5, 4.0), [true; 3]).unwrap();
        let mut frame = Frame::new(Positions::from_nm(points).unwrap()).with_cell(cell);
        frame.set_step(Some(10 * step));
        frame.set_time(Some(Time::from_ps(0.5 * shift))).unwrap();
        frame
    });
    time_ordered(Arc::clone(topology), frames)
}

/// Every frame of the file at `path`, read through its indexed reader.
fn indexed_frames(path: &Path, topology: &Arc<Topology>) -> Vec<Frame> {
    let mut reader = open_indexed_trajectory(path, Arc::clone(topology)).unwrap();
    let mut frame = Geometry::default();
    (0..reader.frame_count().unwrap())
        .map(|index| {
            reader.read_frame(index, &mut frame).unwrap();
            Frame::of(&frame)
        })
        .collect()
}

/// Checks that `geometry`, frame `index` of a trajectory, is `frame`: its
/// positions, cell, vectors, properties, time and step.
fn assert_frame(index: usize, geometry: &Geometry, frame: &Frame) {
    assert_eq!(geometry, frame, "geometry {index}");
    assert_eq!(
        geometry.time().map(|time| time.as_ps()),
        frame.time().map(|time| time.as_ps()),
        "geometry {index}"
    );
    assert_eq!(geometry.step(), frame.step(), "geometry {index}");
}

/// Appends the geometries `from..to` of `all` to the file at `path`, which
/// holds the first `from`, and finishes the file.
fn append(
    path: &Path,
    topology: &Arc<Topology>,
    all: &StructureSet,
    from: usize,
    to: usize,
    options: TrajectoryWriteOptions,
) {
    let (mut writer, report) = append_trajectory_with(
        path,
        Arc::clone(topology),
        KeepFrames::First(from),
        &options.into(),
    )
    .unwrap();
    assert_eq!(report.kept_frames, from);
    for frame in all.iter().take(to).skip(from) {
        writer.write_frame(frame).unwrap();
    }
    writer.finish().unwrap();
}

#[test]
fn every_read_is_the_indexed_frame_of_every_format() {
    for (path, topology) in fixtures() {
        let frames = indexed_frames(&path, &topology);
        let trajectory = open(&path, &topology, Default::default());
        assert_eq!(trajectory.len(), frames.len(), "{path:?}");
        assert!(trajectory.len() >= 2, "{path:?}");
        assert!(!trajectory.is_empty());
        assert!(Arc::ptr_eq(&trajectory.shared_topology(), &topology));
        assert!(std::ptr::eq(trajectory.topology(), &*topology));
        assert_eq!(trajectory.path(), path);
        assert_eq!(trajectory.frame_index().frame_count(), frames.len());
        assert_eq!(
            trajectory.fingerprint(),
            trajectory.frame_index().fingerprint()
        );
        // Out of order, and twice.
        for index in (0..trajectory.len()).rev().chain(0..trajectory.len()) {
            let geometry = trajectory.read(index).unwrap();
            assert_frame(index, &geometry, &frames[index]);
            assert_eq!(geometry.atom_count(), topology.atom_count());
        }
        let past = trajectory.read(trajectory.len()).unwrap_err();
        assert_eq!(past.kind(), TrajectoryIoErrorKind::FrameIndexOutOfRange);
        assert_eq!(past.frame(), Some(trajectory.len()));
        assert_eq!(
            past.to_string(),
            format!("Frame {} does not exist.", trajectory.len())
        );

        // Opened again from the kept index, the trajectory reads the same
        // geometries.
        let index = trajectory.frame_index().to_bytes();
        let reopened = open(
            &path,
            &topology,
            TrajectoryOpenOptions {
                frame_index: Some(index.as_slice().into()),
                ..Default::default()
            },
        );
        assert_eq!(reopened.frame_index(), trajectory.frame_index());
        for (index, frame) in frames.iter().enumerate() {
            assert_frame(index, &reopened.read(index).unwrap(), frame);
        }
    }
}

#[test]
fn loading_gives_the_set_the_path_reads() {
    for (path, topology) in fixtures() {
        let trajectory = open(&path, &topology, Default::default());
        let loaded = trajectory.load(0..trajectory.len()).unwrap();
        let read = read_structure_set(&path, Arc::clone(&topology)).unwrap();
        assert!(Arc::ptr_eq(&loaded.shared_topology(), &topology));
        assert_eq!(loaded.len(), read.len(), "{path:?}");
        assert_eq!(loaded.geometries(), read.geometries(), "{path:?}");
        assert_eq!(loaded.properties(), read.properties(), "{path:?}");
    }

    // Listed frames come in the listed order with their times and steps, as
    // selecting them in memory gives them, and a repeated frame is read once
    // and shared.
    let topology = linear_carbon_topology(12);
    let directory = Directory::new();
    let path = directory.0.join("run.xtc");
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Xtc);
    write_structure_set_with(&path, &chain(&topology, 8), &options).unwrap();
    let trajectory = open(&path, &topology, Default::default());
    let memory = trajectory.load(0..trajectory.len()).unwrap();
    let listed = [4, 1, 0, 4];
    let loaded = trajectory.load(listed).unwrap();
    let selected = memory.select(listed).unwrap();
    assert_eq!(loaded.geometries(), selected.geometries());
    for (position, index) in listed.into_iter().enumerate() {
        let geometry = &loaded.geometries()[position];
        assert_eq!(geometry, &memory.geometries()[index]);
        assert_eq!(geometry.step(), Some(10 * index as u64));
        assert_eq!(geometry.time(), Some(Time::from_ps(0.5 * index as f64)));
    }
    let geometries = loaded.geometries();
    assert!(geometries[0].shares_storage_with(&geometries[3]));
    assert!(!geometries[0].shares_storage_with(&geometries[1]));
    assert!(trajectory.load([]).unwrap().is_empty());

    // An index past the last frame fails before anything is read.
    let past = trajectory.load([0, 9, trajectory.len()]).unwrap_err();
    assert_eq!(past.kind(), TrajectoryIoErrorKind::FrameIndexOutOfRange);
    assert_eq!(past.frame(), Some(9));
}

#[test]
fn reads_from_many_threads_at_once_equal_sequential_reads() {
    for (path, topology) in fixtures() {
        let trajectory = open(&path, &topology, Default::default());
        let sequential = (0..trajectory.len())
            .map(|index| trajectory.read(index).unwrap())
            .collect::<Vec<_>>();
        let trajectory = &trajectory;
        thread::scope(|scope| {
            let threads = (0..6)
                .map(|offset| {
                    let sequential = &sequential;
                    scope.spawn(move || {
                        for round in 0..20 {
                            let index = (offset * 7 + round * 3) % trajectory.len();
                            assert_eq!(trajectory.read(index).unwrap(), sequential[index]);
                        }
                    })
                })
                .collect::<Vec<_>>();
            for thread in threads {
                thread.join().unwrap();
            }
        });
    }
}

#[test]
fn refresh_takes_appended_frames() {
    let topology = linear_carbon_topology(12);
    let all = chain(&topology, 8);
    let frames = frames_of(&all);
    let directory = Directory::new();
    let path = directory.0.join("run.xtc");
    let head = time_ordered(Arc::clone(&topology), frames[..3].iter().cloned());
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Xtc);
    write_structure_set_with(&path, &head, &options).unwrap();

    let mut trajectory = open_growing(&path, &topology);
    assert_eq!(trajectory.len(), 3);
    assert_eq!(trajectory.refresh().unwrap(), 0);
    let before = (0..3)
        .map(|index| trajectory.read(index).unwrap())
        .collect::<Vec<_>>();

    // A restarted run continues the file after its three frames.
    let (mut writer, report) = append_trajectory_with(
        &path,
        Arc::clone(&topology),
        KeepFrames::First(3),
        &options.into(),
    )
    .unwrap();
    assert_eq!(report.kept_frames, 3);
    for frame in all.iter().skip(3).take(2) {
        writer.write_frame(frame).unwrap();
    }
    writer.flush().unwrap();
    assert_eq!(trajectory.refresh().unwrap(), 2);
    assert_eq!(trajectory.len(), 5);
    for frame in all.iter().skip(5) {
        writer.write_frame(frame).unwrap();
    }
    writer.finish().unwrap();
    assert_eq!(trajectory.refresh().unwrap(), frames.len() - 5);
    assert_eq!(trajectory.len(), frames.len());

    let written = indexed_frames(&path, &topology);
    for (index, frame) in written.iter().enumerate() {
        assert_frame(index, &trajectory.read(index).unwrap(), frame);
    }
    for (index, geometry) in before.iter().enumerate() {
        assert_eq!(&trajectory.read(index).unwrap(), geometry);
    }
    assert_eq!(trajectory.frame_index().frame_count(), frames.len());
    let reopened = open(&path, &topology, Default::default());
    assert_eq!(reopened.frame_index(), trajectory.frame_index());
    assert_eq!(
        reopened.load(0..reopened.len()).unwrap().geometries(),
        trajectory.load(0..trajectory.len()).unwrap().geometries()
    );
}

/// Reads on many threads open readers while a writer appends; each refresh
/// takes the appended frame, and the readers kept from before read it.
#[test]
fn refresh_counts_from_the_trajectory_after_concurrent_reads() {
    let topology = linear_carbon_topology(12);
    let all = chain(&topology, 24);
    let directory = Directory::new();
    let path = directory.0.join("run.xtc");
    let head = time_ordered(Arc::clone(&topology), frames_of(&all).into_iter().take(2));
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Xtc);
    write_structure_set_with(&path, &head, &options).unwrap();
    let mut trajectory = open_growing(&path, &topology);
    let (mut writer, _) = append_trajectory_with(
        &path,
        Arc::clone(&topology),
        KeepFrames::First(2),
        &options.into(),
    )
    .unwrap();
    for (count, frame) in all.iter().enumerate().skip(2) {
        writer.write_frame(frame).unwrap();
        writer.flush().unwrap();
        let barrier = std::sync::Barrier::new(8);
        thread::scope(|scope| {
            for _ in 0..8 {
                let (trajectory, barrier) = (&trajectory, &barrier);
                scope.spawn(move || {
                    barrier.wait();
                    for _ in 0..4 {
                        trajectory.read(0).unwrap();
                    }
                });
            }
        });
        assert_eq!(trajectory.refresh().unwrap(), 1, "frame {count}");
        assert_eq!(trajectory.len(), count + 1);
        assert_eq!(trajectory.refresh().unwrap(), 0);
        thread::scope(|scope| {
            for _ in 0..8 {
                let trajectory = &trajectory;
                scope.spawn(move || {
                    trajectory.read(count).unwrap();
                });
            }
        });
    }
    writer.finish().unwrap();
    let written = indexed_frames(&path, &topology);
    for (index, frame) in written.iter().enumerate() {
        assert_frame(index, &trajectory.read(index).unwrap(), frame);
    }
}

/// A TRR file of [`chain`] in `directory`.
fn chain_trr(directory: &Directory, topology: &Arc<Topology>, count: u64) -> PathBuf {
    let path = directory.0.join("run.trr");
    write_structure_set_with(&path, &chain(topology, count), &trr_options()).unwrap();
    path
}

fn trr_options() -> TrajectoryWriteOptions {
    TrajectoryWriteOptions {
        trr_options: TrrWriteOptions {
            lambda_policy: TrrLambdaPolicy::RequireZero,
            ..Default::default()
        },
        ..TrajectoryWriteOptions::new(TrajectoryFormat::Trr)
    }
}

/// Reads every frame of `trajectory` on `threads` threads at once, each in
/// its own order, so that some readers are opened for the reads.
fn read_at_once(
    trajectory: &IndexedTrajectory,
    threads: usize,
) -> Vec<Vec<Result<Geometry, TrajectoryIoError>>> {
    let barrier = std::sync::Barrier::new(threads);
    thread::scope(|scope| {
        let runs = (0..threads)
            .map(|offset| {
                let barrier = &barrier;
                scope.spawn(move || {
                    barrier.wait();
                    let mut reads = (0..trajectory.len())
                        .map(|step| {
                            let index = (offset + step) % trajectory.len();
                            (index, trajectory.read(index))
                        })
                        .collect::<Vec<_>>();
                    reads.sort_by_key(|(index, _)| *index);
                    reads.into_iter().map(|(_, read)| read).collect()
                })
            })
            .collect::<Vec<_>>();
        runs.into_iter().map(|run| run.join().unwrap()).collect()
    })
}

#[test]
fn a_failed_read_leaves_the_reader_reading() {
    let topology = linear_carbon_topology(12);
    let directory = Directory::new();
    let path = chain_trr(&directory, &topology, 6);
    let frames = indexed_frames(&path, &topology);
    let trajectory = open(&path, &topology, Default::default());
    // The last coordinates of frame 3 become NaN.
    let end = trajectory.frame_index().frame_offsets()[4];
    let mut file = OpenOptions::new().write(true).open(&path).unwrap();
    file.seek(SeekFrom::Start(end - 8)).unwrap();
    file.write_all(&[0xff; 8]).unwrap();
    drop(file);

    let failed = trajectory.read(3).unwrap_err();
    assert_eq!(failed.frame(), Some(3), "{failed:?}");
    assert_eq!(failed.kind(), TrajectoryIoErrorKind::InvalidFrame);
    let byte = failed.byte_offset().unwrap();
    let start = trajectory.frame_index().frame_offsets()[3];
    assert!((start..end).contains(&byte), "{failed:?}");
    assert_eq!(
        failed.to_string(),
        format!(
            "Cannot read frame 3 of the TRR trajectory \"{}\" at byte {byte}. \
             A position value is not finite.",
            path.display()
        )
    );
    // The same reader, back in the pool, reads the other frames.
    for index in [2, 4, 0, 5, 1] {
        assert_frame(index, &trajectory.read(index).unwrap(), &frames[index]);
    }
    assert_eq!(trajectory.read(3).unwrap_err(), failed);
}

/// The lost frames of a truncated file fail with one error, whether a kept
/// reader or a reader opened for the read reads them.
#[test]
fn a_truncated_file_fails_the_frames_it_lost_alike() {
    let topology = linear_carbon_topology(12);
    let directory = Directory::new();
    let path = chain_trr(&directory, &topology, 8);
    let mut trajectory = open(&path, &topology, Default::default());
    let starts = trajectory.frame_index().frame_offsets().to_vec();
    let expected = (0..trajectory.len())
        .map(|index| trajectory.read(index).unwrap())
        .collect::<Vec<_>>();
    // Several readers are kept.
    read_at_once(&trajectory, 4);

    for (cut, first_lost) in [(starts[5] + 10, 5), (0, 0)] {
        OpenOptions::new()
            .write(true)
            .open(&path)
            .unwrap()
            .set_len(cut)
            .unwrap();
        let lost = (first_lost..trajectory.len())
            .map(|index| trajectory.read(index).unwrap_err())
            .collect::<Vec<_>>();
        for (index, error) in (first_lost..).zip(&lost) {
            assert_eq!(error.kind(), TrajectoryIoErrorKind::IndexMismatch);
            assert_eq!(error.frame(), Some(index));
            let message = error.to_string();
            assert!(message.ends_with("Open the file again."), "{message}");
            assert!(message.contains(&format!("it is {cut} bytes")), "{message}");
        }
        for reads in read_at_once(&trajectory, 12) {
            for (index, read) in reads.into_iter().enumerate() {
                match read {
                    Ok(geometry) => {
                        assert!(index < first_lost, "frame {index}");
                        assert_eq!(geometry, expected[index]);
                    }
                    Err(error) => assert_eq!(error, lost[index - first_lost], "frame {index}"),
                }
            }
        }
        let refused = trajectory.refresh().unwrap_err();
        assert_eq!(refused.kind(), TrajectoryIoErrorKind::IndexMismatch);
        assert!(refused.to_string().ends_with("Open the file again."));
        assert_eq!(trajectory.len(), expected.len());
    }
}

/// A trajectory keeps reading the file it opened when another file replaces
/// it, and its refresh says to open the new file.
#[test]
fn a_replaced_file_reads_as_before_and_refresh_fails() {
    let topology = linear_carbon_topology(12);
    let directory = Directory::new();
    let path = chain_trr(&directory, &topology, 6);
    let mut trajectory = open(&path, &topology, Default::default());
    let expected = (0..trajectory.len())
        .map(|index| trajectory.read(index).unwrap())
        .collect::<Vec<_>>();
    let other = directory.0.join("other.trr");
    let mut reversed = frames_of(&chain(&topology, 9));
    reversed.reverse();
    let reversed = time_ordered(Arc::clone(&topology), reversed);
    write_structure_set_with(&other, &reversed, &trr_options()).unwrap();
    fs::rename(&other, &path).unwrap();

    for reads in read_at_once(&trajectory, 12) {
        for (index, read) in reads.into_iter().enumerate() {
            assert_eq!(read.unwrap(), expected[index], "frame {index}");
        }
    }
    let refused = trajectory.refresh().unwrap_err();
    assert_eq!(refused.kind(), TrajectoryIoErrorKind::IndexMismatch);
    assert!(refused.to_string().ends_with("Open the file again."));
    assert_eq!(trajectory.len(), expected.len());
    // Opened again, the trajectory reads the new file.
    let reopened = open(&path, &topology, Default::default());
    assert_eq!(reopened.len(), 9);
    assert_eq!(
        reopened.read(0).unwrap(),
        indexed_frames(&path, &topology)[0]
    );
}

#[test]
fn a_failed_refresh_changes_nothing() {
    let (fixture, topology) = fixtures()[3].clone();
    let directory = Directory::new();
    let path = directory.0.join("run.xtc");
    fs::copy(&fixture, &path).unwrap();
    let mut trajectory = open_growing(&path, &topology);
    let len = trajectory.len();
    let index = trajectory.frame_index();
    let fingerprint = trajectory.fingerprint().clone();
    // Another trajectory replaces the indexed bytes.
    let mut bytes = fs::read(&path).unwrap();
    let last = bytes.len() - 5;
    bytes[last] ^= 0x01;
    bytes.extend_from_slice(&fs::read(&fixture).unwrap());
    fs::write(&path, &bytes).unwrap();
    let refused = trajectory.refresh().unwrap_err();
    assert_eq!(refused.kind(), TrajectoryIoErrorKind::IndexMismatch);
    assert!(refused.to_string().ends_with("Open the file again."));
    assert_eq!(trajectory.len(), len);
    assert_eq!(trajectory.frame_index(), index);
    assert_eq!(trajectory.fingerprint(), &fingerprint);
}

/// `set` with every atom moved by `dx` nanometres along x.
fn shifted(set: &StructureSet, dx: f64) -> StructureSet {
    let mut shifted = set.clone();
    let transform = RigidTransform::new(Matrix3::identity(), Vector3::new(dx, 0.0, 0.0)).unwrap();
    for index in 0..shifted.len() {
        shifted
            .get_mut(index)
            .unwrap()
            .apply_rigid_transform(&transform)
            .unwrap();
    }
    shifted
}

/// The trajectory reads whatever bytes the file holds at the indexed
/// offsets: a frame rewritten in place at the same size reads as it now is,
/// until a refresh finds the indexed bytes changed.
#[test]
fn a_frame_rewritten_in_place_reads_as_it_now_is() {
    let topology = linear_carbon_topology(12);
    let directory = Directory::new();
    let path = chain_trr(&directory, &topology, 6);
    let other = directory.0.join("other.trr");
    write_structure_set_with(&other, &shifted(&chain(&topology, 6), 0.05), &trr_options()).unwrap();
    let rewritten = indexed_frames(&other, &topology);
    let mut trajectory = open(&path, &topology, Default::default());
    let before = (0..trajectory.len())
        .map(|index| trajectory.read(index).unwrap())
        .collect::<Vec<_>>();
    read_at_once(&trajectory, 4);

    // Frame 2 of the other file, at the same offsets.
    let starts = trajectory.frame_index().frame_offsets().to_vec();
    let bytes = fs::read(&other).unwrap();
    let frame = &bytes[starts[2] as usize..starts[3] as usize];
    let mut file = OpenOptions::new().write(true).open(&path).unwrap();
    file.seek(SeekFrom::Start(starts[2])).unwrap();
    file.write_all(frame).unwrap();
    drop(file);

    for reads in read_at_once(&trajectory, 8) {
        for (index, read) in reads.into_iter().enumerate() {
            let geometry = read.unwrap();
            if index == 2 {
                assert_frame(index, &geometry, &rewritten[index]);
                assert_ne!(geometry, before[index]);
            } else {
                assert_eq!(geometry, before[index], "frame {index}");
            }
        }
    }
    let refused = trajectory.refresh().unwrap_err();
    assert_eq!(refused.kind(), TrajectoryIoErrorKind::IndexMismatch);
    assert!(refused.to_string().ends_with("Open the file again."));
}

/// A file replaced by one that begins with the indexed frames is taken by
/// the next refresh, and every reader reads the new file.
#[test]
fn refresh_takes_a_replacement_that_begins_with_the_indexed_frames() {
    let topology = linear_carbon_topology(12);
    let all = chain(&topology, 6);
    let frames = frames_of(&all);
    let directory = Directory::new();
    let path = directory.0.join("run.xtc");
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Xtc);
    let head = time_ordered(Arc::clone(&topology), frames[..3].iter().cloned());
    write_structure_set_with(&path, &head, &options).unwrap();
    let mut trajectory = open_growing(&path, &topology);
    read_at_once(&trajectory, 4);

    let other = directory.0.join("other.xtc");
    write_structure_set_with(&other, &all, &options).unwrap();
    assert!(fs::read(&other)
        .unwrap()
        .starts_with(&fs::read(&path).unwrap()));
    fs::rename(&other, &path).unwrap();

    assert_eq!(trajectory.refresh().unwrap(), 3);
    let written = indexed_frames(&path, &topology);
    for reads in read_at_once(&trajectory, 8) {
        for (index, read) in reads.into_iter().enumerate() {
            assert_frame(index, &read.unwrap(), &written[index]);
        }
    }
}

/// Write options keeping what each format holds of [`chain`].
fn growing_options(format: TrajectoryFormat) -> TrajectoryWriteOptions {
    TrajectoryWriteOptions {
        dcd_options: DcdWriteOptions {
            unit_cells: true,
            start_step: 0,
            step_interval: 10,
            geometry_metadata: UnrepresentablePolicy::Omit,
            ..Default::default()
        },
        xyz_options: XyzWriteOptions {
            cell: UnrepresentablePolicy::Omit,
            geometry_metadata: UnrepresentablePolicy::Omit,
            ..Default::default()
        },
        ..TrajectoryWriteOptions::new(format)
    }
}

#[test]
fn xyz_and_dcd_trajectories_take_appended_frames_on_refresh() {
    let topology = linear_carbon_topology(12);
    let all = chain(&topology, 6);
    let frames = frames_of(&all);
    for (format, name) in [
        (TrajectoryFormat::Xyz, "run.xyz"),
        (TrajectoryFormat::Dcd, "run.dcd"),
    ] {
        let directory = Directory::new();
        let path = directory.0.join(name);
        let options = growing_options(format);
        let head = time_ordered(Arc::clone(&topology), frames[..3].iter().cloned());
        write_structure_set_with(&path, &head, &options).unwrap();
        let mut trajectory = open_growing(&path, &topology);
        assert_eq!(trajectory.len(), 3, "{format}");
        let before = read_at_once(&trajectory, 4).remove(0);

        let (mut writer, _) = append_trajectory_with(
            &path,
            Arc::clone(&topology),
            KeepFrames::First(3),
            &options.into(),
        )
        .unwrap();
        for frame in all.iter().skip(3).take(2) {
            writer.write_frame(frame).unwrap();
        }
        writer.flush().unwrap();
        assert_eq!(trajectory.refresh().unwrap(), 2, "{format}");
        for frame in all.iter().skip(5) {
            writer.write_frame(frame).unwrap();
        }
        writer.finish().unwrap();
        assert_eq!(trajectory.refresh().unwrap(), 1, "{format}");
        assert_eq!(trajectory.len(), 6, "{format}");

        let written = indexed_frames(&path, &topology);
        for reads in read_at_once(&trajectory, 8) {
            for (index, read) in reads.into_iter().enumerate() {
                assert_frame(index, &read.unwrap(), &written[index]);
            }
        }
        for (index, read) in before.into_iter().enumerate() {
            assert_eq!(
                trajectory.read(index).unwrap(),
                read.unwrap(),
                "{format} {index}"
            );
        }
    }
}

/// A DCD with fixed atoms fills each later frame's fixed atoms from frame 0,
/// read by index, from many threads, and loaded.
#[test]
fn a_dcd_with_fixed_atoms_reads_whole_frames_by_index() {
    let topology = topology(&["C", "H", "O"], &[(0, 1), (0, 2)]);
    let directory = Directory::new();
    let path = directory.0.join("fixed.dcd");
    fs::write(&path, fixed_atom_fixture(DcdEndian::Little)).unwrap();
    let frames = indexed_frames(&path, &topology);
    let trajectory = open(&path, &topology, Default::default());
    assert_eq!(trajectory.len(), 2);
    // Frame 1 first, so the fixed atoms do not come from a read of frame 0.
    for index in [1, 0, 1] {
        assert_frame(index, &trajectory.read(index).unwrap(), &frames[index]);
    }
    let points = trajectory.read(1).unwrap().positions().values().to_vec();
    let expected = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 1.1, 1.2),
        Point3::new(0.2, 0.2, 0.2),
    ];
    for (point, expected) in points.iter().zip(expected) {
        assert!((*point - expected).norm() < 1.0e-6, "{point:?}");
    }
    for reads in read_at_once(&trajectory, 6) {
        for (index, read) in reads.into_iter().enumerate() {
            assert_frame(index, &read.unwrap(), &frames[index]);
        }
    }
    // Loaded frame 1 alone, the fixed atoms still come from frame 0.
    let loaded = trajectory.load([1, 0, 1]).unwrap();
    for (geometry, index) in loaded.geometries().iter().zip([1, 0, 1]) {
        assert_frame(index, geometry, &frames[index]);
    }
}

/// A trajectory made from a reader already open reads as one opened from
/// the path, and a clone keeps its frames and its file while the trajectory
/// follows the file.
#[test]
fn a_trajectory_from_an_open_reader_and_its_clone_read_without_opening_the_file() {
    let topology = linear_carbon_topology(12);
    let all = chain(&topology, 6);
    let directory = Directory::new();
    let path = directory.0.join("run.xtc");
    let head = time_ordered(Arc::clone(&topology), frames_of(&all).into_iter().take(3));
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Xtc);
    write_structure_set_with(&path, &head, &options).unwrap();

    let growing = TrajectoryOpenOptions {
        growing: true,
        ..Default::default()
    };
    let reader =
        open_indexed_trajectory_with(&path, Arc::clone(&topology), &growing.into()).unwrap();
    let mut trajectory = reader.into_indexed_trajectory();
    let opened = open_growing(&path, &topology);
    assert_eq!(trajectory.len(), 3);
    assert_eq!(trajectory.frame_index(), opened.frame_index());
    for index in 0..3 {
        assert_eq!(trajectory.read(index).unwrap(), opened.read(index).unwrap());
    }
    let expected = (0..3)
        .map(|index| trajectory.read(index).unwrap())
        .collect::<Vec<_>>();

    let mut copy = trajectory.clone();
    assert_eq!(copy.frame_index(), trajectory.frame_index());
    assert_eq!(copy.path(), trajectory.path());
    append(&path, &topology, &all, 3, 6, options);
    assert_eq!(trajectory.refresh().unwrap(), 3);
    assert_eq!(trajectory.len(), 6);
    assert_eq!(copy.len(), 3);
    assert_eq!(copy.frame_index().frame_count(), 3);

    // Another file at the path: the clone reads the file it shares.
    let other = directory.0.join("other.xtc");
    write_structure_set_with(
        &other,
        &shifted(&head, 0.5),
        &TrajectoryWriteOptions::new(TrajectoryFormat::Xtc),
    )
    .unwrap();
    fs::rename(&other, &path).unwrap();
    for (index, geometry) in expected.iter().enumerate() {
        assert_eq!(&copy.read(index).unwrap(), geometry, "geometry {index}");
    }
    // Refreshed, the clone follows the path on its own.
    let refused = copy.refresh().unwrap_err();
    assert_eq!(refused.kind(), TrajectoryIoErrorKind::IndexMismatch);
    assert_eq!(copy.len(), 3);
}

/// A clone and its trajectory each take the frames appended to the file on
/// their own refresh, and the other keeps the frames it had.
#[test]
fn a_clone_and_its_trajectory_grow_apart() {
    let topology = linear_carbon_topology(12);
    let all = chain(&topology, 6);
    let directory = Directory::new();
    let path = directory.0.join("run.xtc");
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Xtc);
    let head = time_ordered(Arc::clone(&topology), frames_of(&all).into_iter().take(2));
    write_structure_set_with(&path, &head, &options).unwrap();
    let mut trajectory = open_growing(&path, &topology);
    let mut copy = trajectory.clone();

    append(&path, &topology, &all, 2, 4, options.clone());
    assert_eq!(copy.refresh().unwrap(), 2);
    assert_eq!(copy.len(), 4);
    assert_eq!(trajectory.len(), 2);
    assert_eq!(trajectory.frame_index().frame_count(), 2);

    append(&path, &topology, &all, 4, 6, options);
    assert_eq!(trajectory.refresh().unwrap(), 4);
    assert_eq!(trajectory.len(), 6);
    assert_eq!(copy.len(), 4);
    assert_eq!(copy.frame_index().frame_count(), 4);

    let frames = indexed_frames(&path, &topology);
    for (index, frame) in frames.iter().enumerate() {
        assert_frame(index, &trajectory.read(index).unwrap(), frame);
        if index < 4 {
            assert_frame(index, &copy.read(index).unwrap(), frame);
        }
    }
    let past = copy.read(4).unwrap_err();
    assert_eq!(past.kind(), TrajectoryIoErrorKind::FrameIndexOutOfRange);
    assert_eq!(past.frame(), Some(4));
}

/// Two frames of a chain in a cell: frame 0 on a regular line, frame 1
/// scattered far from it, so that frame 1 needs more scratch to read in
/// every format but DCD, whose frames all have one size.
fn uneven(topology: &Arc<Topology>) -> StructureSet {
    let atoms = topology.atom_count();
    let frames = (0..2_u32).map(|step| {
        let points = (0..atoms)
            .map(|atom| {
                let atom = atom as f64;
                if step == 0 {
                    Point3::new(0.1 * atom, 0.0, 0.0)
                } else {
                    Point3::new(
                        -123.456 + 37.7 * atom.sin(),
                        456.789 * atom.cos(),
                        -98.765 + 0.11 * atom * atom.sqrt(),
                    )
                }
            })
            .collect::<Vec<_>>();
        let cell = PeriodicCell::orthorhombic(Vector3::new(3.0, 3.5, 4.0), [true; 3]).unwrap();
        let mut frame = Frame::new(Positions::from_nm(points).unwrap()).with_cell(cell);
        frame.set_step(Some(10 * u64::from(step)));
        frame
            .set_time(Some(Time::from_ps(f64::from(step))))
            .unwrap();
        frame
    });
    time_ordered(Arc::clone(topology), frames)
}

/// Which reader reads frame 1 in [`reads_under`].
#[derive(Debug, Clone, Copy)]
enum History {
    /// A fresh trajectory.
    Fresh,
    /// The reader that read frame 0 just before.
    ReadBefore,
    /// A pooled reader that read frame 0 on another thread.
    Pooled,
}

/// A file as a trajectory opens it, and as it reads it after the bytes were
/// rewritten in place.
struct Rewritten<'a> {
    path: &'a Path,
    opened: Vec<u8>,
    read: Vec<u8>,
}

/// Whether frame 1 of `file` opens and reads under a scratch limit of
/// `bytes`, by the reader `history` names.
fn reads_under(
    file: &Rewritten<'_>,
    topology: &Arc<Topology>,
    bytes: usize,
    history: History,
) -> bool {
    fs::write(file.path, &file.opened).unwrap();
    let limits = TrajectoryIoLimits {
        max_scratch_bytes: bytes,
        ..Default::default()
    };
    let options = TrajectoryOpenOptions {
        limits,
        ..Default::default()
    };
    let Ok(trajectory) =
        open_indexed_trajectory_with(file.path, Arc::clone(topology), &options.into())
            .map(IndexedFileTrajectoryReader::into_indexed_trajectory)
    else {
        return false;
    };
    let mut rewrite = OpenOptions::new().write(true).open(file.path).unwrap();
    rewrite.write_all(&file.read).unwrap();
    drop(rewrite);
    match history {
        History::Fresh => {}
        History::ReadBefore => drop(trajectory.read(0)),
        History::Pooled => thread::scope(|scope| {
            scope.spawn(|| drop(trajectory.read(0)));
        }),
    }
    trajectory.read(1).is_ok()
}

/// The least scratch limit under which [`reads_under`] reads frame 1.
fn least_limit(file: &Rewritten<'_>, topology: &Arc<Topology>, history: History) -> usize {
    let (mut fails, mut reads) = (0, 1 << 20);
    assert!(reads_under(file, topology, reads, history), "{history:?}");
    while reads - fails > 1 {
        let middle = fails + (reads - fails) / 2;
        if reads_under(file, topology, middle, history) {
            reads = middle;
        } else {
            fails = middle;
        }
    }
    reads
}

/// `xyz` with frame 1's first atom line 200 bytes longer and the 200 lines
/// after it a byte shorter each, so that every frame keeps its bytes.
fn one_long_line(xyz: &[u8]) -> Vec<u8> {
    let lines = xyz
        .split_inclusive(|byte| *byte == b'\n')
        .collect::<Vec<_>>();
    let atoms = lines.len() / 2 - 2;
    let first = atoms + 4;
    let mut rewritten = lines[..first].concat();
    let long = lines[first];
    rewritten.extend_from_slice(&long[..long.len() - 1]);
    rewritten.extend(std::iter::repeat_n(b'0', 200));
    rewritten.push(b'\n');
    for line in &lines[first + 1..first + 201] {
        assert!(line[line.len() - 2].is_ascii_digit());
        rewritten.extend_from_slice(&line[..line.len() - 2]);
        rewritten.push(b'\n');
    }
    rewritten.extend(lines[first + 201..].concat());
    assert_eq!(rewritten.len(), xyz.len());
    rewritten
}

/// The scratch limit counts the arrays a read allocates, so a frame passes
/// or fails it alike on a fresh reader, on one that read before, and on a
/// pooled one, which gave the arrays of its last read away. Opening checks
/// every frame as indexed, so the XYZ file is also read after a line of
/// frame 1 grew in place.
#[test]
fn a_frame_meets_the_scratch_limit_alike_whatever_the_reader_read_before() {
    let topology = linear_carbon_topology(600);
    let trajectory = uneven(&topology);
    let directory = Directory::new();
    for (format, rewrite) in [
        (TrajectoryFormat::Xyz, false),
        (TrajectoryFormat::Xyz, true),
        (TrajectoryFormat::Dcd, false),
        (TrajectoryFormat::Trr, false),
        (TrajectoryFormat::Xtc, false),
    ] {
        let path = directory.0.join(format!(
            "uneven-{rewrite}.{}",
            format.to_string().to_ascii_lowercase()
        ));
        let options = TrajectoryWriteOptions {
            trr_options: TrrWriteOptions {
                lambda_policy: TrrLambdaPolicy::RequireZero,
                ..Default::default()
            },
            ..growing_options(format)
        };
        write_structure_set_with(&path, &trajectory, &options).unwrap();
        let opened = fs::read(&path).unwrap();
        let read = if rewrite {
            one_long_line(&opened)
        } else {
            opened.clone()
        };
        let file = Rewritten {
            path: &path,
            opened,
            read,
        };
        let fresh = least_limit(&file, &topology, History::Fresh);
        assert!(fresh > 600 * size_of::<Point3>(), "{format}: {fresh}");
        for history in [History::ReadBefore, History::Pooled] {
            assert_eq!(
                least_limit(&file, &topology, history),
                fresh,
                "{format} {rewrite} {history:?}"
            );
        }
        // Just under it, the read fails for the limit.
        if reads_under(&file, &topology, fresh - 1, History::Fresh) {
            panic!("{format}: frame 1 reads under {} bytes", fresh - 1);
        }
        fs::write(&path, &file.opened).unwrap();
        let limits = TrajectoryIoLimits {
            max_scratch_bytes: fresh - 1,
            ..Default::default()
        };
        if let Ok(indexed) = open_indexed_trajectory_with(
            &path,
            Arc::clone(&topology),
            &TrajectoryOpenOptions {
                limits,
                ..Default::default()
            }
            .into(),
        )
        .map(IndexedFileTrajectoryReader::into_indexed_trajectory)
        {
            let mut rewrite = OpenOptions::new().write(true).open(&path).unwrap();
            rewrite.write_all(&file.read).unwrap();
            drop(rewrite);
            let error = indexed.read(1).unwrap_err();
            assert_eq!(error.frame(), Some(1));
            assert_eq!(
                error.kind(),
                TrajectoryIoErrorKind::LimitExceeded,
                "{format}"
            );
        }
    }
}

/// Log weights of three geometries a host saved.
fn saved_log_weights() -> Vec<Option<f64>> {
    vec![
        Some(0.1_f64.ln()),
        Some(0.7_f64.ln()),
        Some((1.0_f64 / 3.0).ln()),
    ]
}

/// Saved log weights of three frames bind to the file grown to five as
/// those of its first three, once the new frames get weights of their own.
#[test]
fn saved_log_weights_bind_to_a_grown_file_as_its_first_frames() {
    let topology = linear_carbon_topology(12);
    let all = chain(&topology, 5);
    let frames = frames_of(&all);
    let directory = Directory::new();
    let path = directory.0.join("run.xtc");
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Xtc);
    let head = time_ordered(Arc::clone(&topology), frames[..3].iter().cloned());
    write_structure_set_with(&path, &head, &options).unwrap();

    // The host saves the log weights of the three frames, and keeps
    // following the file.
    let mut followed = open_growing(&path, &topology);
    assert_eq!(followed.len(), 3);
    append(&path, &topology, &all, 3, 5, options);
    assert_eq!(followed.refresh().unwrap(), 2);

    // Opened again, the file has five frames; the saved log weights of
    // three do not cover them, and with the new frames left out they do.
    let reopened = open_growing(&path, &topology);
    assert_eq!(reopened.len(), 5);
    let reopened = reopened.load(0..5).unwrap();
    let followed = followed.load(0..followed.len()).unwrap();
    let weights = saved_log_weights();
    let atoms = AtomSelection::all(Arc::clone(&topology));
    assert_eq!(
        rmsf(&reopened, &atoms, Some(&weights)).unwrap_err().kind(),
        &GeometryErrorKind::LogWeightCount {
            geometries: 5,
            log_weights: 3,
        }
    );
    let mut extended = weights.clone();
    extended.resize(5, None);
    assert_eq!(
        rmsf(&reopened, &atoms, Some(&extended)).unwrap().values(),
        rmsf(&followed, &atoms, Some(&extended)).unwrap().values()
    );
    // The first three frames alone take the saved weights as they are.
    assert_eq!(
        rmsf(&reopened.select(0..3).unwrap(), &atoms, Some(&weights))
            .unwrap()
            .values(),
        rmsf(&reopened, &atoms, Some(&extended)).unwrap().values()
    );
}

/// The fingerprint of a file's first frames stays while the file grows or
/// its later frames are rewritten, and changes with a frame among them.
#[test]
fn the_fingerprint_of_the_first_frames_ignores_what_follows_them() {
    let topology = linear_carbon_topology(12);
    let all = chain(&topology, 5);
    let frames = frames_of(&all);
    let directory = Directory::new();
    let path = directory.0.join("run.xtc");
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Xtc);
    let head = time_ordered(Arc::clone(&topology), frames[..3].iter().cloned());
    write_structure_set_with(&path, &head, &options).unwrap();
    let three = open_indexed_trajectory(&path, Arc::clone(&topology))
        .unwrap()
        .to_frame_index();
    let used = three.prefix_fingerprint(&path, 3).unwrap();
    assert!(used.same_content(three.fingerprint()));

    // The file grows by two frames.
    append(&path, &topology, &all, 3, 5, options.clone());
    let five = open_indexed_trajectory(&path, Arc::clone(&topology))
        .unwrap()
        .to_frame_index();
    assert!(five
        .prefix_fingerprint(&path, 3)
        .unwrap()
        .same_content(&used));
    assert!(three
        .prefix_fingerprint(&path, 3)
        .unwrap()
        .same_content(&used));
    assert!(five
        .prefix_fingerprint(&path, 5)
        .unwrap()
        .same_content(five.fingerprint()));
    assert!(!five
        .prefix_fingerprint(&path, 4)
        .unwrap()
        .same_content(&used));
    assert!(used.is_prefix_of_path(&path).unwrap());
    // Frame 0 starts the file, so no frames cover no bytes.
    assert_eq!(five.prefix_fingerprint(&path, 0).unwrap().byte_count(), 0);

    // A restarted run rewrites the last frame: the first three are as they
    // were.
    let (mut writer, _) = append_trajectory_with(
        &path,
        Arc::clone(&topology),
        KeepFrames::First(4),
        &options.into(),
    )
    .unwrap();
    writer
        .write_frame(shifted(&all, 0.25).get(4).unwrap())
        .unwrap();
    writer.finish().unwrap();
    let rewritten = open_indexed_trajectory(&path, Arc::clone(&topology))
        .unwrap()
        .to_frame_index();
    assert!(!rewritten.fingerprint().same_content(five.fingerprint()));
    assert!(rewritten
        .prefix_fingerprint(&path, 3)
        .unwrap()
        .same_content(&used));

    // A byte inside frame 1 changes.
    let first_frame = five.prefix_fingerprint(&path, 1).unwrap();
    let (start, end) = (five.frame_offsets()[1], five.frame_offsets()[2]);
    let middle = start + (end - start) / 2;
    let mut file = OpenOptions::new()
        .read(true)
        .write(true)
        .open(&path)
        .unwrap();
    let mut byte = [0_u8];
    file.seek(SeekFrom::Start(middle)).unwrap();
    std::io::Read::read_exact(&mut file, &mut byte).unwrap();
    file.seek(SeekFrom::Start(middle)).unwrap();
    file.write_all(&[byte[0] ^ 0x5a]).unwrap();
    drop(file);
    assert!(!five
        .prefix_fingerprint(&path, 3)
        .unwrap()
        .same_content(&used));
    assert!(!used.is_prefix_of_path(&path).unwrap());
    // Frame 0 is unchanged.
    assert!(five
        .prefix_fingerprint(&path, 1)
        .unwrap()
        .same_content(&first_frame));

    let beyond = five.prefix_fingerprint(&path, 6).unwrap_err();
    assert_eq!(beyond.kind(), TrajectoryIoErrorKind::FrameIndexOutOfRange);
    OpenOptions::new()
        .write(true)
        .open(&path)
        .unwrap()
        .set_len(end - 1)
        .unwrap();
    let short = five.prefix_fingerprint(&path, 2).unwrap_err();
    assert_eq!(short.kind(), TrajectoryIoErrorKind::IndexMismatch);
    assert!(five.prefix_fingerprint(&path, 1).is_ok());
}

/// Every frame of `trajectory`, read in order.
fn read_every(trajectory: &IndexedTrajectory) -> Vec<Geometry> {
    (0..trajectory.len())
        .map(|index| trajectory.read(index).unwrap())
        .collect()
}

/// Checks that a read, a load and a refresh of `trajectory` fail because its
/// file is released.
fn assert_released(trajectory: &mut IndexedTrajectory) {
    let error = trajectory.read(1).unwrap_err();
    assert_eq!(error.kind(), TrajectoryIoErrorKind::Released);
    assert_eq!(error.frame(), Some(1));
    assert!(
        error.to_string().ends_with("\". The file is closed."),
        "{error}"
    );
    let refused = trajectory.load([0, 1]).unwrap_err();
    assert_eq!(refused.kind(), TrajectoryIoErrorKind::Released);
    let refused = trajectory.refresh().unwrap_err();
    assert_eq!(refused.kind(), TrajectoryIoErrorKind::Released);
}

/// On Windows a folder that holds an open file cannot be renamed. A
/// released trajectory lets it move, and reopened at the new place, the
/// trajectory, its clone, and a clone on another thread read the same frames
/// there.
#[cfg(windows)]
#[test]
fn a_released_trajectory_lets_its_folder_move_and_reads_from_the_new_place() {
    let [.., (fixture, topology)] = fixtures();
    let directory = Directory::new();
    let folder = directory.0.join("Kinase");
    fs::create_dir_all(folder.join("data")).unwrap();
    let path = folder.join("data").join("md.xtc");
    fs::copy(&fixture, &path).unwrap();
    let trajectory = open(&path, &topology, Default::default());
    let expected = read_every(&trajectory);
    let copy = trajectory.clone();

    let (ready, read) = std::sync::mpsc::channel();
    let (reopened, wait) = std::sync::mpsc::channel::<()>();
    let analysis = trajectory.clone();
    let background = thread::spawn(move || {
        ready.send(read_every(&analysis)).unwrap();
        wait.recv().unwrap();
        (read_every(&analysis), analysis.path())
    });
    assert_eq!(read.recv().unwrap(), expected);

    let moved = directory.0.join("Kinase 2");
    assert!(fs::rename(&folder, &moved).is_err());
    copy.release();
    fs::rename(&folder, &moved).unwrap();
    let new_path = moved.join("data").join("md.xtc");
    trajectory.reopen(&new_path).unwrap();
    reopened.send(()).unwrap();

    let (background_reads, background_path) = background.join().unwrap();
    assert_eq!(background_reads, expected);
    assert_eq!(background_path, new_path);
    for reader in [&trajectory, &copy] {
        assert_eq!(read_every(reader), expected);
        for reads in read_at_once(reader, 4) {
            for (index, read) in reads.into_iter().enumerate() {
                assert_eq!(read.unwrap(), expected[index], "geometry {index}");
            }
        }
        assert_eq!(reader.path(), new_path);
    }
}

/// A released trajectory fails every read and refresh with one typed error
/// until it is reopened, and reopened, it reads by the index it kept.
#[test]
fn a_released_trajectory_fails_its_reads_until_it_is_reopened() {
    let [.., (fixture, topology)] = fixtures();
    let directory = Directory::new();
    let path = directory.0.join("md.xtc");
    fs::copy(&fixture, &path).unwrap();
    let mut trajectory = open(&path, &topology, Default::default());
    let expected = read_every(&trajectory);
    read_at_once(&trajectory, 4);
    let offsets = trajectory.frame_index().frame_offsets().as_ptr();
    let fingerprint = trajectory.fingerprint().clone();

    trajectory.release();
    trajectory.release();
    assert_released(&mut trajectory);
    assert_eq!(trajectory.len(), expected.len());
    for reads in read_at_once(&trajectory, 4) {
        for read in reads {
            assert_eq!(read.unwrap_err().kind(), TrajectoryIoErrorKind::Released);
        }
    }

    trajectory.reopen(&path).unwrap();
    assert_eq!(read_every(&trajectory), expected);
    assert_eq!(trajectory.frame_index().frame_offsets().as_ptr(), offsets);
    assert_eq!(trajectory.fingerprint(), &fingerprint);
    assert_eq!(trajectory.refresh().unwrap(), 0);
    // Reopening an open trajectory takes the file again.
    trajectory.reopen(&path).unwrap();
    assert_eq!(read_every(&trajectory), expected);
}

/// A reopen at a file of other bytes, or at no file, is refused, and the
/// trajectory stays released at its path.
#[test]
fn a_reopen_at_other_bytes_is_refused_and_the_trajectory_stays_released() {
    let topology = linear_carbon_topology(12);
    let directory = Directory::new();
    let path = chain_trr(&directory, &topology, 6);
    let mut trajectory = open(&path, &topology, Default::default());
    let expected = read_every(&trajectory);
    let other = directory.0.join("other.trr");
    write_structure_set_with(&other, &shifted(&chain(&topology, 6), 0.05), &trr_options()).unwrap();
    let shorter = directory.0.join("shorter.trr");
    write_structure_set_with(&shorter, &chain(&topology, 3), &trr_options()).unwrap();

    trajectory.release();
    for refused in [&other, &shorter] {
        let error = trajectory.reopen(refused).unwrap_err();
        assert_eq!(
            error.kind(),
            TrajectoryIoErrorKind::IndexMismatch,
            "{error}"
        );
        assert!(
            error
                .to_string()
                .ends_with("The file does not begin with the bytes the index covers."),
            "{error}"
        );
        assert_eq!(trajectory.path(), path);
        assert_released(&mut trajectory);
    }
    let missing = trajectory
        .reopen(directory.0.join("missing.trr"))
        .unwrap_err();
    assert_eq!(missing.kind(), TrajectoryIoErrorKind::Io);
    assert_released(&mut trajectory);

    // Moved there, the file is taken.
    fs::rename(&path, &other).unwrap();
    trajectory.reopen(&other).unwrap();
    assert_eq!(trajectory.path(), other);
    assert_eq!(read_every(&trajectory), expected);
}

/// A refresh after a reopen follows the file to its new place, and takes
/// the frames appended there.
#[test]
fn refresh_after_a_reopen_takes_the_frames_appended_at_the_new_place() {
    let topology = linear_carbon_topology(12);
    let all = chain(&topology, 6);
    let frames = frames_of(&all);
    let directory = Directory::new();
    let path = directory.0.join("run.xtc");
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Xtc);
    let head = time_ordered(Arc::clone(&topology), frames[..3].iter().cloned());
    write_structure_set_with(&path, &head, &options).unwrap();
    let mut trajectory = open_growing(&path, &topology);
    let mut copy = trajectory.clone();
    read_at_once(&trajectory, 4);

    trajectory.release();
    let moved = directory.0.join("moved.xtc");
    fs::rename(&path, &moved).unwrap();
    trajectory.reopen(&moved).unwrap();
    append(&moved, &topology, &all, 3, 6, options);

    assert_eq!(trajectory.refresh().unwrap(), 3);
    assert_eq!(copy.refresh().unwrap(), 3);
    let written = indexed_frames(&moved, &topology);
    for reader in [&trajectory, &copy] {
        assert_eq!(reader.path(), moved);
        for reads in read_at_once(reader, 4) {
            for (index, read) in reads.into_iter().enumerate() {
                assert_frame(index, &read.unwrap(), &written[index]);
            }
        }
    }
}

/// A release and a reopen through one clone reach the trajectory and every
/// other clone, those that opened a reader of their own on refresh included.
#[test]
fn a_release_and_a_reopen_through_a_clone_reach_every_clone() {
    let topology = linear_carbon_topology(12);
    let directory = Directory::new();
    let path = chain_trr(&directory, &topology, 6);
    let mut trajectory = open_growing(&path, &topology);
    let mut first = trajectory.clone();
    let mut second = first.clone();
    // Each refresh opens a reader of its own, since clones share it.
    assert_eq!(trajectory.refresh().unwrap(), 0);
    assert_eq!(first.refresh().unwrap(), 0);
    let expected = read_every(&trajectory);
    for reader in [&trajectory, &first, &second] {
        read_at_once(reader, 3);
    }

    first.release();
    for reader in [&mut trajectory, &mut first, &mut second] {
        assert_released(reader);
    }
    let moved = directory.0.join("moved.trr");
    fs::rename(&path, &moved).unwrap();
    second.reopen(&moved).unwrap();
    for reader in [&trajectory, &first, &second] {
        assert_eq!(reader.path(), moved);
        for reads in read_at_once(reader, 3) {
            for (index, read) in reads.into_iter().enumerate() {
                assert_eq!(read.unwrap(), expected[index], "geometry {index}");
            }
        }
    }
    assert_eq!(second.refresh().unwrap(), 0);
}

/// A clone that indexed further than its trajectory keeps reading the bytes
/// it indexed: a reopen or a refresh of the trajectory at a file that begins
/// with the trajectory's frames but not the clone's is refused, and the
/// clone reads on.
#[test]
fn a_reopen_or_refresh_refuses_a_file_without_the_frames_a_clone_indexed() {
    let topology = linear_carbon_topology(12);
    let all = chain(&topology, 6);
    let frames = frames_of(&all);
    let directory = Directory::new();
    let path = directory.0.join("run.xtc");
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Xtc);
    let first = |set: &StructureSet, count: usize| {
        time_ordered(
            Arc::clone(&topology),
            frames_of(set).into_iter().take(count),
        )
    };
    write_structure_set_with(&path, &first(&all, 3), &options).unwrap();
    let mut trajectory = open_growing(&path, &topology);
    let mut copy = trajectory.clone();
    append(&path, &topology, &all, 3, 6, options.clone());
    assert_eq!(copy.refresh().unwrap(), 3);
    let expected = read_every(&copy);
    assert_eq!(expected.len(), frames.len());

    // The trajectory's three frames, then three other ones; and the
    // trajectory's three frames alone.
    let rewritten = directory.0.join("rewritten.xtc");
    write_structure_set_with(&rewritten, &first(&all, 3), &options).unwrap();
    append(
        &rewritten,
        &topology,
        &shifted(&all, 0.4),
        3,
        6,
        options.clone(),
    );
    let shorter = directory.0.join("shorter.xtc");
    write_structure_set_with(&shorter, &first(&all, 3), &options).unwrap();

    let moved = directory.0.join("moved.xtc");
    fs::rename(&path, &moved).unwrap();
    for other in [&rewritten, &shorter] {
        let refused = trajectory.reopen(other).unwrap_err();
        assert_eq!(refused.kind(), TrajectoryIoErrorKind::IndexMismatch);
        assert_eq!(trajectory.path(), path);

        fs::copy(other, &path).unwrap();
        let refused = trajectory.refresh().unwrap_err();
        assert_eq!(refused.kind(), TrajectoryIoErrorKind::IndexMismatch);
        assert_eq!(trajectory.len(), 3);
        assert_eq!(read_every(&copy), expected);
        fs::remove_file(&path).unwrap();
    }

    // The file the clone indexed is taken.
    trajectory.reopen(&moved).unwrap();
    assert_eq!(read_every(&copy), expected);
    assert_eq!(trajectory.refresh().unwrap(), 3);
    assert_eq!(read_every(&trajectory), expected);
}
