//! Random access to an indexed trajectory file: [`IndexedTrajectory`].

use std::fmt;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, PoisonError};

#[cfg(doc)]
use crate::TrajectoryIoErrorKind;
use crate::{SeekableTrajectoryReader, TrajectoryIoError, TrajectoryIoOperation, TrajectoryReader};
use kekule_core::structure::{Geometry, StructureSet};
use kekule_core::topology::Topology;

use super::{IndexedFileTrajectoryReader, TrajectoryFileFingerprint, TrajectoryFrameIndex};

/// A verified, indexed trajectory file read by frame index from any thread:
/// the open file, its frame index, and a pool of readers.
///
/// Make one from an [indexed reader](super::open_indexed_trajectory) with
/// [`IndexedFileTrajectoryReader::into_indexed_trajectory`]. [`Self::read`]
/// decodes frame `i` into a new [`Geometry`] with its time and step, and
/// [`Self::load`] loads chosen frames into a [`StructureSet`]. XTC decodes
/// coordinates to single precision first, and a DCD with fixed atoms fills
/// each frame's array with the fixed atoms before its free ones.
///
/// Reads from several threads run at once: each takes a reader of the pool,
/// or forks one when all are busy, so the pool grows to the most reads that
/// ran at once, and no lock is held while a frame decodes. Every reader
/// shares the frame index and the one file handle, read positionally, so
/// forking one reads the start of the file alone and every reader gives the
/// same geometry. On Windows, reads of one handle take turns, and the
/// decoding still runs at once.
///
/// A read decodes whatever bytes the file holds at the indexed offsets;
/// kekule does not watch the file.
/// - A file truncated while it is open fails every read of the frames it no
///   longer holds with one error, [`TrajectoryIoErrorKind::IndexMismatch`]
///   naming the frame. The frames before them read as before.
/// - Bytes rewritten in place are read as they now are. A rewritten frame
///   of the same size reads without error, until [`Self::refresh`] finds
///   that the indexed bytes changed and fails.
/// - A file replaced at its path keeps reading through the open file. A
///   refresh opens the path again. When the new file begins with the
///   indexed bytes, and with those of any clone that indexed further, the
///   refresh takes it, and every reader reads it from then on, the clones'
///   included. Otherwise the refresh fails.
///
/// After a failed refresh, opening the file again is the way back. A host
/// that must know of changes between refreshes compares
/// [`Self::fingerprint`] with [`TrajectoryFileFingerprint::is_prefix_of_path`],
/// or keeps the [`TrajectoryFrameIndex::prefix_fingerprint`] of the frames it
/// used, which samples the indexed bytes of those frames alone.
///
/// A host closes the file with [`Self::release`] and opens it again, at the
/// same path or another, with [`Self::reopen`], such as to move the folder
/// that holds it: on Windows, a folder that holds an open file cannot be
/// renamed. Both act on the trajectory, its clones, and all their readers
/// at once, from any of them and any thread, and keep the frame index, the
/// pool, and the fingerprint. In between, reads and refreshes fail with
/// [`TrajectoryIoErrorKind::Released`].
///
/// ```no_run
/// use kekule_traj::io::open_indexed_trajectory;
///
/// let topology = kekule::smiles::read("CC", &Default::default())?.topology;
/// let trajectory = open_indexed_trajectory("Kinase/data/run.xtc", topology, Default::default())?
///     .into_indexed_trajectory();
/// let copy = trajectory.clone();
/// trajectory.release();
/// std::fs::rename("Kinase", "Kinase 2")?;
/// copy.reopen("Kinase 2/data/run.xtc")?;
/// let geometry = trajectory.read(0)?;
/// let every_tenth = trajectory.load((0..trajectory.len()).step_by(10))?;
/// assert_eq!(trajectory.path(), copy.path());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// Cloning reads nothing: the clone shares the file and the frame index,
/// with an empty pool. Refreshing either adds frames to it alone, so a host
/// can hand a clone to an analysis and refresh the original meanwhile. While
/// both share the index, a refresh that finds new frames first copies the
/// offset table, one offset per frame, and the first refresh of either reads
/// the start of the file once more.
pub struct IndexedTrajectory {
    /// The reader the trajectory was made of: the pool's readers are forked
    /// from it, and it alone refreshes. It serves no read, and clones share
    /// it until one of them refreshes.
    reader: Arc<IndexedFileTrajectoryReader>,
    idle: Mutex<Vec<IndexedFileTrajectoryReader>>,
}

impl Clone for IndexedTrajectory {
    fn clone(&self) -> Self {
        Self {
            reader: Arc::clone(&self.reader),
            idle: Mutex::new(Vec::new()),
        }
    }
}

impl fmt::Debug for IndexedTrajectory {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("IndexedTrajectory")
            .field("path", &self.path())
            .field("frame_count", &self.reader.frame_count())
            .finish_non_exhaustive()
    }
}

impl IndexedTrajectory {
    /// The topology every frame is bound to.
    pub fn topology(&self) -> &Topology {
        self.reader.topology()
    }

    /// A shared handle to [`Self::topology`].
    pub fn shared_topology(&self) -> Arc<Topology> {
        self.reader.shared_topology()
    }

    /// The number of indexed frames.
    pub fn len(&self) -> usize {
        self.reader.frame_count().unwrap_or(0)
    }

    /// Whether no frame is indexed.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The trajectory file: the path it was opened from, or the one it was
    /// last [reopened](Self::reopen) at.
    pub fn path(&self) -> PathBuf {
        self.reader.path()
    }

    /// Closes the file for the trajectory, its clones, and all their
    /// readers. Reads and refreshes already running finish first, and this
    /// returns after them; reads that start meanwhile wait for it, so a long
    /// refresh delays them. Until [`Self::reopen`], reads and refreshes fail
    /// with [`TrajectoryIoErrorKind::Released`]. Releasing again does
    /// nothing.
    pub fn release(&self) {
        self.reader.slot().release();
    }

    /// Opens the file at `path` for the trajectory, its clones, and all
    /// their readers, once the reads running finish, and makes `path` their
    /// [`Self::path`]. The file must begin with the bytes the frame index
    /// covers, as [`TrajectoryFileFingerprint::is_prefix_of_path`] checks,
    /// and with those of any clone that indexed further: nothing is scanned
    /// again. A refresh then reads the file at `path`.
    ///
    /// It reopens a released file, at its old path too, and moves an open
    /// one. Errors keep naming the file as it was opened.
    ///
    /// # Errors
    ///
    /// [`TrajectoryIoErrorKind::Io`] when the file cannot be opened or read,
    /// and [`TrajectoryIoErrorKind::IndexMismatch`] when it does not begin
    /// with the indexed bytes. Failure changes nothing: a released file stays
    /// released.
    pub fn reopen(&self, path: impl AsRef<Path>) -> Result<(), TrajectoryIoError> {
        self.reader.reopen(path.as_ref())
    }

    /// The frame index: offsets, times, and steps of every frame. A host
    /// keeps it with [`TrajectoryFrameIndex::to_bytes`] and opens the file
    /// again from it without scanning
    /// ([`TrajectoryOpenOptions::frame_index`](super::TrajectoryOpenOptions::frame_index)).
    ///
    /// While a host keeps the index, each [`Self::refresh`] that adds
    /// frames copies the offsets, so the host's index stays as it was.
    pub fn frame_index(&self) -> TrajectoryFrameIndex {
        self.reader.to_frame_index()
    }

    /// The fingerprint of the bytes the frame index covers.
    pub fn fingerprint(&self) -> &TrajectoryFileFingerprint {
        self.reader.fingerprint()
    }

    /// Reads frame `index` as a new geometry bound to the topology, with its
    /// time and step.
    ///
    /// # Errors
    ///
    /// [`TrajectoryIoErrorKind::FrameIndexOutOfRange`] past the last indexed
    /// frame, [`TrajectoryIoErrorKind::Released`] while the file is
    /// released, [`TrajectoryIoErrorKind::IndexMismatch`] for a frame the
    /// file no longer holds, and the decoding errors of the codec.
    pub fn read(&self, index: usize) -> Result<Geometry, TrajectoryIoError> {
        if index >= self.len() {
            return Err(TrajectoryIoError::frame_index_out_of_range(index));
        }
        // Held to the end, so a release waits for the read.
        let Some(_path) = self.reader.slot().enter() else {
            return Err(self
                .reader
                .released(TrajectoryIoOperation::ReadFrame)
                .with_frame(index));
        };
        let lost = |error| self.reader.lost_frame(index, error);
        let mut reader = self.take().map_err(lost)?;
        let read = reader.read_geometry(index);
        // A failed read puts the stream back, so the reader stays usable.
        self.give_back(reader);
        read.map_err(lost)
    }

    /// Reads the frames `indices` into a set in memory, in the requested
    /// order. Ranges and strides can be written as
    /// `(start..end).step_by(stride)`, and every frame as `0..len()`.
    /// Indices may repeat and come in any order; a repeated index is read
    /// once and its geometry shared. Frames keep their times and steps.
    /// A host that needs progress or cancellation reads frame by frame with
    /// [`Self::read`] and builds the set itself.
    ///
    /// # Errors
    ///
    /// [`TrajectoryIoErrorKind::FrameIndexOutOfRange`] for the first index
    /// past the last frame, before anything is read, and otherwise the first
    /// failure of [`Self::read`].
    pub fn load(
        &self,
        indices: impl IntoIterator<Item = usize>,
    ) -> Result<StructureSet, TrajectoryIoError> {
        let indices = indices.into_iter().collect::<Vec<_>>();
        if let Some(&index) = indices.iter().find(|&&index| index >= self.len()) {
            return Err(TrajectoryIoError::frame_index_out_of_range(index));
        }
        let mut unique = indices.clone();
        unique.sort_unstable();
        unique.dedup();
        let read = unique
            .iter()
            .map(|&index| self.read(index))
            .collect::<Result<Vec<_>, _>>()?;
        let geometries = indices.iter().map(|index| {
            let slot = unique.binary_search(index).expect("every index was read");
            read[slot].clone()
        });
        StructureSet::from_geometries(self.shared_topology(), geometries)
            .map_err(TrajectoryIoError::invalid_set_geometry)
    }

    /// Indexes the frames appended to the file since the trajectory was
    /// opened or last refreshed, as [`IndexedFileTrajectoryReader::refresh`]
    /// does, and returns how many there are.
    ///
    /// The pool's readers are kept and read by the new index, which they
    /// share. A trajectory whose clone shares its reader first opens a
    /// reader of its own, as the pool does; it reads the file the clones
    /// read, and follows its release and reopening. Failure changes nothing.
    ///
    /// ```no_run
    /// use kekule_traj::io::{open_indexed_trajectory, TrajectoryOpenOptions};
    ///
    /// let topology = kekule::smiles::read("CC", &Default::default())?.topology;
    /// // The trajectory of a running simulation.
    /// let options = TrajectoryOpenOptions {
    ///     growing: true,
    ///     ..Default::default()
    /// };
    /// let mut trajectory =
    ///     open_indexed_trajectory("run.xtc", topology, options.into())?.into_indexed_trajectory();
    /// loop {
    ///     let added = trajectory.refresh()?;
    ///     for index in trajectory.len() - added..trajectory.len() {
    ///         let geometry = trajectory.read(index)?;
    ///         // Show the new geometry.
    ///     }
    ///     # break;
    ///     // Wait for the simulation to write more.
    /// }
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The errors of [`IndexedFileTrajectoryReader::refresh`]. A truncated
    /// or rewritten file fails with [`TrajectoryIoErrorKind::IndexMismatch`]:
    /// open it again. A released file fails with
    /// [`TrajectoryIoErrorKind::Released`].
    pub fn refresh(&mut self) -> Result<usize, TrajectoryIoError> {
        let previous = self.len();
        if Arc::get_mut(&mut self.reader).is_none() {
            // A clone shares the reader, so this one refreshes one of its own.
            let slot = Arc::clone(self.reader.slot());
            let Some(_path) = slot.enter() else {
                return Err(self.reader.released(TrajectoryIoOperation::Index));
            };
            self.reader = Arc::new(self.reader.fork()?);
        }
        let reader =
            Arc::get_mut(&mut self.reader).expect("this trajectory alone holds its reader");
        let idle = self.idle.get_mut().unwrap_or_else(PoisonError::into_inner);
        // The pool lets go of the index, so the refresh extends it in place.
        for pooled in idle.iter_mut() {
            pooled.release_index();
        }
        let refreshed = reader.refresh();
        for pooled in idle.iter_mut() {
            pooled.share_index(reader);
        }
        refreshed?;
        Ok(reader
            .frame_count()
            .unwrap_or(previous)
            .saturating_sub(previous))
    }

    fn idle(&self) -> std::sync::MutexGuard<'_, Vec<IndexedFileTrajectoryReader>> {
        self.idle.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// A reader of the pool, or a new one forked from the trajectory's.
    fn take(&self) -> Result<IndexedFileTrajectoryReader, TrajectoryIoError> {
        if let Some(reader) = self.idle().pop() {
            return Ok(reader);
        }
        self.reader.fork()
    }

    fn give_back(&self, reader: IndexedFileTrajectoryReader) {
        self.idle().push(reader);
    }
}

impl IndexedFileTrajectoryReader {
    /// An [`IndexedTrajectory`] of the reader's indexed frames, without
    /// opening or scanning the file again. It reads the file object the
    /// reader opened; the reader's sequential position does not matter.
    ///
    /// ```no_run
    /// use kekule_traj::io::{open_indexed_trajectory, TrajectoryOpenOptions};
    ///
    /// let topology = kekule::smiles::read("CC", &Default::default())?.topology;
    /// let options = TrajectoryOpenOptions {
    ///     growing: true,
    ///     ..Default::default()
    /// };
    /// let reader = open_indexed_trajectory("run.xtc", topology, options.into())?;
    /// println!("{} bytes still being written", reader.pending_byte_count());
    /// let geometry = reader.into_indexed_trajectory().read(0)?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn into_indexed_trajectory(self) -> IndexedTrajectory {
        IndexedTrajectory {
            reader: Arc::new(self),
            idle: Mutex::new(Vec::new()),
        }
    }
}
