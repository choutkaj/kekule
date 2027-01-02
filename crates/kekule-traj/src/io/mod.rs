//! Bounded pure-Rust file codecs for fixed-topology trajectories.
//!
//! The codecs implement the streaming contracts of [`crate`], filling
//! a caller's [`Geometry`](kekule_core::structure::Geometry) frame by frame, and
//! use the rest of Kekule only for topology, structural state, geometry, and
//! units.
//!
//! Start with [`read_structure_set`] to load an entire file into a
//! [`kekule::structure::StructureSet`](kekule_core::structure::StructureSet),
//! each geometry with its frame's time and step, and [`write_structure_set`] to
//! save one atomically. Every operation takes its options, which set the codec
//! and field policies; the defaults detect the format. Use [`open_trajectory`]
//! for sequential processing into one reused geometry, and
//! [`open_indexed_trajectory`] for verified random access, from a cached frame
//! index when the options hold one; its reader becomes an
//! [`IndexedTrajectory`](crate::IndexedTrajectory) that reads geometry `i` when
//! asked and loads chosen geometries into a set. Use
//! [`create_trajectory_writer`] for atomic path-backed writing, or
//! [`create_trajectory_stream_writer`] and [`write_structure_set_to`] for
//! writing into a host's stream, so that the host places the file. Each
//! operation takes a topology directly or from its structure set. Path readers
//! expose opening diagnostics through `open_report()` and verified format
//! metadata through `metadata()`. The [`xyz`], [`dcd`], [`trr`] and [`xtc`]
//! modules hold the codec-level readers and writers over caller-supplied
//! streams.
//!
//! # Examples
//!
//! ```
//! use std::sync::Arc;
//!
//! use kekule::math::Point3;
//! use kekule::structure::{Positions, Geometry, StructureSet};
//! use kekule::units::Length;
//! use kekule::smiles;
//! use kekule_traj::io::{read_structure_set, write_structure_set};
//!
//! let topology = Arc::new(smiles::read("[He]")?);
//! let points = vec![Point3::new(1.5, 0.0, 0.0)];
//! let geometry = Geometry::new(Positions::from_angstrom(points)?);
//! let frames = StructureSet::from_geometries(Arc::clone(&topology), [geometry])?;
//!
//! let path = std::env::temp_dir().join(format!("kekule-traj-io-{}.xyz", std::process::id()));
//! # let _ = std::fs::remove_file(&path);
//! // The `.xyz` extension selects the codec; an existing file is never replaced.
//! write_structure_set(&path, &frames)?;
//! let loaded = read_structure_set(&path, Arc::clone(&topology));
//! std::fs::remove_file(&path)?;
//! let loaded = loaded?;
//!
//! assert_eq!(loaded.len(), 1);
//! let position = loaded.get(0).unwrap().positions().get(0).unwrap().scaled(Length::from_nm(1.0).as_angstrom());
//! assert_eq!(position, Point3::new(1.5, 0.0, 0.0));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Supported profiles
//!
//! | Format | Reader | Writer |
//! |---|---|---|
//! | XYZ | constant-count multi-frame text with the atom lines `kekule::xyz` parses; configured length unit (angstrom by default) | deterministic strict text; optional frame state is rejected unless omitted, and omitted frame state and topology content are reported |
//! | DCD | common 32-bit-record `CORD` files in either byte order, common unit cells, fixed-atom reconstruction; frames counted in the file, whatever `NSET` says | canonical all-atom `CORD` in either byte order with optional unit cells; velocities, forces, properties, and times without a `DELTA` policy rejected unless omitted |
//! | TRR | GROMACS XDR frames with f32 or f64 position, box, velocity, and force blocks; zero boxes and frames without positions as options allow | one explicit f32 or f64 precision with per-frame optional blocks; properties rejected unless omitted; frames without a time or step rejected unless numbered |
//! | XTC | GROMACS magic 1995/2023, nonnegative i32 counts, unsigned 32-bit steps, small uncompressed and ordinary compressed coordinates; zero boxes as options allow | magic 1995/2023 at explicit lossy precision, bounding scaled coordinates and per-axis spans as GROMACS does; velocities, forces, and properties rejected unless omitted; frames without a time or step rejected unless numbered |
//!
//! Readers accept an owned topology or a shared `Arc<Topology>`. File coordinate
//! index `i` means topology dense atom index `i`. Counts and available metadata
//! (including XYZ element order) are checked automatically; matching counts
//! alone cannot establish atom identity, so callers that need it validate
//! semantic atom order themselves. Native units are converted once
//! at the codec boundary: DCD and default XYZ use angstrom, while TRR/XTC use
//! GROMACS nanometer/picosecond conventions. XTC coordinate resolution is
//! nominally `1 / precision` nanometers.
//!
//! Sequential readers retain one file handle and avoid a whole-file scan.
//! Codec-level indexed readers, such as [`xtc::IndexedXtcReader::new`], take
//! the stream position at opening as frame 0. Indexed readers retain one
//! handle, fully verify every frame from there during an O(file-size) index
//! build, store bounded checked offsets with capped geometric growth, and then
//! decode one complete frame per random read. Decoding validates into reusable
//! private scratch and publishes transactionally into the caller's
//! [`Geometry`](kekule_core::structure::Geometry). Random reads restore all
//! sequential reader state before publication. Clean EOF is accepted only
//! between frames, including through a bounded probe at exact frame/index
//! limits.
//!
//! [`open_indexed_trajectory`] runs the path-backed scan, which the
//! [cancellation](IndexedOpenOptions::cancellation) and
//! [progress](IndexedOpenOptions::progress) of its options stop and follow. Its
//! offsets export as a [`TrajectoryFrameIndex`] bound to a
//! [`TrajectoryFileFingerprint`] of the bytes it covers, and
//! [`TrajectoryOpenOptions::frame_index`] reopens the file from it without
//! scanning those bytes again. Such a reader still verifies every frame it
//! decodes and checks that each random read ends where the index places the
//! next frame. The index is a cache: one that does not fit the file is ignored,
//! and the file is scanned. The fingerprint is frozen, so a host may keep it
//! forever.
//!
//! # Growing files
//!
//! A trajectory that a running simulation keeps writing is read while it grows.
//! A file that only grew by appending is the same file with more frames: its
//! fingerprint's content is a prefix of it
//! ([`TrajectoryFileFingerprint::is_prefix_of_path`]), whereas a file whose
//! existing bytes changed is not; the frame-count fields of a DCD header, which
//! writers rewrite as they append, are not content.
//! [`IndexedFileTrajectoryReader::refresh`] indexes the frames appended since
//! the reader opened, verifying each, without scanning the indexed frames
//! again, and an index exported earlier opens the grown file the same way. A
//! refresh reads the file the path names when it runs. Opened with
//! [`TrajectoryOpenOptions::growing`], an indexed reader takes a final frame
//! the writer has not finished as pending
//! ([`IndexedFileTrajectoryReader::pending_byte_count`]) rather than as
//! corruption, and still rejects corrupt data wherever it lies; a file that
//! does not yet hold a complete frame, or for DCD a complete header, fails to
//! open as [`TrajectoryIoErrorKind::Incomplete`], to be opened again later.
//!
//! Codec writers append each frame after the previous one and never rewrite
//! a frame; DCD writes its header first and later rewrites only its frame
//! count. After [`TrajectoryWriter::flush`] the stream holds a complete
//! trajectory of the frames written so far, a DCD header counting them, so
//! a reader in another process sees whole frames and at most one partial
//! frame after them. A simulation whose trajectory is viewed while it runs
//! writes through a [`TrajectoryStreamWriter`] over the destination file and
//! flushes after each frame.
//!
//! [`TrajectoryWriter::flush`]: crate::TrajectoryWriter::flush
//! [`TrajectoryIoErrorKind::Incomplete`]: crate::TrajectoryIoErrorKind::Incomplete
//!
//! # Continuing a file after a restart
//!
//! A run restarted from a checkpoint continues its trajectory file with
//! [`append_trajectory`]. It verifies the frames the file holds as a reader
//! of a growing file does, keeps those [`KeepFrames`] selects, such as the
//! frames a checkpoint at some step covers, cuts the file after them, and
//! returns a [`TrajectoryStreamWriter`] that appends after them, with a
//! [`TrajectoryAppendReport`] of the frames and bytes it removed; its
//! [`AppendOptions`] can follow and cancel its scan of the file. Given the
//! write options the file was written with, which it checks where the file
//! records them, the continued file is, byte for byte, the file one
//! uninterrupted run writes. A process that dies at any point leaves a file
//! that a later call continues, and a reader following the file sees the
//! cut of frames it indexed as [`TrajectoryIoErrorKind::IndexMismatch`],
//! opens the file again, and refreshes to pick up the appended frames.
//!
//! [`TrajectoryIoErrorKind::IndexMismatch`]: crate::TrajectoryIoErrorKind::IndexMismatch
//!
//! # Writing files
//!
//! Path writers stage a temporary sibling. Only consuming
//! [`FileTrajectoryWriter::finish`] flushes, synchronizes, finalizes format
//! metadata, and publishes a nonempty trajectory. Any failed frame write or an
//! empty finish prevents publication. Its single rename can fail on Windows
//! while another program briefly holds the destination; a host that retries or
//! places files itself writes through a [`TrajectoryStreamWriter`], whose
//! consuming [`TrajectoryStreamWriter::finish`] finalizes and flushes the
//! host's stream and returns it. The saving helpers reject unsupported set
//! properties before opening a writer. Format policies also reject unsupported
//! frame fields unless their `geometry_metadata`, `properties`, or `cell`
//! options omit them; they never silently discard them, and the writers'
//! reports name what they omit. XTC and TRR number frames without a time or
//! step, and DCD frames whose steps are missing or off its header's sequence,
//! only under an explicit [`FrameTimingPolicy::Number`]. Defaults preserve an
//! existing destination, use TRR f32 with its lambda frame property, DCD
//! without cells, and XTC resolution of 0.001 nm. Use explicit write options
//! when those profiles do not fit the data.
//!
//! # Limits and unsupported formats
//!
//! [`TrajectoryIoLimits`] bounds attacker-controlled atoms, frames, records,
//! scratch, index storage, text, comments, and detection before allocation or
//! seeking. Amber NetCDF, PDB, GRO/G96, Amber ASCII, LAMMPS dump, reactive
//! trajectories, and compressed wrappers are outside this initial profile and
//! return structured unsupported-format or unsupported-variant errors.
mod append;
mod cell;
mod codec;
pub mod dcd;
mod decoded;
mod detect;
mod file_reader;
mod file_writer;
mod frame_index;
mod frame_state;
mod indexed_reader;
pub(crate) mod indexed_trajectory;
mod limits;
mod metadata;
mod options;
mod shared_file;
pub mod trr;
mod util;
pub mod xtc;
pub mod xyz;

pub use append::{
    append_trajectory, append_trajectory_with, AppendOptions, KeepFrames, TrajectoryAppendReport,
};
pub use cell::ZeroBoxPolicy;
pub use detect::{
    detect_trajectory_format, FormatDetectionEvidence, TrajectoryFormatDetection,
    TrajectoryFormatHint,
};
pub use file_reader::{
    open_indexed_trajectory, open_indexed_trajectory_with, open_trajectory, open_trajectory_with,
    read_structure_set, read_structure_set_with, IndexedFileTrajectoryReader,
    SequentialFileTrajectoryReader,
};
pub use file_writer::{
    create_trajectory_stream_writer, create_trajectory_writer, create_trajectory_writer_with,
    write_structure_set, write_structure_set_to, write_structure_set_with, FileTrajectoryWriter,
    OverwritePolicy, TrajectoryStreamWriter, TrajectoryWriteOptions,
};
pub use frame_index::{TrajectoryFileFingerprint, TrajectoryFrameIndex};
pub use frame_state::FrameTimingPolicy;
pub use limits::TrajectoryIoLimits;
pub use metadata::{
    CoordinateEncoding, FieldAvailability, FileTrajectoryMetadata, RandomAccessCapability,
    ScalarPrecision, TrajectoryFieldAvailability, TrajectoryOpenNote, TrajectoryOpenReport,
};
pub use options::{IndexedOpenOptions, TrajectoryOpenOptions};

pub(crate) use decoded::DecodedGeometry;
pub(crate) use frame_index::{index_mismatch, FrameOffsets, FrameStamp, IndexBuildControl};
pub(crate) use limits::{projected_index_limit, reserve_index_for_push};
pub(crate) use shared_file::{FileSlot, SharedFile};
pub(crate) use util::{
    codec_context, frame_offset_context, io_context, probe_seekable_eof, require_no_partial_frame,
    require_nonempty_writer, validation_cause,
};

#[cfg(test)]
mod tests;
