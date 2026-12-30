//! Trajectory file codecs, streaming readers and writers, indexed
//! trajectories, and unwrapping through time.
//!
//! A trajectory has one fixed topology: file atom `i` is topology atom `i`.
//! A loaded trajectory is a [`crate::structure::StructureSet`]; each frame is
//! one of its [`crate::structure::Geometry`]s, whose time and MD step are
//! fields of the geometry.
//!
//! - [`io`] holds pure-Rust XYZ, DCD, TRR and XTC codecs, the path readers
//!   and writers, and [`io::read_structure_set`] and
//!   [`io::write_structure_set`] for whole files.
//! - A [`TrajectoryReader`] fills a caller's geometry frame by frame, and a
//!   [`TrajectoryWriter`] takes a [`crate::structure::StructureView`];
//!   [`TrajectoryIoError`] reports every failure, classified by
//!   [`TrajectoryIoErrorKind`].
//! - [`IndexedTrajectory`] verifies and indexes a file for random access
//!   from any thread, follows a file that grows by appending, and loads
//!   chosen frames into a set.
//! - [`periodic`] unwraps molecules in time, on a set or frame by frame;
//!   making them whole and imaging them is
//!   [`crate::structure::periodic`].
//!
//! Operations on many geometries take a set; out-of-core callers loop over
//! frames and call the single-geometry operation or feed an accumulator:
//!
//! ```
//! use kekule::alignment::{RmsfAccumulator, RmsfResult};
//! use kekule::structure::{Geometry, StructureView};
//! use kekule::topology::AtomSelection;
//! use kekule::traj::TrajectoryReader;
//! # fn reduce(reader: &mut impl TrajectoryReader, atoms: &AtomSelection)
//! # -> Result<RmsfResult, Box<dyn std::error::Error>> {
//! let topology = reader.shared_topology();
//! let mut rmsf = RmsfAccumulator::new(atoms)?;
//! let mut frame = Geometry::default();
//! let mut index = 0;
//! while reader.read_next(&mut frame)? {
//!     // Apply any intended periodic preprocessing and fitting here.
//!     rmsf.observe(index, &StructureView::new(&topology, &frame)?, 1.0)?;
//!     index += 1;
//! }
//! Ok(rmsf.finish()?)
//! # }
//! ```
mod trajectory;

pub mod io;
pub mod periodic;

pub use io::indexed_trajectory::IndexedTrajectory;
pub(crate) use trajectory::FrameData;
pub use trajectory::{
    SeekableTrajectoryReader, TrajectoryFormat, TrajectoryIoError, TrajectoryIoErrorKind,
    TrajectoryIoOperation, TrajectoryReader, TrajectoryWriter,
};
