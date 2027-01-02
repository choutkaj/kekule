//! Streaming reader and writer contracts and the trajectory I/O error type.
//!
//! A frame is a
//! [`kekule::structure::Geometry`](kekule_core::structure::Geometry) with its
//! time and MD step: a reader fills a caller's geometry, and a writer takes a
//! [`kekule::structure::StructureView`](kekule_core::structure::StructureView).
//! [`TrajectoryIoError`] reports every codec and file failure.

mod error;
mod format;
pub(crate) mod reason;
mod stream;

pub use error::{TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation};
pub use format::TrajectoryFormat;
pub use stream::{SeekableTrajectoryReader, TrajectoryReader, TrajectoryWriter};
