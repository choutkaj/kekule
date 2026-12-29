//! Streaming reader and writer contracts, the frame publication of
//! decoders, and the trajectory I/O error type.
//!
//! A frame is a [`crate::structure::Geometry`] with its time and MD step: a
//! reader fills a caller's geometry, and a writer takes a
//! [`crate::structure::StructureView`]. [`TrajectoryIoError`] reports every
//! codec and file failure.

mod error;
mod format;
mod frame;
pub(crate) mod reason;
mod stream;

pub use error::{TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation};
pub use format::TrajectoryFormat;
pub(crate) use frame::FrameData;
pub use stream::{SeekableTrajectoryReader, TrajectoryReader, TrajectoryWriter};
