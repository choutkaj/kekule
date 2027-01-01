//! Stereo algorithms: CIP descriptors, stereo from coordinates, stereo
//! cleanup and perception, and source stereo marks. The represented stereo
//! they read and write is `kekule-core`'s.

mod centers;
pub mod cip;
pub mod cleanup;
pub mod coordinates;
pub mod marks;
pub use centers::{stereocenters, Stereocenter};
pub use cleanup::perception::StereoSearchOptions;
