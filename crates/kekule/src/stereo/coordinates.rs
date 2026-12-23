//! Read-only stereo inference from coordinates, its explicit
//! materialization into represented stereo, and represented stereo restated
//! as the coordinates show it.
mod inference;

pub use inference::{
    infer_coordinate_stereo, materialize_coordinate_stereo, state_coordinate_stereo,
    CoordinateStereoError, CoordinateStereoMaterializationReport, CoordinateStereoOptions,
    CoordinateStereoResult, CoordinateStereoStatement,
};
