//! The structural core of kekule: units, math, diagnostics, elements, atoms
//! and bonds, `Topology` and its editor, molecules, the hierarchy and polymer
//! vocabulary, represented stereo, properties, selections, geometries,
//! structures and structure sets, and crystal symmetry.
//!
//! Most users depend on [`kekule`](https://docs.rs/kekule), which re-exports
//! this crate and the ones above it under one path per module.
#![forbid(unsafe_code)]
// SPEC "Panics": an internal invariant is an `expect` naming it, never an
// `unwrap`. Tests may unwrap (`clippy.toml`).
#![warn(clippy::unwrap_used)]
#![warn(rustdoc::broken_intra_doc_links)]

#[macro_use]
#[doc(hidden)]
pub mod fixed_u32_id;

#[macro_use]
mod named_enum;

pub mod crystal;
pub mod diagnostics;
mod draft;
pub mod hydrogens;
pub mod math;
pub mod molecule;
#[doc(hidden)]
pub mod par;
pub mod properties;
pub mod stereo;
pub mod structure;
pub mod topology;
pub mod units;

pub use draft::DraftError;

#[cfg(test)]
mod test_fixtures;
