//! File formats of kekule: Molfile and SDF, XYZ, CIF and mmCIF, PDB, chemical
//! component dictionary files, templates and residue naming, the
//! macromolecular bond resolver, structure provenance, assembly definitions,
//! and detection of a structure file's format.
//!
//! Most users depend on [`kekule`](https://docs.rs/kekule), which re-exports
//! this crate and the ones around it under one path per module.
#![forbid(unsafe_code)]
// SPEC "Panics": an internal invariant is an `expect` naming it, never an
// `unwrap`. Tests may unwrap (`clippy.toml`).
#![warn(clippy::unwrap_used)]
#![warn(rustdoc::broken_intra_doc_links)]

pub mod assembly;
pub mod components;
pub mod formats;
pub mod interpretation;
pub mod mmcif;
pub mod molfile;
pub mod pdb;
pub mod provenance;
pub mod sdf;
pub mod sequence;
pub mod xyz;

#[cfg(test)]
mod test_fixtures;
