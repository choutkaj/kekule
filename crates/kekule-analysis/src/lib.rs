//! Work on kekule coordinates: building (placement, hydrogens, solvent and ion
//! boxes, assemblies), alignment and RMSD, sequence alignment, clustering,
//! DSSP, interactions, structure validation, and the selection language.
//!
//! Most users depend on [`kekule`](https://docs.rs/kekule), which re-exports
//! this crate and the ones below it under one path per module.
#![forbid(unsafe_code)]
// SPEC "Panics": an internal invariant is an `expect` naming it, never an
// `unwrap`. Tests may unwrap (`clippy.toml`).
#![warn(clippy::unwrap_used)]
#![warn(rustdoc::broken_intra_doc_links)]

#[macro_use]
extern crate kekule_core;

pub mod alignment;
pub mod assembly;
pub mod build;
pub mod clustering;
pub mod diagnostics;
pub mod dssp;
pub mod interactions;
pub mod select;
pub mod sequence;
pub mod structure;
