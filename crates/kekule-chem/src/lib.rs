//! Chemistry on kekule topologies: perception (valence, rings, aromaticity,
//! conjugation, resonance, CIP), kekulization and normalization of source
//! chemistry, stereo perception and stereo from coordinates, bond orders from
//! coordinates, hydrogens, canonical labels, SMILES, SMARTS and substructure
//! search, tautomers, standardization, descriptors, preparation, and charges.
//!
//! Most users depend on [`kekule`](https://docs.rs/kekule), which re-exports
//! this crate and the ones around it under one path per module.
#![forbid(unsafe_code)]
// SPEC "Panics": an internal invariant is an `expect` naming it, never an
// `unwrap`. Tests may unwrap (`clippy.toml`).
#![warn(clippy::unwrap_used)]
#![warn(rustdoc::broken_intra_doc_links)]

#[macro_use]
extern crate kekule_core;

pub mod bond_orders;
pub mod charges;
pub mod descriptors;
pub mod diagnostics;
pub mod hydrogens;
#[doc(hidden)]
pub mod normalization;
pub mod perception;
pub mod query;
pub mod smarts;
pub mod smiles;
pub mod standardization;
pub mod stereo;
pub mod structure;
pub mod substructure;
pub mod tautomers;

#[cfg(test)]
mod test_fixtures;
