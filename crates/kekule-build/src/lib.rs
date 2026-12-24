#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![warn(rustdoc::broken_intra_doc_links)]

//! Periodic box construction and force-field-independent explicit solvent for
//! Kekule structures.
//!
//! These operations create starting structures, not parameterized or equilibrated
//! simulation systems. Existing coordinates, chemistry, and entity annotations are
//! preserved. Solvation publishes one new topology layout; old selections and
//! parameter assignments remain bound to the original one. Existing owner properties
//! are cleared under the ordinary append contract and listed in the optional report.
//!
//! [`add_periodic_box`] sets a fully periodic cell on a
//! [`Structure`](kekule::structure::Structure), and [`solvate`] fills that cell with
//! water and ions.
//!
//! Hydrogens, atoms and fragments are placed by `kekule` itself, on a draft
//! ([`kekule::structure::placement`]).

mod solvent;

pub use solvent::{
    add_periodic_box, solvate, BoxShape, NegativeIon, PeriodicBoxOptions, PositiveIon,
    SoluteChargeBasis, SoluteRadii, SolventOptions, SolventReport, SystemBuildError, WaterModel,
};

// Compile and run the README's example so it cannot drift from the API.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeExamples;
