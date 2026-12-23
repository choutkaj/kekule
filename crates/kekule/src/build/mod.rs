//! Periodic box construction and force-field-independent explicit solvent.
//!
//! These operations create starting structures, not parameterized or equilibrated
//! simulation systems. Existing coordinates, chemistry, and entity annotations are
//! preserved. Solvation publishes one new topology layout; old selections and
//! parameter assignments remain bound to the original one. Existing owner properties
//! are cleared under the ordinary append contract and listed in the optional report.
//!
//! [`fragments`] is the library of named fragments that
//! [`StructureEditor`](crate::structure::StructureEditor) attaches, places and fuses.
//!
//! [`add_periodic_box`] sets a fully periodic cell on a
//! [`Structure`](crate::structure::Structure), and [`solvate`] fills that cell with
//! water and ions.

mod fragments;
mod solvent;

pub use fragments::{fragment, fragments};
pub use solvent::{
    add_periodic_box, solvate, BoxShape, NegativeIon, PeriodicBoxOptions, PositiveIon,
    SoluteChargeBasis, SoluteRadii, SolventOptions, SolventReport, SystemBuildError, WaterModel,
};
