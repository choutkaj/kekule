//! Building structures: placement, named fragments, periodic boxes, and
//! explicit solvent.
//!
//! These make starting structures, not parameterized or equilibrated
//! simulation systems. [`add_periodic_box`] sets a fully periodic cell on a
//! [`Structure`](kekule_core::structure::Structure), and [`solvate`] fills that
//! cell with water and ions, keeping existing coordinates, chemistry, and
//! entity annotations. Solvation publishes a new topology layout, so old
//! selections and parameter assignments stay bound to the old one; it
//! clears owner properties and lists them in its report.
//!
//! [`add_hydrogens`] places a structure's implicit hydrogens in one call;
//! [`placement::Placement`] attaches, places, and fuses the [`fragments`],
//! and adds hydrogens to chosen atoms.

mod fragments;
mod hydrogens;
pub mod placement;
mod solvent;

pub use fragments::{fragment, fragments};
pub use hydrogens::{add_hydrogens, add_hydrogens_with};
pub use solvent::{
    add_periodic_box, solvate, solvate_with, BoxShape, BoxSizing, NegativeIon, PositiveIon,
    SoluteChargeBasis, SoluteRadii, SolventOptions, SolventReport,
};
