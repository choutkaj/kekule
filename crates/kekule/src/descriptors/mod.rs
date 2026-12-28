//! Read-only small-molecule descriptors: formula and masses, atomic masses,
//! canonical atom ranking, and rotatable bonds.
//!
//! Descriptor calculation never mutates or perceives the input; a descriptor
//! that needs perception it cannot reuse computes it on a temporary copy.
//! Formula and masses count every hydrogen: graph hydrogens, fixed counts,
//! and inferred counts, which need installed valence perception. They fail
//! rather than omit an inferred count that is not perceived.
//!
//! Average masses use CIAAW 2024 abridged standard atomic weights for unlabeled
//! atoms. Monoisotopic masses use AME 2020 atomic masses for the most abundant
//! naturally occurring isotope selected from CIAAW 2024 compositions. Explicit
//! isotope labels use their AME 2020 mass in either calculation. Both mass
//! calculations subtract the aggregate formal charge times the CODATA 2022
//! electron mass. Missing standard weights or natural isotopes are reported as
//! structured errors; no mass-number substitute is used.
//!
//! # Example
//!
//! ```
//! use kekule::descriptors::{molecular_formula, MolecularDescriptorError};
//!
//! let mut ethanol = kekule::smiles::to_molecules("CCO")?.remove(0);
//! // SMILES leaves ethanol's hydrogens to inference.
//! assert!(matches!(
//!     molecular_formula(&ethanol),
//!     Err(MolecularDescriptorError::UnknownHydrogenCount(_))
//! ));
//!
//! ethanol.perceive()?;
//! assert_eq!(molecular_formula(&ethanol)?.to_string(), "C2H6O");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod data;
mod error;
mod formula;
mod mass;

pub use crate::algorithms::{
    canonical_atom_ranking, rotatable_bonds, CanonicalAtomRanking, RotatableBondOptions,
    RotatableBondSet,
};
pub use error::MolecularDescriptorError;
use formula::visit_constituents;
pub use formula::{molecular_formula, MolecularFormula};
pub(crate) use mass::mass_difference_reference;
pub use mass::{atomic_mass, average_mass, monoisotopic_mass};

#[cfg(test)]
mod tests;
