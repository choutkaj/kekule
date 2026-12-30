//! Read-only small-molecule descriptors: formula and masses, atomic masses,
//! canonical atom ranking, and rotatable bonds.
//!
//! Descriptors never mutate or perceive the input; one that needs perception
//! it cannot reuse computes it on a temporary copy. Formula and masses count
//! every hydrogen: graph hydrogens, fixed counts, and inferred counts, which
//! need installed valence perception. They fail rather than omit an inferred
//! count that is not perceived.
//!
//! Average masses use CIAAW 2024 abridged standard atomic weights for
//! unlabeled atoms. Monoisotopic masses use the AME 2020 mass of the most
//! abundant natural isotope by CIAAW 2024 compositions. Isotope labels use
//! their AME 2020 mass in either. Both subtract the aggregate formal charge
//! times the CODATA 2022 electron mass. A missing standard weight or natural
//! isotope is an error; no mass number substitutes for it.
//!
//! # Example
//!
//! ```
//! use kekule::descriptors::{molecular_formula, MolecularDescriptorError};
//!
//! use kekule::perception::{Perceived, Perception};
//!
//! let ethanol = kekule::smiles::to_topology("CCO")?;
//! // SMILES leaves ethanol's hydrogens to inference.
//! let unperceived = Perception::empty(&ethanol);
//! assert!(matches!(
//!     molecular_formula(Perceived::new(&ethanol, &unperceived)?),
//!     Err(MolecularDescriptorError::UnknownHydrogenCount(_))
//! ));
//!
//! let perception = Perception::of(&ethanol)?;
//! assert_eq!(molecular_formula(Perceived::new(&ethanol, &perception)?)?.to_string(), "C2H6O");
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
pub(crate) use data::most_abundant_isotope;
pub use error::MolecularDescriptorError;
use formula::visit_constituents;
pub use formula::{molecular_formula, MolecularFormula};
pub use mass::{atomic_mass, average_mass, monoisotopic_mass};

#[cfg(test)]
mod tests;
