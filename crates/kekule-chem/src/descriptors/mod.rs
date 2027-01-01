//! Read-only small-molecule descriptors: formula and masses, atomic masses,
//! canonical atom ranking, and rotatable bonds.
//!
//! The formula, masses, and rotatable bonds describe a whole topology or one
//! of its molecules ([`DescriptorInput`]): pass `&topology`, or a
//! [`Molecule`] such as a ligand from [`Topology::molecules`] with the
//! perception of its topology.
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
//! use kekule::descriptors::molecular_formula;
//! use kekule::diagnostics::ChemistryErrorKind;
//!
//! use kekule::perception::{Perception};
//!
//! let ethanol = kekule::smiles::read("CCO")?;
//! // SMILES leaves ethanol's hydrogens to inference.
//! let unperceived = Perception::empty(&ethanol);
//! let error = molecular_formula(&ethanol, &unperceived).unwrap_err();
//! assert!(matches!(error.kind(), ChemistryErrorKind::UnknownHydrogenCount(_)));
//!
//! let perception = Perception::perceive(&ethanol)?;
//! assert_eq!(molecular_formula(&ethanol, &perception)?.to_string(), "C2H6O");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod data;
mod error;
mod formula;
mod input;
mod mass;

mod canonical;
mod rotatable_bonds;

#[doc(hidden)]
pub use canonical::dense_ranks;
#[doc(hidden)]
pub use canonical::refine_infallibly;
pub use canonical::{canonical_atom_ranking, CanonicalAtomRanking};
pub(crate) use canonical::{canonical_labels, LabelStereo, LabelingGraph};
pub use data::most_abundant_isotope;
use formula::visit_constituents;
pub use formula::{molecular_formula, MolecularFormula};
pub use input::DescriptorInput;
pub use mass::{atomic_mass, average_mass, monoisotopic_mass};
pub use rotatable_bonds::{
    rotatable_bonds, rotatable_bonds_with, RotatableBondOptions, RotatableBondSet,
};

#[cfg(test)]
mod tests;

#[cfg(doc)]
use kekule_core::topology::{Molecule, Topology};
