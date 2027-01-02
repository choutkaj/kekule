//! Read-only small-molecule descriptors: formula and masses, atomic masses,
//! canonical atom ranking, rotatable bonds, polar surface area, Crippen logP
//! and molar refractivity, and hydrogen-bond donor and acceptor counts.
//! Mass-weighted geometry, which needs coordinates, is
//! [`structure::measure`](crate::structure::measure)'s.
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
//! The medicinal-chemistry descriptors follow their published definitions,
//! as RDKit implements them: [`polar_surface_area`] is Ertl, Rohde and
//! Selzer's TPSA, [`crippen_log_p`] and [`crippen_molar_refractivity`] are
//! Wildman and Crippen's atom contributions, and [`hydrogen_bond_donors`]
//! and [`hydrogen_bond_acceptors`] are the substructure counts, with
//! Lipinski's own [`nitrogen_oxygen_count`] and
//! [`nitrogen_oxygen_hydrogens`] beside them.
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

mod crippen;
mod data;
mod error;
mod formula;
mod hydrogen_bonds;
mod input;
mod mass;
mod polar_surface;

mod canonical;
mod rotatable_bonds;

#[doc(hidden)]
pub use canonical::dense_ranks;
#[doc(hidden)]
pub use canonical::refine_infallibly;
pub use canonical::{canonical_atom_ranking, CanonicalAtomRanking};
pub(crate) use canonical::{canonical_labels, LabelStereo, LabelingGraph};
pub use crippen::{
    crippen_descriptors, crippen_log_p, crippen_molar_refractivity, CrippenContribution,
    CrippenDescriptors,
};
pub use data::most_abundant_isotope;
use formula::visit_constituents;
pub use formula::{molecular_formula, MolecularFormula};
pub use hydrogen_bonds::{
    hydrogen_bond_acceptors, hydrogen_bond_donors, nitrogen_oxygen_count, nitrogen_oxygen_hydrogens,
};
pub use input::DescriptorInput;
pub(crate) use mass::atom_masses;
pub use mass::{atomic_mass, average_mass, monoisotopic_mass};
pub use polar_surface::{polar_surface_area, polar_surface_area_with, PolarSurfaceOptions};
pub use rotatable_bonds::{
    rotatable_bonds, rotatable_bonds_with, RotatableBondOptions, RotatableBondSet,
};

#[cfg(test)]
mod tests;

#[cfg(doc)]
use kekule_core::topology::{Molecule, Topology};
