//! Partial charges of a topology's atoms, and the models that assign them.
//!
//! [`PartialCharges`] holds one charge per atom of one shared topology, in
//! dense atom order, with one [`ChargeOrigin`] per molecule instance saying
//! which model charged it. Every value is checked when it is made: one
//! finite charge per atom, in elementary charges, whose sum over each
//! instance is that instance's formal charge within
//! [`CHARGE_SUM_TOLERANCE`]. Kekule never rescales charges to meet the
//! check; a model whose charges miss it fails with [`ChargeError::Sum`].
//!
//! A [`ChargeModel`] computes charges, and [`assign`] and
//! [`assign_for_structure`] run one and check its result. Kekule provides
//! three models: [`FormalCharges`], which gives every atom its formal charge;
//! [`Gasteiger`], the iterative equalization of orbital electronegativity of
//! Gasteiger and Marsili as RDKit implements it, for molecules of 15 mostly
//! main-group elements; and [`EeqGraph`], a graph-only electronegativity
//! equilibration, which covers hydrogen to lawrencium. All three need the
//! molecular graph only, so a molecule's conformers share their charges.
//! Companion crates implement the trait for theirs, such as the NAGL models
//! of `kekule-nagl`.
//!
//! ```
//! use kekule::charges::{self, Gasteiger};
//!
//! let mut ethanol = kekule::smiles::to_molecules("CCO")?.remove(0);
//! ethanol.perceive()?;
//! ethanol.add_hydrogens(Default::default())?;
//! let topology = kekule::topology::Topology::from_molecule(ethanol)?;
//!
//! let charges = charges::assign(&Gasteiger::default(), topology)?;
//! assert_eq!(charges.charges().value().len(), 9);
//! assert_eq!(charges.origins()[0].model().as_str(), "kekule.gasteiger");
//! let total: f64 = charges.charges().value().iter().sum();
//! assert!(total.abs() < 1e-12);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [`gasteiger_charges`] is the expert form of the Gasteiger model for one
//! molecule: it reads the molecule's installed perception, accepts implicit
//! hydrogens, and returns their charges beside the atoms', as a united-atom
//! caller needs.

mod eeq_graph;
mod error;
mod formal;
mod gasteiger;
mod model;
mod partial;

pub use eeq_graph::EeqGraph;
pub use error::{ChargeError, ChargeModelNameError, EeqGraphError, GasteigerError};
pub use formal::FormalCharges;
pub use gasteiger::{gasteiger_charges, Gasteiger, GasteigerCharges, GasteigerOptions};
pub use model::{
    ChargeDetail, ChargeModel, ChargeModelName, ChargeOrigin, ChargeSystem, ComputedCharges,
    DefinitionCharges,
};
pub use partial::{assign, assign_for_structure, PartialCharges, CHARGE_SUM_TOLERANCE};

#[cfg(test)]
mod tests;
