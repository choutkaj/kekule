//! Partial charges of a topology's atoms, and the models that assign them.
//!
//! [`PartialCharges`] holds one charge per atom of one shared topology, in
//! atom order, with one [`ChargeOrigin`] per molecule saying which model
//! charged it. Every value is checked when it is made: one finite charge per
//! atom, in elementary charges, whose sum over each molecule is that
//! molecule's formal charge within [`CHARGE_SUM_TOLERANCE`]. Kekule never
//! rescales charges to meet the check; a model whose charges miss it fails
//! with [`ChargeError::Sum`].
//!
//! A [`ChargeModel`] charges one [`Molecule`](crate::topology::Molecule),
//! and [`assign`] runs one over a topology, once per unique molecule, and
//! checks its result. Kekule provides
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
//! let mut ethanol = kekule::smiles::to_topology("CCO")?;
//! ethanol.perceive()?;
//! ethanol.add_hydrogens(Default::default())?;
//!
//! let charges = charges::assign(&Gasteiger::default(), ethanol)?;
//! assert_eq!(charges.charges().len(), 9);
//! assert_eq!(charges.origins()[0].model().as_str(), "kekule.gasteiger");
//! let total: f64 = charges.charges().iter().sum();
//! assert!(total.abs() < 1e-12);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [`gasteiger_charges`] is the expert form of the Gasteiger model: it reads
//! a topology's installed perception, accepts implicit hydrogens, and
//! returns their charges beside the atoms', as a united-atom caller needs.

mod eeq_graph;
mod error;
mod formal;
mod gasteiger;
mod model;
mod partial;

pub use eeq_graph::EeqGraph;
pub use error::{ChargeError, ChargeModelError};
pub use formal::FormalCharges;
pub use gasteiger::{gasteiger_charges, Gasteiger, GasteigerCharges, GasteigerOptions};
pub use model::{ChargeDetail, ChargeModel, ChargeModelName, ChargeOrigin, MoleculeCharges};
pub use partial::{assign, assign_molecule, PartialCharges, CHARGE_SUM_TOLERANCE};

#[cfg(test)]
mod tests;
