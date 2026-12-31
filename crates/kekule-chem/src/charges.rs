//! Partial charges of a topology's atoms, and the models that assign them.
//!
//! [`PartialCharges`] holds one charge per atom of one shared topology, in
//! atom order, with one [`ChargeOrigin`] per molecule naming the model that
//! charged it. Every charge is finite, in elementary charges, and each
//! molecule's charges sum to its formal charge within
//! [`CHARGE_SUM_TOLERANCE`]. Charges are never rescaled to meet this; a
//! model that misses it fails with a [`ChemistryError`](crate::diagnostics::ChemistryError) of kind
//! [`ChargeSum`](crate::diagnostics::ChemistryErrorKind::ChargeSum).
//!
//! A [`ChargeModel`] charges one [`Molecule`](kekule_core::topology::Molecule);
//! [`assign`] runs it once per unique molecule of a topology and checks the
//! result. The models are [`FormalCharges`] (each atom's formal charge),
//! [`Gasteiger`] (Gasteiger–Marsili orbital electronegativity equalization
//! as RDKit implements it, for 15 mostly main-group elements) and
//! [`EeqGraph`] (graph-only electronegativity equilibration, hydrogen to
//! lawrencium). All three read only the molecular graph, so a molecule's
//! conformers share their charges. Companion crates implement the trait for
//! theirs, such as the NAGL models of `kekule-nagl`.
//!
//! ```
//! use kekule::charges::{self, Gasteiger};
//!
//! let mut ethanol = kekule::smiles::read("CCO", &Default::default())?.topology;
//! let perception = kekule::perception::Perception::of(&ethanol)?;
//! kekule::hydrogens::add_hydrogens(&mut ethanol, &perception, Default::default())?;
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
//! a perceived topology ([`Perceived`](crate::perception::Perceived)), accepts implicit hydrogens, and
//! returns their charges beside the atoms', for united-atom callers.

mod eeq_graph;
mod error;
mod formal;
mod gasteiger;
mod model;
mod partial;

pub use eeq_graph::EeqGraph;
pub(crate) use error::unparameterized_message;
pub use formal::FormalCharges;
pub use gasteiger::{gasteiger_charges, Gasteiger, GasteigerCharges, GasteigerOptions};
pub use model::{ChargeDetail, ChargeModel, ChargeModelName, ChargeOrigin, MoleculeCharges};
pub use partial::{assign, assign_molecule, PartialCharges, CHARGE_SUM_TOLERANCE};

#[cfg(test)]
mod tests;
