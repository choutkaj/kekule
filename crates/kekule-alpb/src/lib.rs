//! Implicit water for Kekule: the ALPB solvation model with parameters for
//! fixed partial charges.
//!
//! [`AlpbPotential`] gives the free energy of solvation in water of a solute
//! at fixed coordinates, and its gradient, as a
//! [`kekule_potentials::Potential`]. Add it to a vacuum force field with
//! [`kekule_potentials::Sum`] to minimize a molecule in implicit water.
//!
//! ```
//! use kekule::charges::{assign, Gasteiger};
//! use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
//! use kekule::units::{Quantity, NANOMETER};
//! use kekule_alpb::{AlpbParameters, AlpbPotential};
//! use kekule_potentials::Potential;
//!
//! let topology = smiles::to_topology("[H]O[H]")?;
//! let points = vec![
//!     Point3::new(0.0757, 0.0586, 0.0),
//!     Point3::new(0.0, 0.0, 0.0),
//!     Point3::new(-0.0757, 0.0586, 0.0),
//! ];
//! let positions = Positions::new(Quantity::new(points, NANOMETER))?;
//! let structure = Structure::new(topology.clone(), positions)?;
//!
//! let charges = assign(&Gasteiger::default(), topology)?;
//! let parameters = AlpbParameters::for_charges(&charges)?;
//! let water = AlpbPotential::new(&charges, &parameters, Default::default())?;
//! let energy = water.energy(structure.as_structure_view())?;
//! assert!(energy.total().into_value() < 0.0); // kJ/mol
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # The model
//!
//! The energy is a sum of five components, each named by a constant of
//! [`AlpbPotential`]: the generalized Born energy of the charges, with the
//! Born radii of Onufriev, Bashford and Case and the P16 kernel of Lange and
//! Herbert; the analytical linearized Poisson–Boltzmann (ALPB) correction for
//! the solute's shape and net charge; a surface tension and a hydrogen-bond
//! term on a smooth solvent-accessible surface; and a constant. xTB uses this
//! form for water (Ehlert et al., J. Chem. Theory Comput. 2021, 17, 4250).
//! `MODEL.md` in the crate gives the equations, the rules for atom types, the
//! parameter file format and the accuracy of the shipped sets.
//!
//! # Charges and parameters
//!
//! A parameter set belongs to one model of partial charges, because the same
//! molecule has quite different charges in different models. Two sets ship
//! with the crate:
//!
//! | Set | Charge model |
//! | --- | --- |
//! | [`AlpbParameters::ash`] | OpenFF's Ash NAGL model, `kekule_nagl::NaglModel::ash()` |
//! | [`AlpbParameters::gasteiger`] | [`kekule::charges::Gasteiger`] with its default options |
//!
//! [`AlpbParameters::for_charges`] picks the set for given charges.
//! [`AlpbPotential::new`] checks that charges and parameters match;
//! [`AlpbOptions::with_any_charge_model`] turns the check off. For another
//! charge model, fit a set and read it with [`AlpbParameters::from_json`].
//!
//! # Limits
//!
//! - The solvent is water. The shipped sets cover H, C, N, O, F, P, S, Cl, Br
//!   and I, in neutral molecules and ions.
//! - Every hydrogen must be an atom. Formal charges and bonds are read as
//!   they are drawn; protonation states are never changed.
//! - All molecules of a topology form one solute. The constant is added once,
//!   so it cancels between conformations, but not between a complex and its
//!   separate parts.
//! - Periodic cells are not supported. No pair is cut off, so the cost grows
//!   with the square of the number of atoms.
//! - Energies and gradients are continuous; second derivatives are not. The
//!   surface is sampled on a grid of fixed orientation, so the energy changes
//!   slightly when a molecule rotates.
#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![warn(rustdoc::broken_intra_doc_links)]

mod error;
mod kernels;
mod model;
mod parameters;
mod potential;
mod typing;

pub use error::{AlpbError, AlpbParametersError};
pub use parameters::AlpbParameters;
pub use potential::{AlpbOptions, AlpbPotential};
