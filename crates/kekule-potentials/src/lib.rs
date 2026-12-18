#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![warn(rustdoc::broken_intra_doc_links)]

//! Energies, gradients, and geometry optimization for topology-bound Kekule
//! structures.
//!
//! The crate separates three layers:
//!
//! - [`Potential`] is the evaluation contract. It promises an energy and a
//!   Cartesian gradient for any [`kekule::structure::StructureView`] sharing one
//!   topology layout, including snapshots perceived after preparation, and
//!   assumes nothing about how the energy is built. Energies decompose into
//!   components named by open [`ComponentKey`]s, so a potential outside this
//!   crate, such as an implicit solvent model, names its own; [`Sum`] adds
//!   potentials of one topology, and a caller-owned [`Workspace`] keeps
//!   buffers alive across repeated evaluations through
//!   [`Potential::evaluate_into`]. [`Potential::capabilities`] states what a
//!   potential supports.
//! - Backends prepare a potential from explicit parameters. The default
//!   `openff` feature provides `openff::OpenFfPotential`, which evaluates a
//!   `kekule_openff::ParameterizedTopology`, and the default `uff` feature
//!   provides `uff::UffPotential`, which evaluates a
//!   `kekule_uff::UffParameters`. Classical backends share private
//!   functional-form kernels that follow the singular-geometry policy below.
//! - [`minimize()`] optimizes coordinates under any potential, and
//!   [`minimize_scoped`] moves only selected atoms, optionally with position
//!   restraints, while the others stay fixed.
//!
//! Preparation is explicit: nothing here parameterizes, perceives, adds
//! hydrogens, or otherwise changes chemistry. All values use Kekule's canonical
//! units: nm, kJ/mol, kJ/mol/nm, radians, and elementary charges.
//!
//! # Singular-geometry policy
//!
//! Gradients are exact derivatives of the evaluated energy and are never capped,
//! so near-singular coordinates produce large but finite gradients. Coordinates
//! are rejected with [`EvaluationError::InvalidGeometry`] only when a requested
//! quantity is mathematically undefined: nonbonded atoms closer than `1e-12` nm;
//! a zero-length angle arm (or one whose squared length underflows); a torsion
//! with a nonzero amplitude and an axis shorter than `1e-12` nm or outer atoms
//! whose perpendicular distances from the axis multiply to less than `1e-18`
//! nm^2; a UFF inversion whose out-of-plane bond is shorter than `1e-12` nm or
//! whose in-plane bonds have a cross product below `1e-18` nm^2; and, when a
//! gradient is requested, a bond shorter than `1e-12` nm, an exactly linear
//! angle away from its equilibrium value, or a UFF inversion whose bond is
//! exactly perpendicular to its plane.
//! [`Potential::energy`] accepts the last three, whose energies are defined.
//!
//! # Typical workflow
//!
//! The Rosemary preset needs the bundled Ash charge model of the default `ash`
//! feature.
//!
//! ```no_run
//! # #[cfg(feature = "ash")]
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use kekule::structure::Structure;
//! use kekule_openff::{ForceField, NaglModel};
//! use kekule_potentials::{minimize, openff::OpenFfPotential, MinimizeOptions, Potential};
//!
//! # fn explicit_hydrogen_structure() -> Structure { unimplemented!() }
//! let structure = explicit_hydrogen_structure();
//! let nagl = NaglModel::ash()?;
//! let parameters = ForceField::rosemary()?.parameterize(structure.shared_topology(), &nagl)?;
//! let potential = OpenFfPotential::new(&parameters)?;
//!
//! let energy = potential.energy(structure.as_structure_view())?;
//! println!("single point: {}", energy.total().into_value());
//!
//! let result = minimize(&potential, structure.as_structure_view(), &MinimizeOptions::default())?;
//! let minimized = result.to_structure(structure.as_structure_view())?;
//! # let _ = minimized;
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "ash"))]
//! # fn main() {}
//! ```

mod key;
mod minimize;
// Molecular-mechanics kernels serve the OpenFF and UFF potentials.
#[cfg(any(feature = "openff", feature = "uff"))]
mod mm;
mod potential;
mod sum;
mod workspace;

#[cfg(feature = "openff")]
#[cfg_attr(docsrs, doc(cfg(feature = "openff")))]
pub mod openff;

#[cfg(feature = "uff")]
#[cfg_attr(docsrs, doc(cfg(feature = "uff")))]
pub mod uff;

pub use key::{ComponentKey, KeyError, TermKey, MAX_KEY_LEN};
pub use minimize::{
    minimize, minimize_scoped, minimize_scoped_with, minimize_with, Minimization,
    MinimizationError, MinimizationScope, MinimizationStatus, MinimizationStep, MinimizeOption,
    MinimizeOptions, NumericalFailure, PositionRestraint, RestraintProblem,
};
pub use potential::{
    Capabilities, ComponentEvaluation, Energy, EnergyComponent, Evaluation, EvaluationError,
    Potential, SingularGeometry,
};
pub use sum::{Sum, SumBuilder, SumError};
pub use workspace::{PartWorkspaces, Workspace, WorkspaceParts};
