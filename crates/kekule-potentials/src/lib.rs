#![forbid(unsafe_code)]
// SPEC "Panics": an internal invariant is an `expect` naming it, never an
// `unwrap`. Tests may unwrap (`clippy.toml`).
#![warn(clippy::unwrap_used)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![warn(rustdoc::broken_intra_doc_links)]

//! Energies, gradients, and geometry optimization for topology-bound Kekule
//! structures.
//!
//! The crate separates three layers:
//!
//! - [`Potential`] is the evaluation contract. It promises an energy and a
//!   Cartesian gradient for any [`kekule::structure::StructureView`](kekule_core::structure::StructureView) sharing one
//!   topology layout, including snapshots perceived after preparation, and
//!   assumes nothing about how the energy is built. Energies decompose into
//!   components named by `&'static str` names each potential defines, so a
//!   potential outside this crate, such as an implicit solvent model, names
//!   its own; the shared ones are in [`names`]. [`Sum`] adds
//!   potentials of one topology, and a caller-owned [`Workspace`] keeps
//!   buffers alive across repeated evaluations through
//!   [`Potential::evaluate_into`]. An implementor writes one method,
//!   [`Potential::compute`]; the entry points check the structure with
//!   [`check_structure`] before it runs.
//! - Potentials live where their models do. `kekule-mm` evaluates
//!   classical molecular-mechanics systems, which its UFF and OpenFF
//!   parameterizations lower to; another crate, such as the implicit solvent
//!   models of `kekule-solvation`, implements [`Potential`] directly.
//! - [`minimize()`] optimizes coordinates under any potential. Its options
//!   may hold a [`MinimizationScope`], which moves only selected atoms,
//!   optionally with position restraints, while the others stay fixed.
//!
//! Nothing here parameterizes, perceives, adds hydrogens, or otherwise changes
//! chemistry. Energies are [`kekule::units::MolarEnergy`](kekule_core::units::MolarEnergy) values, lengths
//! [`kekule::units::Length`](kekule_core::units::Length), and gradients raw vectors in kJ/(mol nm).
//!
//! # Singular-geometry policy
//!
//! Every potential keeps this policy. Gradients are exact derivatives of the
//! evaluated energy and are never capped, so near-singular coordinates
//! produce large but finite gradients. Coordinates are rejected with
//! [`EvaluationErrorKind::InvalidGeometry`], naming the term and its atoms, only
//! when a requested quantity is mathematically undefined, such as the
//! direction between two coincident atoms. Coordinates at which only the
//! gradient is undefined fail [`Potential::evaluate`] but not
//! [`Potential::energy`]. Each potential documents its singular geometries.
//!
//! # Typical workflow
//!
//! A potential evaluates and minimizes any structure view of its topology.
//! Here the potential is a harmonic tether of every atom to the origin;
//! `kekule_mm::MmPotential` is used the same way.
//!
//! ```
//! use std::sync::Arc;
//!
//! use kekule::{math::{Point3, Vector3}, smiles, structure::{Positions, Structure, StructureView}};
//! use kekule::topology::Topology;
//! use kekule::units::MolarEnergy;
//! use kekule_potentials::{
//!     minimize, Energy, EvaluationError, MinimizationStatus, MinimizeOptions, Potential,
//!     Workspace,
//! };
//!
//! /// `1/2 |x|^2` kJ/mol per atom, with `x` in nm.
//! struct Tether(Arc<Topology>);
//!
//! impl Potential for Tether {
//!     fn topology(&self) -> &Topology {
//!         &self.0
//!     }
//!
//!     fn compute(
//!         &self,
//!         structure: StructureView<'_>,
//!         workspace: &mut Workspace,
//!     ) -> Result<Energy, EvaluationError> {
//!         let points = structure.positions().values();
//!         let energy = points.iter().map(|p| 0.5 * (p.x * p.x + p.y * p.y + p.z * p.z)).sum();
//!         for (g, p) in workspace.begin(points.len()).iter_mut().zip(points) {
//!             *g = Vector3::new(p.x, p.y, p.z);
//!         }
//!         Energy::new(MolarEnergy::from_kj_per_mol(energy))
//!     }
//! }
//!
//! let topology = smiles::read("[H][H]", &Default::default())?.topology;
//! let points = vec![Point3::new(0.3, 0.0, 0.0), Point3::new(0.0, 0.4, 0.0)];
//! let structure = Structure::new(topology, Positions::from_nm(points)?)?;
//! let potential = Tether(structure.shared_topology());
//!
//! let energy = potential.energy(structure.as_structure_view())?;
//! assert!((energy.total().as_kj_per_mol() - 0.125).abs() < 1e-12);
//!
//! let result = minimize(&potential, structure.as_structure_view(), &MinimizeOptions::default())?;
//! assert_eq!(result.status, MinimizationStatus::Converged);
//! let minimized = result.to_structure(structure.as_structure_view())?;
//! # let _ = minimized;
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod error;
mod minimize;
pub mod names;
mod potential;
mod sum;
mod workspace;

pub use error::{PotentialError, PotentialErrorKind};
pub use minimize::{
    minimize, Minimization, MinimizationError, MinimizationErrorKind, MinimizationObserver,
    MinimizationScope, MinimizationStatus, MinimizationStep, MinimizeOption, MinimizeOptions,
    NumericalFailure, PositionRestraint, RestraintProblem,
};
pub use potential::{
    check_structure, ComponentEvaluation, Energy, EnergyComponent, Evaluation, EvaluationError,
    EvaluationErrorKind, Potential, SingularGeometry,
};
pub use sum::{Sum, SumBuilder};
pub use workspace::{PartWorkspaces, Workspace, WorkspaceParts};
