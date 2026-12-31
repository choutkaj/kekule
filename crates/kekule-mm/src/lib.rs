#![forbid(unsafe_code)]
// SPEC "Panics": an internal invariant is an `expect` naming it, never an
// `unwrap`. Tests may unwrap (`clippy.toml`).
#![warn(clippy::unwrap_used)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![warn(rustdoc::broken_intra_doc_links)]

//! Molecular-mechanics systems of topology-bound Kekule structures, the UFF
//! and OpenFF force fields that build them, and their energies and gradients.
//!
//! An [`MmSystem`] is a validated, immutable description of the classical
//! terms of one topology snapshot: harmonic bonds and angles, cosine-expansion
//! angles, periodic proper and improper torsions, inversions, Lennard-Jones
//! and Coulomb nonbonded interactions with excluded and scaled pairs,
//! distance constraints, and atomic masses. It knows no force-field rules:
//! a force field's parameters lower to it, as
//! [`openff::ParameterizedTopology::to_mm_system`] and
//! [`uff::UffParameters::to_mm_system`] do, and exporters read it. Atoms are dense
//! [`AtomIndex`](kekule_core::topology::AtomIndex)es. Single
//! values are typed scalars ([`kekule::units::Length`](kekule_core::units::Length), [`kekule::units::Angle`](kekule_core::units::Angle),
//! [`kekule::units::MolarEnergy`](kekule_core::units::MolarEnergy)); force constants and per-atom arrays are
//! raw `f64` in the fixed units their documentation states: nm, kJ/mol,
//! radians, elementary charges and daltons.
//!
//! [`MmPotential`] prepares a system once and evaluates it as a
//! [`kekule_potentials::Potential`], so it minimizes with
//! [`kekule_potentials::minimize()`] and adds to other potentials with
//! [`kekule_potentials::Sum`].
//!
//! # Force fields
//!
//! - [`uff`] types atoms and assigns Universal Force Field parameters, as
//!   RDKit does, from the graph and coordinates alone.
//! - [`openff`] compiles SMIRNOFF force fields, the bundled OpenFF Rosemary
//!   among them, and assigns their parameters, with partial charges from
//!   library rules, any [`ChargeModel`](kekule_chem::charges::ChargeModel), or
//!   the caller.
//!
//! Both prepare private copies of their molecules with
//! [`kekule::perception::prepare`](kekule_chem::perception::prepare) and never change the input topology.
//!
//! # Hamiltonian and components
//!
//! - Nonperiodic evaluation, in vacuum unless a [`Dielectric`] is set. By
//!   default every pair of atoms that is not excluded is evaluated, in time
//!   that grows with the square of their number; with a [`VdwCutoff`] and a
//!   [`CoulombCutoff`] it grows with their number ([the
//!   cost](MmPotential#cost)). Views with a periodic cell are rejected with
//!   [`EvaluationErrorKind::UnsupportedPeriodicCell`](kekule_potentials::EvaluationErrorKind::UnsupportedPeriodicCell).
//! - The energy decomposes into
//!   [`names::components::BONDS`](kekule_potentials::names::components::BONDS),
//!   `ANGLES` (harmonic and cosine angles), `PROPER_TORSIONS`,
//!   `IMPROPER_TORSIONS` (periodic impropers and inversions),
//!   `VAN_DER_WAALS`, and, only for a system with charges,
//!   `ELECTROSTATICS`.
//! - Lennard-Jones 12-6 with sigma combined by [`SigmaMixing`] and epsilon
//!   geometrically, and Coulomb with fixed charges, each optionally with a
//!   cutoff. Both are scaled for [`ScaledPair`]s and absent for exclusions.
//! - Distance constraints and masses are carried for dynamics engines and
//!   exporters; evaluation ignores them, so every bond term, including those
//!   of constrained bonds, contributes to the energy and gradient.
//! - The collapse penalty of periodic [`CosineAngleForm`]s and
//!   [`VdwCutoff::SigmaMultiple`] make the energy discontinuous at that angle
//!   and distance. Elsewhere, and across the other cutoffs, the energy and
//!   its gradient are continuous, and gradients are exact.
//!
//! # Singular geometries
//!
//! Evaluation follows the singular-geometry policy of `kekule-potentials`:
//! gradients are exact and never capped, and coordinates are rejected with
//! [`EvaluationErrorKind::InvalidGeometry`](kekule_potentials::EvaluationErrorKind::InvalidGeometry)
//! only where a requested quantity is undefined. For these terms, that is:
//! nonbonded atoms closer than `1e-12` nm; a zero-length angle arm (or one
//! whose squared length underflows); a torsion with a nonzero amplitude and
//! an axis shorter than `1e-12` nm or outer atoms whose perpendicular
//! distances from the axis multiply to less than `1e-18` nm^2; an inversion
//! whose out-of-plane bond is shorter than `1e-12` nm or whose in-plane bonds
//! have a cross product below `1e-18` nm^2; and, when a gradient is
//! requested, a bond shorter than `1e-12` nm, an exactly linear harmonic
//! angle away from its equilibrium value, a periodic cosine angle closed to
//! zero, or an inversion whose bond is exactly perpendicular to its plane.
//! [`Potential::energy`](kekule_potentials::Potential::energy) accepts the
//! last four, whose energies are defined.
//!
//! # Example
//!
//! A stretched hydrogen molecule built by hand has only a bond energy.
//!
//! ```
//! use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
//! use kekule::topology::AtomIndex;
//! use kekule::units::Length;
//! use kekule_mm::{HarmonicBond, MmPotential, MmSystem};
//! use kekule_potentials::names::components;
//! use kekule_potentials::Potential;
//!
//! let topology = smiles::read("[H][H]", &Default::default())?.topology;
//! let points = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.1, 0.0, 0.0)];
//! let structure = Structure::new(topology, Positions::from_nm(points)?)?;
//!
//! let atoms = [AtomIndex::new(0), AtomIndex::new(1)];
//! let bond = HarmonicBond::new(
//!     atoms,
//!     2.0e5,
//!     Length::from_nm(0.074),
//! )?;
//! let system = MmSystem::builder(structure.shared_topology())
//!     .with_bonds(vec![bond])
//!     .build()?;
//! let potential = MmPotential::new(system);
//!
//! let energy = potential.energy(structure.as_structure_view())?;
//! let expected = 0.5 * 2.0e5 * (0.1_f64 - 0.074).powi(2);
//! assert!((energy.total().as_kj_per_mol() - expected).abs() < 1e-9);
//! assert_eq!(potential.component_names().len(), 5); // no charges, no electrostatics
//! assert_eq!(energy.component(components::VAN_DER_WAALS).unwrap().as_kj_per_mol(), 0.0);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub mod openff;
pub mod uff;

mod error;
mod kernels;
mod nonbonded;
mod potential;
mod system;
mod terms;

pub use error::{
    ForceFieldError, ForceFieldErrorKind, MmParameter, MmSystemError, MmSystemErrorKind,
};
pub use nonbonded::{CoulombCutoff, Dielectric, ScaledPair, SigmaMixing, VdwCutoff};
pub use potential::MmPotential;
pub use system::{MmSystem, MmSystemBuilder};
pub use terms::{
    CosineAngle, CosineAngleForm, DistanceConstraint, FourierTerm, HarmonicAngle, HarmonicBond,
    Inversion, PeriodicTorsion,
};
