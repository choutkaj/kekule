//! Rigid alignment and RMSD through selections or explicit atom correspondence.
//!
//! Atoms are paired by [`FitAtoms`]: an [`AtomSelection`] pairs each selected
//! atom with itself (both sides share one topology layout), an
//! [`AtomCorrespondence`] pairs atoms of independent topologies (given
//! explicitly, by dense order, by hierarchy labels with
//! [`AtomCorrespondence::from_labels`], or by aligned chain sequences with
//! [`AtomCorrespondence::from_sequence`]), and a
//! [`SymmetricSelection`] pairs a selection under every permutation of
//! symmetry-equivalent atoms, keeping the smallest RMSD. Every operation
//! accepts any of them through `impl Into<FitAtoms>`.
//!
//! - [`fit`] fits one view onto another with the Kabsch algorithm and returns
//!   the moving-to-reference transform and post-fit RMSD.
//! - [`fit_pruned`] fits, leaves out the pairs beyond a cutoff, and fits
//!   again until none is, as superposing two related proteins needs.
//! - [`superpose`] fits a [`StructureSet`](crate::structure::StructureSet) or
//!   a [`FrameBuffer`](crate::traj::FrameBuffer) onto a reference and moves it
//!   in place.
//!
//! RMSD is one family over a scope ([`RmsdScope`]):
//!
//! | Measure | Function |
//! | --- | --- |
//! | As stored, without fitting | [`rmsd`] |
//! | After fitting the same pairs | [`fitted_rmsd`] |
//! | Over one set of pairs after fitting another | [`aligned_rmsd`] |
//!
//! | Scope | Gives |
//! | --- | --- |
//! | [`Pair`]: two views | one value |
//! | [`Geometries`]: listed geometries of any [`StructureSetRead`](crate::structure::StructureSetRead) against an [`AlignmentReference`] | one value per geometry |
//! | [`AllPairs`](crate::clustering::AllPairs): every pair of listed geometries | a [`DistanceMatrix`](crate::clustering::DistanceMatrix) |
//!
//! Each has a `_with` form that runs under a [`Run`](crate::parallel::Run).
//! Every function takes its options, [`AlignmentOptions`] or
//! [`AlignedRmsdOptions`], as a parameter. The returned transform maps moving coordinates into reference
//! coordinates:
//!
//! ```text
//! aligned = result.transform().transform_point(canonical_moving)
//! ```
//!
//! Alignment never images periodic coordinates. The default fit uses stored
//! Cartesian coordinates, including when a cell is present; use
//! [`PeriodicPolicy::RejectPeriodic`] to reject periodic inputs.
//!
//! # Examples
//!
//! ```
//! use kekule::alignment::fit;
//! use kekule::math::Point3;
//! use kekule::smiles;
//! use kekule::structure::{Structure, Positions};
//! use kekule::topology::AtomSelection;
//! use kekule::units::{Quantity, ANGSTROM};
//!
//! let topology = smiles::to_topology("CCC")?;
//! let moving_points = [
//!     Point3::new(0.0, 0.0, 0.0),
//!     Point3::new(1.0, 0.0, 0.0),
//!     Point3::new(0.0, 1.0, 0.0),
//! ];
//! let reference_points = moving_points.map(|point| Point3::new(
//!     point.x + 2.0,
//!     point.y - 1.0,
//!     point.z + 0.5,
//! ));
//! let moving = Structure::new(
//!     topology.clone(),
//!     Positions::new(Quantity::new(moving_points, ANGSTROM))?,
//! )?;
//! let reference = Structure::new(
//!     topology.clone(),
//!     Positions::new(Quantity::new(reference_points, ANGSTROM))?,
//! )?;
//! let selection = AtomSelection::all(topology.clone());
//!
//! let result = fit(
//!     moving.as_structure_view(),
//!     reference.as_structure_view(),
//!     &selection,
//!     Default::default(),
//! )?;
//! let canonical_moving = moving.positions().get(1).expect("atom 1").into_value();
//! let canonical_reference = reference.positions().get(1).expect("atom 1").into_value();
//! let aligned = result.transform().transform_point(canonical_moving);
//! assert!((aligned.x - canonical_reference.x).abs() < 1.0e-12);
//! assert!(result.rmsd().into_value() < 1.0e-12);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod collection;
mod correspondence;
mod pruning;
mod rigid;
mod rmsf;
mod scope;
mod symmetry;

#[cfg(test)]
mod tests;

pub use collection::{AlignedRmsdOptions, AlignmentReference, SuperpositionReport};
pub use correspondence::{
    AmbiguousLabel, AtomCorrespondence, AtomLabel, CorrespondenceSide, LabelCorrespondence,
    LabelScheme, SequenceCorrespondence,
};
pub use pruning::{fit_pruned, PrunedAlignment, PruningOptions};
pub(crate) use rigid::{
    best_kabsch, best_measure, check_fit_count, check_measurement_count, Coordinates,
    NormalizedWeights, Pairs,
};
pub use rigid::{
    fit, AlignmentError, AlignmentGeometry, AlignmentOptions, FitAtoms, PeriodicPolicy,
    RigidAlignment, Weighting,
};
pub use rmsf::{RmsfAccumulator, RmsfResult};
pub(crate) use scope::sealed;
pub use scope::{
    aligned_rmsd, aligned_rmsd_with, fitted_rmsd, fitted_rmsd_with, rmsd, rmsd_with, superpose,
    Geometries, Pair, RmsdScope, Superpose,
};
pub use symmetry::{SymmetricSelection, SymmetryLimits};

#[cfg(doc)]
use crate::topology::AtomSelection;
