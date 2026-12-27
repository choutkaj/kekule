//! Dependency-light three-dimensional vector and lattice mathematics, shared
//! by structure, analysis, trajectory, and modelling code.
//!
//! [`Point3`], [`Vector3`] and [`Matrix3`] are bare Cartesian values; wrap them
//! in a [`Quantity`](crate::units::Quantity) to give them a unit. [`RigidTransform`] is a validated
//! proper rotation plus translation, [`PeriodicCell`] a validated simulation
//! cell, and [`Lattice`] its prepared basis for fractional coordinates and
//! exact nearest-image searches. Cell and lattice outputs use
//! the canonical length unit (nm).
//!
//! The point kernels work in whatever length unit the points share:
//! [`angle`] and [`dihedral`] measure angles in radians, [`centroid`] and
//! [`weighted_centroid`] average points, [`principal_axes`] and [`fit_plane`]
//! describe their spread, and [`Matrix3::symmetric_eigen`] diagonalizes a
//! symmetric matrix. Kekule measures with these same kernels. An angle or
//! dihedral is missing only where a vector it needs has no direction.
//!
//! # Example
//!
//! ```
//! use kekule::math::{PeriodicCell, Lattice, Point3, Vector3};
//! use kekule::units::{Quantity, NANOMETER};
//!
//! let a = Point3::new(0.5, 0.0, 0.0);
//! let b = Point3::new(1.75, 0.0, 0.0);
//! assert_eq!(b - a, Vector3::new(1.25, 0.0, 0.0));
//!
//! let cell = PeriodicCell::orthorhombic(
//!     Quantity::new(Vector3::new(2.0, 2.0, 2.0), NANOMETER),
//!     [true; 3],
//! )?;
//! let lattice = Lattice::new(cell)?;
//! let (image, shift) = lattice.nearest_image(Quantity::new(b - a, NANOMETER))?;
//! assert_eq!(shift, [1, 0, 0]);
//! assert_eq!(image, Quantity::new(Vector3::new(-0.75, 0.0, 0.0), NANOMETER));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod cell;
mod disjoint_sets;
mod eigen;
mod grid;
mod periodic;
mod points;
mod transform;
mod vectors;

pub use cell::{CellParameters, PeriodicCell, PeriodicCellError};
pub(crate) use disjoint_sets::DisjointSets;
pub use eigen::SymmetricEigen;
pub(crate) use grid::{bounding_box, Cell, CellHasher, PointGrid};
pub use periodic::{Lattice, MAX_LATTICE_IMAGES};
pub use points::{
    angle, centroid, dihedral, fit_plane, principal_axes, weighted_centroid, Plane, PrincipalAxes,
};
pub use transform::{RigidTransform, RigidTransformError};
pub use vectors::{Matrix3, Point3, Vector3};

#[cfg(test)]
mod tests;
