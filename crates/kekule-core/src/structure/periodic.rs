//! Making molecules whole, imaging them around anchors, imaging them onto a
//! reference, and unwrapping them through time, over periodic cells.
//!
//! These operations change positions only, in place. The shared topology, cells,
//! velocities, forces, times, steps, and all properties are retained.
//! Set functions publish only after every geometry succeeds; clone the set first
//! to keep the original. Every processed geometry must have a periodic cell.
//!
//! Molecules and bonds come from the authoritative topology. No bonds are guessed
//! from distances or hierarchy. Orthorhombic, triclinic, rotated, and partially
//! periodic cells are supported. Molecular reconstruction uses shortest Cartesian
//! bond images, and molecular image ties are resolved deterministically. The
//! exact nearest-image search permits up to one million candidates per
//! displacement and fails explicitly for cells requiring more; it never
//! substitutes an approximate image silently.
//!
//! Set functions operate on a [`StructureSet`], whose geometries they call
//! frames. [`make_structure_whole`], [`image_structure`], and
//! [`image_structure_onto`] apply the same operations to one [`Structure`],
//! and [`MoleculeImager`] to one [`Geometry`] at a time, such as a streamed
//! frame. All of them share one plan and fail with a
//! [`GeometryError`](crate::diagnostics::GeometryError).
//!
//! [`unwrap_frames`] unwraps a set through time and [`FrameUnwrapper`] one
//! geometry at a time. They read the set order, or the caller's frame
//! indices, as frame order, and keep each atom's image continuous from one
//! frame to the next. Make molecules whole before unwrapping them.
//!
//! # Examples
//!
//! An ethane C–C bond split across a 1 nm periodic boundary is made whole:
//!
//! ```
//! use std::sync::Arc;
//!
//! use kekule::math::{PeriodicCell, Point3, Vector3};
//! use kekule::structure::{periodic, Positions, Geometry, StructureSet};
//! use kekule::smiles;
//!
//! let topology = Arc::new(smiles::read("CC")?);
//! let lengths = Vector3::new(1.0, 1.0, 1.0);
//! let cell = PeriodicCell::orthorhombic(lengths, [true; 3])?;
//! let points = vec![Point3::new(0.125, 0.0, 0.0), Point3::new(0.875, 0.0, 0.0)];
//! let positions = Positions::from_nm(points)?;
//! let frame = Geometry::new(positions).with_cell(cell);
//! let mut trajectory = StructureSet::from_geometries(topology, [frame])?;
//!
//! periodic::make_molecules_whole(&mut trajectory)?;
//! let frame = trajectory.get(0).unwrap();
//! let moved = frame.positions().get(1).unwrap();
//! assert_eq!(moved, Point3::new(-0.125, 0.0, 0.0));
//! let anchor = frame.positions().get(0).unwrap();
//! assert_eq!(anchor, Point3::new(0.125, 0.0, 0.0));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod imaging;
mod plan;
mod unwrapping;

pub use imaging::{
    image_molecules, image_onto, image_structure, image_structure_onto, make_molecules_whole,
    make_structure_whole, MoleculeImager,
};
pub use unwrapping::{unwrap_frames, FrameUnwrapper};

#[cfg(doc)]
use crate::structure::{Geometry, Structure, StructureSet};
