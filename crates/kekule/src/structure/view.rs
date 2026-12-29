use std::sync::Arc;

use crate::math::Point3;
use crate::topology::{AtomIndex, Topology};

use super::geometry_validation::is_bound;
use super::{Geometry, SetContext, Structure};

pub(crate) mod sealed {
    /// Restricts [`super::AsStructureView`] to Kekule's structure owners and views.
    pub trait Sealed {}
}

/// Anything that can be borrowed as a [`StructureView`] without copying: structures,
/// views, geometries, and trajectory frames.
///
/// Each implementor also has an inherent `as_structure_view` method, so the trait
/// only needs importing for generic code. This trait is sealed; other
/// structure-like types, such as a [`crate::traj::FrameBuffer`], are passed
/// through their own `as_structure_view()`.
pub trait AsStructureView: sealed::Sealed {
    /// Borrows the structure as a [`StructureView`] without copying.
    fn as_structure_view(&self) -> StructureView<'_>;
}

impl sealed::Sealed for Structure {}
impl sealed::Sealed for StructureView<'_> {}

impl AsStructureView for Structure {
    fn as_structure_view(&self) -> StructureView<'_> {
        Structure::as_structure_view(self)
    }
}

impl AsStructureView for StructureView<'_> {
    fn as_structure_view(&self) -> StructureView<'_> {
        *self
    }
}

impl<'a> From<&'a Structure> for StructureView<'a> {
    fn from(structure: &'a Structure) -> Self {
        structure.as_structure_view()
    }
}

/// What a [`StructureView`] borrows: a structure, or one geometry of a structure
/// set or trajectory frame source with what its source records about it.
///
/// Kernels that only need coordinates ignore it. Writers and reductions read
/// it so that a geometry's place and its set's properties and columns are written,
/// rejected, or deliberately omitted, never silently dropped.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum StructureKind<'a> {
    /// A [`Structure`], or a view materialized as one: a structure held on its
    /// own, with no set around it.
    Standalone,
    /// A geometry of a [`StructureSet`](super::StructureSet), a trajectory frame,
    /// or a frame buffer, with its [`SetContext`].
    InSet(SetContext<'a>),
}

/// A borrowed topology plus the [`Geometry`] bound to it: the common input
/// contract of coordinate-dependent kernels.
///
/// Structures, geometries, trajectory frames, and frame buffers all borrow as a
/// view, and [`Self::kind`] says whether it is a structure or a geometry.
/// Geometry state reads through `Deref` (`view.positions()`,
/// `view.velocities()`, ...), and [`Self::payload`] lends the geometry with
/// the view's full lifetime. Views preserve exact topology identity.
#[derive(Debug, Clone, Copy)]
pub struct StructureView<'a> {
    topology: &'a Arc<Topology>,
    geometry: &'a Geometry,
    kind: StructureKind<'a>,
}

impl std::ops::Deref for StructureView<'_> {
    type Target = Geometry;

    fn deref(&self) -> &Self::Target {
        self.geometry
    }
}

impl<'a> StructureView<'a> {
    /// Only owners that already enforce binding may use this.
    pub(crate) fn bound(
        topology: &'a Arc<Topology>,
        geometry: &'a Geometry,
        kind: StructureKind<'a>,
    ) -> Self {
        debug_assert!(is_bound(
            geometry.atom_count(),
            geometry.properties(),
            topology
        ));
        Self {
            topology,
            geometry,
            kind,
        }
    }

    /// Whether this view borrows a structure or a geometry, with the geometry's
    /// place.
    ///
    /// ```
    /// use kekule::{smiles, structure::{Structure, Positions, StructureKind}};
    /// let structure = Structure::new(smiles::to_topology("O")?, Positions::zeros(1))?;
    /// assert_eq!(structure.as_structure_view().kind(), StructureKind::Standalone);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub const fn kind(self) -> StructureKind<'a> {
        self.kind
    }

    /// The topology the viewed structure belongs to.
    pub fn topology(self) -> &'a Topology {
        self.topology
    }

    pub(crate) const fn topology_arc(self) -> &'a Arc<Topology> {
        self.topology
    }

    /// A shared handle to the bound topology.
    pub fn shared_topology(self) -> Arc<Topology> {
        Arc::clone(self.topology)
    }

    /// The borrowed geometry with the view's full lifetime.
    pub const fn payload(self) -> &'a Geometry {
        self.geometry
    }

    /// The position of one atom, or `None` when `atom` is not in the topology.
    pub fn position(self, atom: AtomIndex) -> Option<Point3> {
        self.geometry.positions().get(atom.index())
    }

    /// Materializes this borrowed structure as an owned structure sharing the
    /// topology and the geometry's storage, dropping the set context reported
    /// by [`Self::kind`] but its row: the cells of a set geometry's row
    /// become owner values, replacing own values of the same key, and then
    /// the geometry is copied once.
    pub fn to_structure(self) -> Structure {
        let row = match self.kind {
            StructureKind::InSet(context) => context.row(),
            StructureKind::Standalone => None,
        };
        Structure::bound(
            Arc::clone(self.topology),
            self.geometry.clone().with_row(row),
        )
    }
}
