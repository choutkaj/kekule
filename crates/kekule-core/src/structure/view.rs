use crate::diagnostics::EditError;
use std::sync::Arc;

use crate::math::Point3;
use crate::topology::{AtomIndex, Topology};

use super::geometry_validation::check_atom_count;
use super::{Geometry, Structure};

pub(crate) mod sealed {
    /// Restricts [`super::AsStructureView`] to Kekule's structure owners and views.
    pub trait Sealed {}
}

/// Anything that can be borrowed as a [`StructureView`] without copying: a
/// structure or a view.
///
/// Each implementor also has an inherent `as_structure_view` method, so the trait
/// only needs importing for generic code. This trait is sealed.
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

/// A borrowed topology plus a [`Geometry`] of its atoms: the common input
/// contract of coordinate-dependent kernels.
///
/// Structures, the geometries of a set, and trajectory frames all borrow as
/// a view. Geometry state reads through `Deref` (`view.positions()`,
/// `view.velocities()`, `view.time()`, ...), and [`Self::geometry`] lends
/// the geometry with the view's full lifetime. Views preserve exact
/// topology identity.
#[derive(Debug, Clone, Copy)]
pub struct StructureView<'a> {
    topology: &'a Arc<Topology>,
    geometry: &'a Geometry,
}

impl std::ops::Deref for StructureView<'_> {
    type Target = Geometry;

    fn deref(&self) -> &Self::Target {
        self.geometry
    }
}

impl<'a> StructureView<'a> {
    /// A view of `geometry` as a geometry of `topology`, such as a frame a
    /// streaming reader filled.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch)
    /// when the geometry has another atom count than `topology`.
    pub fn new(topology: &'a Arc<Topology>, geometry: &'a Geometry) -> Result<Self, EditError> {
        check_atom_count(geometry.atom_count(), topology)?;
        Ok(Self { topology, geometry })
    }

    /// A view of a geometry whose atom count the caller checked.
    pub(crate) fn from_matching(topology: &'a Arc<Topology>, geometry: &'a Geometry) -> Self {
        debug_assert_eq!(geometry.atom_count(), topology.atom_count());
        Self { topology, geometry }
    }

    /// The topology the viewed structure belongs to.
    pub fn topology(self) -> &'a Topology {
        self.topology
    }

    #[doc(hidden)]
    pub const fn topology_arc(self) -> &'a Arc<Topology> {
        self.topology
    }

    /// A shared handle to the viewed topology.
    pub fn shared_topology(self) -> Arc<Topology> {
        Arc::clone(self.topology)
    }

    /// The borrowed geometry with the view's full lifetime.
    pub const fn geometry(self) -> &'a Geometry {
        self.geometry
    }

    /// The position of one atom, or `None` when `atom` is not in the topology.
    pub fn position(self, atom: AtomIndex) -> Option<Point3> {
        self.geometry.positions().get(atom.index())
    }

    /// Materializes this borrowed structure as an owned structure sharing the
    /// topology and the geometry's storage.
    pub fn to_structure(self) -> Structure {
        Structure::from_matching(Arc::clone(self.topology), self.geometry.clone())
    }
}
