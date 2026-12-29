use std::sync::Arc;

use crate::math::Point3;
use crate::topology::{InstanceAtomId, Topology, TopologyAtomIndex};
use crate::units::Area;

use super::geometry_validation::{check_bound, is_bound};
use super::{Geometry, Structure, StructureError};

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

/// A borrowed topology plus the [`Geometry`] bound to it: the common input
/// contract of coordinate-dependent kernels.
///
/// Structures, the geometries of a set, and trajectory frames all borrow as
/// a view. Geometry state reads through `Deref` (`view.positions()`,
/// `view.velocities()`, `view.time()`, ...), and [`Self::payload`] lends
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
    /// A view of `geometry` bound to `topology`, such as a frame a
    /// streaming reader filled.
    ///
    /// # Errors
    ///
    /// [`StructureError::Positions`] when the geometry has another atom
    /// count than `topology`, and [`StructureError::BondCountMismatch`] when
    /// it has no property row per bond; bind it first with
    /// [`Geometry::bind`].
    pub fn new(
        topology: &'a Arc<Topology>,
        geometry: &'a Geometry,
    ) -> Result<Self, StructureError> {
        check_bound(topology, geometry)?;
        Ok(Self { topology, geometry })
    }

    /// Only owners that already enforce binding may use this.
    pub(crate) fn bound(topology: &'a Arc<Topology>, geometry: &'a Geometry) -> Self {
        debug_assert!(is_bound(
            geometry.atom_count(),
            geometry.properties(),
            topology
        ));
        Self { topology, geometry }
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
    pub fn position(self, atom: InstanceAtomId) -> Option<Point3> {
        self.geometry
            .positions()
            .get(self.topology.atom_index(atom)?.index())
    }

    /// One atom with its topology identity and geometry state.
    pub fn atom(self, atom: InstanceAtomId) -> Option<StructureAtomView<'a>> {
        let atom = self.topology.atom(atom)?;
        Some(StructureAtomView {
            atom,
            structure: self,
        })
    }

    /// One atom by dense index.
    pub fn atom_at(self, index: TopologyAtomIndex) -> Option<StructureAtomView<'a>> {
        let atom = self.topology.atom_at(index)?;
        Some(StructureAtomView {
            atom,
            structure: self,
        })
    }

    /// Atoms with their geometry state, in dense order.
    pub fn atoms(self) -> impl ExactSizeIterator<Item = StructureAtomView<'a>> + 'a {
        self.topology.atoms().map(move |atom| StructureAtomView {
            atom,
            structure: self,
        })
    }

    /// Materializes this borrowed structure as an owned structure sharing the
    /// topology and the geometry's storage.
    pub fn to_structure(self) -> Structure {
        Structure::bound(Arc::clone(self.topology), self.geometry.clone())
    }
}

/// One atom of a structure: its topology view (through `Deref`) plus the
/// coordinate-dependent state stored for it.
///
/// ```
/// use kekule::{smiles, structure::{Structure, Positions}};
/// let structure = Structure::new(smiles::to_topology("CO")?, Positions::zeros(2))?;
/// let oxygen = structure.atoms().find(|atom| atom.element().symbol() == "O").unwrap();
/// assert_eq!(oxygen.occupancy(), None);
/// assert_eq!(oxygen.position(), kekule::math::Point3::origin());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy)]
pub struct StructureAtomView<'a> {
    atom: crate::topology::AtomView<'a>,
    structure: StructureView<'a>,
}

impl<'a> std::ops::Deref for StructureAtomView<'a> {
    type Target = crate::topology::AtomView<'a>;

    fn deref(&self) -> &Self::Target {
        &self.atom
    }
}

impl<'a> StructureAtomView<'a> {
    /// The topology view with the structure's full lifetime.
    pub const fn topology_atom(self) -> crate::topology::AtomView<'a> {
        self.atom
    }

    /// The atom's stored position, in nm.
    pub fn position(self) -> Point3 {
        self.structure
            .payload()
            .positions()
            .get(self.atom.index().index())
            .expect("bound structures cover every atom")
    }

    /// The atom's occupancy, or `None` when it was never recorded.
    pub fn occupancy(self) -> Option<f64> {
        self.structure.occupancy(self.atom.index())
    }

    /// The atom's isotropic B-factor, or `None` when it was never recorded.
    pub fn b_factor(self) -> Option<Area> {
        self.structure.b_factor(self.atom.index())
    }

    /// One geometry annotation of this atom. Static annotations are
    /// available through [`crate::topology::AtomView::property`].
    pub fn geometry_property(
        self,
        key: &crate::properties::PropertyKey,
    ) -> Option<crate::properties::PropertyValue> {
        self.structure
            .payload()
            .properties()
            .atoms()
            .value(key, self.atom.index())
            .expect("bound structures cover every atom")
    }
}
