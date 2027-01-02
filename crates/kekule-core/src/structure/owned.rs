use crate::diagnostics::EditError;
use std::sync::Arc;

use crate::math::{PeriodicCell, Point3};
use crate::topology::TopologyPropertiesMut;
use crate::topology::{AtomIndex, AtomSelection, EditMap, Topology};

use super::geometry_validation::check_atom_count;
use super::view::StructureView;
use super::{Geometry, GeometryMut, Positions};

/// One concrete structure of one topology.
///
/// A structure is a shared [`Topology`] and one [`Geometry`] of it, in the
/// topology's dense atom order: a position for every atom, an optional
/// [`PeriodicCell`], optional crystallographic occupancies and B-factors,
/// velocities, forces, and geometry properties. The topology stays
/// coordinate-free and may be shared with other structures, structure sets,
/// trajectory frames, selections, and prepared potentials.
///
/// Geometry state reads through `Deref` (`structure.positions()`,
/// `structure.cell()`, ...) and changes through the guard
/// [`Self::geometry_mut`] (`structure.geometry_mut().set_cell(..)`), a
/// [`GeometryMut`] that keeps one position per topology atom, as a
/// structure set lends one for each of its geometries.
/// [`Self::into_parts`] and [`Self::from_parts`] move the topology and the
/// geometry out and back in. Static annotations live on [`Self::topology`].
///
/// Use [`Self::new`] when a topology and positions in its atom order exist.
/// A structure is edited by editing its topology
/// ([`Topology::edit`]) and carrying the geometry through the edit
/// ([`Self::edited`], [`Geometry::remap`]).
///
/// ```
/// use kekule::{smiles, math::{Matrix3, PeriodicCell, RigidTransform, Vector3},
///     structure::{Structure, Positions}};
/// let mut structure = Structure::new(smiles::read("O")?, Positions::zeros(1))?;
/// let cell = PeriodicCell::orthorhombic(
///     Vector3::new(1.0, 2.0, 3.0), [true; 3])?;
/// structure.geometry_mut().set_cell(Some(cell));
/// // A quarter turn about z moves the positions and the cell.
/// let turn = Matrix3::from_columns(
///     Vector3::new(0.0, 1.0, 0.0), Vector3::new(-1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0));
/// let still = Vector3::zero();
/// structure.geometry_mut().apply_rigid_transform(&RigidTransform::new(turn, still)?)?;
/// let [a, b, _] = structure.cell().unwrap().vectors();
/// assert_eq!((a, b), (Vector3::new(0.0, 1.0, 0.0), Vector3::new(-2.0, 0.0, 0.0)));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct Structure {
    pub(super) topology: Arc<Topology>,
    pub(super) geometry: Geometry,
}

/// Structures are equal when their topologies and their geometries are equal.
///
/// Topologies compare by content, without their properties and whatever their
/// layouts: a structure read back from a file equals the one written. Ask
/// [`Topology::shares_layout`] whether values bound to one structure by index
/// apply to the other.
impl PartialEq for Structure {
    fn eq(&self, other: &Self) -> bool {
        // Topologies of one layout have the same content.
        (self.topology.shares_layout(&other.topology) || self.topology == other.topology)
            && self.geometry == other.geometry
    }
}

impl std::ops::Deref for Structure {
    type Target = Geometry;

    fn deref(&self) -> &Self::Target {
        &self.geometry
    }
}

impl Structure {
    /// A structure of `positions`, in the topology's dense atom order, with no
    /// other state.
    ///
    /// # Errors
    ///
    /// As [`Self::from_parts`].
    pub fn new(
        topology: impl Into<Arc<Topology>>,
        positions: Positions,
    ) -> Result<Self, EditError> {
        Self::from_parts(topology, Geometry::new(positions))
    }

    /// A structure of `topology` and `geometry`.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch)
    /// when the geometry does not have a position per atom of `topology`.
    pub fn from_parts(
        topology: impl Into<Arc<Topology>>,
        geometry: Geometry,
    ) -> Result<Self, EditError> {
        let topology = topology.into();
        check_atom_count(geometry.atom_count(), &topology)?;
        Ok(Self::from_matching(topology, geometry))
    }

    /// A structure of a geometry whose atom count the caller checked.
    pub(crate) fn from_matching(topology: Arc<Topology>, geometry: Geometry) -> Self {
        debug_assert_eq!(geometry.atom_count(), topology.atom_count());
        Self { topology, geometry }
    }

    /// Moves the topology and the geometry out without copying. The
    /// geometry keeps the topology's atom count, so [`Self::from_parts`]
    /// takes them back.
    pub fn into_parts(self) -> (Arc<Topology>, Geometry) {
        (self.topology, self.geometry)
    }

    /// The geometry of this structure: its positions, cell, velocities and
    /// the other coordinate-side state.
    pub fn geometry(&self) -> &Geometry {
        &self.geometry
    }

    /// Dimension-preserving mutable access to the geometry. A geometry whose
    /// storage is shared with a clone is copied when it is first written.
    pub fn geometry_mut(&mut self) -> GeometryMut<'_> {
        GeometryMut::new(&mut self.geometry)
    }

    /// Returns this structure with a periodic cell.
    #[must_use]
    pub fn with_cell(mut self, cell: PeriodicCell) -> Self {
        self.geometry.set_cell(Some(cell));
        self
    }

    /// The structure of `topology`, an edit of this structure's topology
    /// that returned `map`, with this geometry carried through the edit and
    /// `added` positions for the surviving added atoms; see
    /// [`Geometry::remap`].
    ///
    /// ```
    /// use kekule::{smiles, structure::{Positions, Structure}};
    ///
    /// let structure = Structure::new(smiles::read("CO")?, Positions::zeros(2))?;
    /// let mut editor = structure.topology().edit();
    /// editor.remove_atom(structure.topology().atom_indices().next().unwrap())?;
    /// let (water, map) = editor.finish()?;
    /// let water = structure.edited(water, &map, &[])?;
    /// assert_eq!(water.atom_count(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As [`Geometry::remap`].
    pub fn edited(
        &self,
        topology: impl Into<Arc<Topology>>,
        map: &EditMap,
        added: &[Point3],
    ) -> Result<Self, EditError> {
        let topology = topology.into();
        let geometry = self.geometry.remap(map, &topology, added)?;
        Ok(Self::from_matching(topology, geometry))
    }

    /// The coordinate-free topology of this structure.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// A shared handle to the topology; cloning the [`Arc`] copies no topology
    /// data and keeps the same layout identity.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// Borrows this structure as the common kernel input without copying.
    pub fn as_structure_view(&self) -> StructureView<'_> {
        StructureView::from_matching(&self.topology, &self.geometry)
    }

    /// Length-preserving mutable access to the topology's static annotations.
    ///
    /// A topology shared with other owners is first replaced by a snapshot of
    /// it ([`Arc::make_mut`]), so those owners are unaffected. Either way the
    /// layout is kept, so selections, buffers, and prepared potentials remain
    /// usable. See [`Topology::properties_mut`].
    pub fn topology_properties_mut(&mut self) -> TopologyPropertiesMut<'_> {
        Arc::make_mut(&mut self.topology).properties_mut()
    }

    /// The structure of the atoms `selection` holds: the topology subset
    /// ([`Topology::subset`]) with this geometry's rows of those atoms and
    /// their bonds. Geometry owner properties are dropped, as the subset
    /// drops topology owner properties.
    ///
    /// # Errors
    ///
    /// The error of [`Topology::subset`] when it fails.
    pub fn subset(&self, selection: &AtomSelection) -> Result<Self, EditError> {
        let (topology, map) = self.topology.subset(selection)?;
        let mut geometry = self.geometry.remap(&map, &topology, &[])?;
        geometry.data_in_place().properties.owner_mut().clear();
        Ok(Self::from_matching(Arc::new(topology), geometry))
    }

    /// The position of one atom, or `None` when `atom` is not in the topology.
    pub fn position(&self, atom: AtomIndex) -> Option<Point3> {
        self.as_structure_view().position(atom)
    }

    /// Replaces the position of one atom, in nm.
    ///
    /// The structure is unchanged when an error is returned.
    ///
    /// # Errors
    ///
    /// Returns
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom)
    /// when `atom` is not in the topology and
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite)
    /// when the position is not finite.
    pub fn set_position(&mut self, atom: AtomIndex, position: Point3) -> Result<(), EditError> {
        let index = atom_index(&self.topology, atom)?;
        self.geometry.set_position_at(index, position)
    }

    /// Replaces the positions of some atoms, in nm; the last value of a
    /// repeated atom counts.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom)
    /// for an atom outside the topology, and
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite)
    /// for a position that is not finite. The structure is then unchanged.
    pub fn set_atom_positions(
        &mut self,
        values: impl IntoIterator<Item = (AtomIndex, Point3)>,
    ) -> Result<(), EditError> {
        let staged = values
            .into_iter()
            .map(|(atom, position)| {
                let index = atom_index(&self.topology, atom)?.index();
                let point = position;
                if !point.is_finite() {
                    return Err(EditError::non_finite_row(index));
                }
                Ok((index, point))
            })
            .collect::<Result<Vec<_>, EditError>>()?;
        if staged.is_empty() {
            return Ok(());
        }
        self.geometry
            .data_in_place()
            .positions
            .set_canonical_batch(&staged)
    }
}

pub(super) fn atom_index(topology: &Topology, atom: AtomIndex) -> Result<AtomIndex, EditError> {
    topology
        .atom(atom)
        .map(|_| atom)
        .ok_or_else(|| EditError::atom_not_in_structure(atom))
}
