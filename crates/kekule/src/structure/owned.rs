use std::sync::Arc;

use crate::math::{PeriodicCell, Point3};
use crate::parallel::Run;
use crate::topology::TopologyPropertiesMut;
use crate::topology::{AtomIndex, AtomSelection, EditMap, Topology};

use super::geometry_validation::is_bound;
use super::view::{StructureKind, StructureView};
use super::{DenseArrayError, Geometry, GeometryMut, Positions, StructureError};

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
/// [`GeometryMut`] that keeps the geometry bound to the topology. A
/// structure set lends a
/// [`SetGeometryMut`](crate::structure::SetGeometryMut) instead.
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
/// let mut structure = Structure::new(smiles::to_topology("O")?, Positions::zeros(1))?;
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

/// Structures are equal when their topologies share a layout and their
/// geometries are equal.
impl PartialEq for Structure {
    fn eq(&self, other: &Self) -> bool {
        self.topology.shares_layout(&other.topology) && self.geometry == other.geometry
    }
}

impl std::ops::Deref for Structure {
    type Target = Geometry;

    fn deref(&self) -> &Self::Target {
        &self.geometry
    }
}

impl Structure {
    /// Binds dense positions to a topology, without a cell, occupancies,
    /// B-factors, velocities, forces, or properties.
    ///
    /// Positions must follow the topology's dense atom order.
    pub fn new(
        topology: impl Into<Arc<Topology>>,
        positions: Positions,
    ) -> Result<Self, StructureError> {
        Self::from_parts(topology, Geometry::new(positions))
    }

    /// A structure of `topology` and `geometry`, binding the geometry as a
    /// structure set binds the geometries it takes ([`Geometry::bind`]).
    ///
    /// # Errors
    ///
    /// [`StructureError::Positions`] when the geometry does not have a
    /// position per atom of `topology`, and [`StructureError::BondCountMismatch`]
    /// when it has bond rows of another topology.
    pub fn from_parts(
        topology: impl Into<Arc<Topology>>,
        mut geometry: Geometry,
    ) -> Result<Self, StructureError> {
        let topology = topology.into();
        geometry.bind(&topology)?;
        Ok(Self::bound(topology, geometry))
    }

    /// A structure of a geometry already bound to `topology`.
    pub(crate) fn bound(topology: Arc<Topology>, geometry: Geometry) -> Self {
        debug_assert!(is_bound(
            geometry.atom_count(),
            geometry.properties(),
            &topology
        ));
        Self { topology, geometry }
    }

    /// Moves the topology and the geometry out without copying. The
    /// geometry stays bound to the topology, so [`Self::from_parts`] takes
    /// them back.
    pub fn into_parts(self) -> (Arc<Topology>, Geometry) {
        (self.topology, self.geometry)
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
    /// let structure = Structure::new(smiles::to_topology("CO")?, Positions::zeros(2))?;
    /// let mut editor = structure.topology().edit();
    /// editor.delete_atom(structure.topology().atom_ids().next().unwrap())?;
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
    ) -> Result<Self, StructureError> {
        let topology = topology.into();
        let geometry = self.geometry.remap(map, &topology, added)?;
        Ok(Self::bound(topology, geometry))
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
        self.geometry
            .structure_view(&self.topology, StructureKind::Standalone)
    }

    /// Installs default perception through a new topology snapshot.
    ///
    /// Delegates to [`Topology::perceived`], perceiving each unique molecule
    /// once.
    /// Structure state is kept without copying. Failure leaves the structure
    /// unchanged. The new snapshot shares the original layout, so selections,
    /// buffers, and prepared potentials bound before perception remain usable.
    ///
    /// ```
    /// use kekule::{smiles, structure::{Structure, Positions}};
    ///
    /// let topology = smiles::to_topology("c1ccccc1")?;
    /// let mut structure = Structure::new(topology, Positions::zeros(6))?;
    /// structure.perceive()?;
    /// assert!(structure.topology().perception().rings().is_some());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn perceive(&mut self) -> Result<(), crate::perception::PerceptionError> {
        self.topology = Arc::new(self.topology.perceived()?);
        Ok(())
    }

    /// [`Self::perceive`] under a [`Run`], through
    /// [`Topology::perceived_with`].
    ///
    /// ```
    /// use kekule::{diagnostics::Cancellation, parallel::Run};
    /// use kekule::{smiles, structure::{Structure, Positions}};
    ///
    /// let topology = smiles::to_topology("c1ccccc1")?;
    /// let mut structure = Structure::new(topology, Positions::zeros(6))?;
    /// let cancelled = Cancellation::new(|| true);
    /// let error = structure.perceive_with(Run::new().with_cancellation(&cancelled)).unwrap_err();
    /// assert!(error.is_cancelled());
    /// assert!(structure.topology().perception().rings().is_none());
    /// let never = Cancellation::new(|| false);
    /// structure.perceive_with(Run::new().with_cancellation(&never))?;
    /// assert!(structure.topology().perception().rings().is_some());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As [`Topology::perceived_with`].
    pub fn perceive_with(
        &mut self,
        run: Run<'_>,
    ) -> Result<(), crate::perception::PerceptionError> {
        self.topology = Arc::new(self.topology.perceived_with(run)?);
        Ok(())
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
    /// [`StructureError::Topology`] when [`Topology::subset`] fails.
    pub fn subset(&self, selection: &AtomSelection) -> Result<Self, StructureError> {
        let (topology, map) = self.topology.subset(selection)?;
        let mut geometry = self.geometry.remap(&map, &topology, &[])?;
        geometry.data_in_place().properties.owner_mut().clear();
        Ok(Self::bound(Arc::new(topology), geometry))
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
    /// Returns [`StructureError::InvalidAtomId`] when `atom` is not in the topology
    /// and [`StructureError::Positions`] when the position is not finite.
    pub fn set_position(
        &mut self,
        atom: AtomIndex,
        position: Point3,
    ) -> Result<(), StructureError> {
        let index = atom_index(&self.topology, atom)?;
        self.geometry.set_position_at(index, position)
    }

    /// Applies a sparse coordinate batch atomically; repeated atoms use the
    /// last value. Only the batch is staged, never the complete array.
    pub fn set_atom_positions(
        &mut self,
        values: impl IntoIterator<Item = (AtomIndex, Point3)>,
    ) -> Result<(), StructureError> {
        let staged = values
            .into_iter()
            .map(|(atom, position)| {
                let index = atom_index(&self.topology, atom)?.index();
                let point = position;
                if !point.is_finite() {
                    return Err(DenseArrayError::NonFinite { index }.into());
                }
                Ok((index, point))
            })
            .collect::<Result<Vec<_>, StructureError>>()?;
        if staged.is_empty() {
            return Ok(());
        }
        Ok(self
            .geometry
            .data_in_place()
            .positions
            .set_canonical_batch(&staged)?)
    }
}

pub(super) fn atom_index(
    topology: &Topology,
    atom: AtomIndex,
) -> Result<AtomIndex, StructureError> {
    topology
        .atom(atom)
        .map(|_| atom)
        .ok_or(StructureError::InvalidAtomId(atom))
}
