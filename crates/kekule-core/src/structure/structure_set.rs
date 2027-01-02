use std::sync::Arc;

use crate::diagnostics::{Countable, EditError, IndexOutOfRange, LengthMismatch, TopologyMismatch};
use crate::math::RigidTransform;
use crate::properties::{OwnerProperties, PropertyColumn, PropertyValue};
use crate::topology::{AtomSelection, Topology, TopologyPropertiesMut};

use super::geometry_validation::check_atom_count;
use super::properties::ScalarKinds;
use super::{Geometry, GeometryData, GeometryMut, Positions, Structure, StructureView};

mod error;
mod multi_topology;

pub use multi_topology::{MultiTopologyIter, MultiTopologySet};

/// Geometries of one shared topology in a stable order: a trajectory, a
/// scan, the conformers of a search.
///
/// A set is an `Arc<Topology>`, a `Vec<Geometry>`, and set properties, all in
/// memory. It knows nothing about what its order means: times, steps, and
/// per-geometry scalars such as an energy are fields and owner properties of
/// each geometry, and [`Self::column`] reads one scalar across the set. Weights
/// and clusterings are values beside the set, indexed by its geometries.
/// Out-of-core access is the indexed trajectory of the `kekule-traj` crate.
/// Geometries whose bonds differ, as along a reaction, form a
/// [`MultiTopologySet`].
///
/// Geometries are checked against the shared topology on insertion, so they
/// read as [`StructureView`]s without further checks. Editing them never
/// reorders them, so geometry indices held elsewhere stay valid. Clones, and
/// the sets [`Self::select`] gives, share the coordinates.
///
/// ```
/// use kekule::structure::{Geometry, Positions, StructureSet};
/// use kekule::units::Time;
///
/// let topology = kekule::smiles::read("O")?;
/// let mut set = StructureSet::new(topology.clone());
/// for picoseconds in [0.0, 2.0, 4.0] {
///     let mut geometry = Geometry::new(Positions::zeros(topology.atom_count()));
///     geometry.set_time(Some(Time::from_ps(picoseconds)))?;
///     set.push(geometry)?;
/// }
/// assert_eq!(set.get(2).unwrap().time(), Some(Time::from_ps(4.0)));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// Geometry editors preserve dimensions and cannot overwrite a whole geometry:
///
/// ```compile_fail,E0594
/// use kekule::structure::{Positions, Geometry, StructureSet};
/// fn overwrite(set: &mut StructureSet) {
///     *set.get_mut(0).unwrap() = Geometry::new(Positions::zeros(1));
/// }
/// ```
#[derive(Debug, Clone)]
pub struct StructureSet {
    topology: Arc<Topology>,
    /// Each with one position per atom of `topology`.
    geometries: Vec<Geometry>,
    properties: OwnerProperties,
    /// The one type of each own property key of the geometries.
    kinds: ScalarKinds,
}

impl StructureSet {
    /// An empty set of one shared topology.
    pub fn new(topology: impl Into<Arc<Topology>>) -> Self {
        Self {
            topology: topology.into(),
            geometries: Vec::new(),
            properties: OwnerProperties::new(),
            kinds: ScalarKinds::default(),
        }
    }

    /// A set of `geometries`, in order.
    ///
    /// # Errors
    ///
    /// That of [`Self::push`] for the first geometry it refuses.
    pub fn from_geometries(
        topology: impl Into<Arc<Topology>>,
        geometries: impl IntoIterator<Item = Geometry>,
    ) -> Result<Self, EditError> {
        let mut set = Self::new(topology);
        for geometry in geometries {
            set.push(geometry)?;
        }
        Ok(set)
    }

    /// Collects structures of one topology layout as the geometries of a
    /// set, on the first structure's topology snapshot. Each structure's
    /// geometry moves without copying.
    ///
    /// Every structure's topology must share the first one's layout
    /// ([`Topology::shares_layout`]) or equal it, so structures read from
    /// separate files are accepted as well as structures sharing one
    /// published topology. Only the first topology is kept.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::EmptySource`](crate::diagnostics::EditErrorKind::EmptySource)
    /// without structures, and
    /// [`EditErrorKind::TopologyMismatch`](crate::diagnostics::EditErrorKind::TopologyMismatch)
    /// for a structure of another layout.
    pub fn from_structures(
        structures: impl IntoIterator<Item = Structure>,
    ) -> Result<Self, EditError> {
        let mut structures = structures.into_iter();
        let first = structures.next().ok_or_else(EditError::empty_source)?;
        let mut set = Self::new(first.shared_topology());
        set.push(Geometry::from_structure(first))?;
        for structure in structures {
            let topology = structure.topology();
            if !topology.shares_layout(&set.topology) && *topology != *set.topology {
                return Err(EditError::topology_mismatch(TopologyMismatch::Structure));
            }
            set.push(Geometry::from_structure(structure))?;
        }
        Ok(set)
    }

    /// The topology shared by every geometry.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// A shared handle to the topology; cloning the [`Arc`] copies no
    /// topology data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// Set-level annotations.
    pub fn properties(&self) -> &OwnerProperties {
        &self.properties
    }

    /// Mutable set-level annotations. Geometry properties are edited through
    /// [`Self::get_mut`].
    pub fn properties_mut(&mut self) -> &mut OwnerProperties {
        &mut self.properties
    }

    /// Number of geometries.
    pub fn len(&self) -> usize {
        self.geometries.len()
    }

    /// Whether the set has no geometries.
    pub fn is_empty(&self) -> bool {
        self.geometries.is_empty()
    }

    /// The geometries in set order.
    pub fn geometries(&self) -> &[Geometry] {
        &self.geometries
    }

    /// One geometry by stable index, viewed with the topology, or `None`
    /// past the last.
    pub fn get(&self, index: usize) -> Option<StructureView<'_>> {
        self.geometries
            .get(index)
            .map(|geometry| StructureView::from_matching(&self.topology, geometry))
    }

    /// A dimension-preserving editor for one geometry, or `None` past the
    /// last. Whole-geometry replacement goes through [`Self::replace`].
    ///
    /// The editor keeps each of the geometry's own property keys at the type
    /// the key has in the other geometries of the set.
    pub fn get_mut(&mut self, index: usize) -> Option<GeometryMut<'_>> {
        let kinds = &mut self.kinds;
        self.geometries
            .get_mut(index)
            .map(|geometry| GeometryMut::in_set(geometry, kinds))
    }

    /// The geometries in set order, viewed with the topology.
    pub fn iter(&self) -> GeometryIter<'_> {
        GeometryIter {
            topology: &self.topology,
            geometries: self.geometries.iter(),
        }
    }

    /// The own property under `key` of every geometry, as one column with a
    /// cell per geometry; a geometry without the key has a missing cell.
    /// `None` when no geometry has the key. A set keeps each key at one type
    /// across its geometries, so the column always exists.
    ///
    /// ```
    /// use kekule::properties::{PropertyColumn, PropertyValue};
    /// use kekule::structure::{Geometry, Positions, StructureSet};
    ///
    /// let topology = kekule::smiles::read("O")?;
    /// // The energy of each geometry, in kJ/mol.
    /// let mut first = Geometry::new(Positions::zeros(topology.atom_count()));
    /// let value = PropertyValue::real(-1.5)?;
    /// first.properties_mut().owner_mut().insert("energy", value)?;
    /// let second = Geometry::new(Positions::zeros(topology.atom_count()));
    /// let set = StructureSet::from_geometries(topology, [first, second])?;
    /// assert_eq!(
    ///     set.column("energy"),
    ///     Some(PropertyColumn::Real(vec![Some(-1.5), None])),
    /// );
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn column(&self, key: &str) -> Option<PropertyColumn> {
        let values = self
            .geometries
            .iter()
            .map(|geometry| geometry.properties().owner().get(key))
            .collect::<Vec<_>>();
        // Every value of the key has the first one's type.
        macro_rules! cells {
            ($variant:ident) => {
                values
                    .iter()
                    .map(|value| match value {
                        Some(PropertyValue::$variant(value)) => Some(value.clone()),
                        _ => None,
                    })
                    .collect()
            };
        }
        Some(match values.iter().flatten().next()? {
            PropertyValue::Bool(_) => PropertyColumn::Bool(cells!(Bool)),
            PropertyValue::Int(_) => PropertyColumn::Int(cells!(Int)),
            PropertyValue::String(_) => PropertyColumn::String(cells!(String)),
            PropertyValue::Real(_) => PropertyColumn::Real(cells!(Real)),
        })
    }

    /// Length-preserving mutable access to the shared topology's static
    /// annotations.
    ///
    /// A topology shared with other owners is first replaced by a snapshot of
    /// it ([`Arc::make_mut`]), so those owners are unaffected. Either way the
    /// layout is kept, so every geometry, selection, buffer, and prepared
    /// potential remains usable. See [`Topology::properties_mut`].
    pub fn topology_properties_mut(&mut self) -> TopologyPropertiesMut<'_> {
        Arc::make_mut(&mut self.topology).properties_mut()
    }

    /// Validates and appends one geometry and returns its index. Failure
    /// changes nothing.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::InvalidGeometry`](crate::diagnostics::EditErrorKind::InvalidGeometry)
    /// for a geometry without one position per atom of the topology, and
    /// [`EditErrorKind::SetPropertyTypeMismatch`](crate::diagnostics::EditErrorKind::SetPropertyTypeMismatch)
    /// for an own property of another type than in the other geometries.
    pub fn push(&mut self, geometry: Geometry) -> Result<usize, EditError> {
        self.check_atom_count(&geometry)?;
        self.check_kinds(&geometry, None, self.geometries.len())?;
        self.kinds.add(geometry.properties().owner());
        self.geometries.push(geometry);
        Ok(self.geometries.len() - 1)
    }

    /// Replaces one geometry and returns the previous one.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange)
    /// when the set has no geometry `index`, and the errors of [`Self::push`].
    /// The set is then unchanged.
    pub fn replace(&mut self, index: usize, geometry: Geometry) -> Result<Geometry, EditError> {
        self.check_index(index)?;
        self.check_atom_count(&geometry)?;
        let previous = self.geometries[index].properties().owner();
        self.check_kinds(&geometry, Some(previous), index)?;
        self.kinds.remove(previous);
        self.kinds.add(geometry.properties().owner());
        Ok(std::mem::replace(&mut self.geometries[index], geometry))
    }

    /// Removes and returns one geometry; later geometries move down by one.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange)
    /// when the set has no geometry `index`.
    pub fn remove(&mut self, index: usize) -> Result<Geometry, EditError> {
        self.check_index(index)?;
        let removed = self.geometries.remove(index);
        self.kinds.remove(removed.properties().owner());
        Ok(removed)
    }

    /// Replaces the positions of every geometry, in order, keeping its other
    /// state.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch)
    /// for another number of position arrays than geometries, and
    /// [`EditErrorKind::InvalidGeometry`](crate::diagnostics::EditErrorKind::InvalidGeometry)
    /// for an array without one position per atom. The set is then unchanged.
    pub fn replace_positions(
        &mut self,
        positions: impl IntoIterator<Item = Positions>,
    ) -> Result<(), EditError> {
        let count = self.geometries.len();
        let positions = positions.into_iter().collect::<Vec<_>>();
        if positions.len() != count {
            return Err(EditError::length_mismatch(LengthMismatch::new(
                Countable::Geometry,
                count,
                positions.len(),
            )));
        }
        let atoms = self.topology.atom_count();
        if let Some(values) = positions.iter().find(|values| values.len() != atoms) {
            return Err(EditError::invalid_geometry(EditError::length_mismatch(
                LengthMismatch::new(Countable::Row, atoms, values.len()),
            )));
        }
        for (geometry, positions) in self.geometries.iter_mut().zip(positions) {
            GeometryData::replace_positions(geometry.data_mut(), positions);
        }
        Ok(())
    }

    /// The geometries `indices`, in that order, with the set properties; an
    /// index may repeat. Strides can be written as
    /// `(start..end).step_by(stride)`. The result shares the topology and the
    /// coordinates.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange)
    /// for the first index past the last geometry.
    pub fn select(&self, indices: impl IntoIterator<Item = usize>) -> Result<Self, EditError> {
        let geometries = indices
            .into_iter()
            .map(|index| {
                self.check_index(index)?;
                Ok(self.geometries[index].clone())
            })
            .collect::<Result<Vec<_>, EditError>>()?;
        let mut kinds = ScalarKinds::default();
        for geometry in &geometries {
            kinds.add(geometry.properties().owner());
        }
        Ok(Self {
            topology: self.shared_topology(),
            geometries,
            properties: self.properties.clone(),
            kinds,
        })
    }

    /// This set on the subset of its topology that [`Topology::subset`] makes
    /// of `selection`. Each geometry keeps its time, step, own properties, and
    /// the rows of the kept atoms; the set properties are dropped.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::Subset`](crate::diagnostics::EditErrorKind::Subset),
    /// with the error of [`Topology::subset`] as its source.
    pub fn subset(&self, selection: &AtomSelection) -> Result<Self, EditError> {
        let (topology, map) = self.topology.subset(selection).map_err(EditError::subset)?;
        let geometries = self
            .geometries
            .iter()
            .map(|geometry| geometry.remap(&map, &topology, &[]))
            .collect::<Result<Vec<_>, EditError>>()
            .map_err(EditError::invalid_geometry)?;
        Ok(Self {
            topology: Arc::new(topology),
            geometries,
            properties: OwnerProperties::new(),
            kinds: self.kinds.clone(),
        })
    }

    /// Removes the velocities and forces of every geometry. A geometry without
    /// them stays shared.
    pub fn clear_velocities_and_forces(&mut self) {
        for geometry in &mut self.geometries {
            geometry.take_velocities();
            geometry.take_forces();
        }
    }

    /// Consumes the set, returning its geometries in order and dropping the
    /// topology and the set properties.
    pub fn into_geometries(self) -> Vec<Geometry> {
        self.geometries
    }

    /// Applies one rigid transform per geometry transactionally: positions
    /// and cells move; velocities and forces rotate.
    #[doc(hidden)]
    pub fn transform_geometries(&mut self, transforms: &[RigidTransform]) -> Result<(), EditError> {
        debug_assert_eq!(transforms.len(), self.len());
        let geometries = self
            .geometries
            .iter()
            .zip(transforms)
            .map(|(geometry, transform)| {
                Ok(Geometry::from_data(
                    geometry.data().transformed(*transform)?,
                ))
            })
            .collect::<Result<Vec<_>, EditError>>()?;
        self.geometries = geometries;
        Ok(())
    }

    fn check_index(&self, index: usize) -> Result<(), EditError> {
        if index >= self.len() {
            return Err(EditError::index_out_of_range(IndexOutOfRange::new(
                Countable::Geometry,
                index,
                self.len(),
            )));
        }
        Ok(())
    }

    fn check_atom_count(&self, geometry: &Geometry) -> Result<(), EditError> {
        check_atom_count(geometry.atom_count(), &self.topology).map_err(EditError::invalid_geometry)
    }

    /// Checks that the own properties of `geometry`, entering at `index` in
    /// place of a geometry with `replacing`, keep one type per key.
    fn check_kinds(
        &self,
        geometry: &Geometry,
        replacing: Option<&OwnerProperties>,
        index: usize,
    ) -> Result<(), EditError> {
        match self
            .kinds
            .mismatch(geometry.properties().owner(), replacing)
        {
            Some(key) => Err(EditError::geometry_property_type_mismatch(key, index)),
            None => Ok(()),
        }
    }
}

/// Iterator over the geometries of a [`StructureSet`], in set order, each
/// viewed with the set's topology.
#[derive(Debug, Clone)]
pub struct GeometryIter<'a> {
    topology: &'a Arc<Topology>,
    geometries: std::slice::Iter<'a, Geometry>,
}

impl<'a> Iterator for GeometryIter<'a> {
    type Item = StructureView<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        let topology = self.topology;
        self.geometries
            .next()
            .map(|geometry| StructureView::from_matching(topology, geometry))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.geometries.size_hint()
    }
}

impl ExactSizeIterator for GeometryIter<'_> {}

impl<'a> IntoIterator for &'a StructureSet {
    type Item = StructureView<'a>;
    type IntoIter = GeometryIter<'a>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}
