use std::sync::Arc;

use crate::diagnostics::{Countable, IndexOutOfRange, LengthMismatch, TopologyMismatch};
use crate::math::RigidTransform;
use crate::parallel::Run;
use crate::properties::{OwnerProperties, PropertyColumn, PropertyKey, PropertyValue};
use crate::topology::{AtomSelection, Topology, TopologyPropertiesMut};

use super::properties::ScalarKinds;
use super::subset_rows;
use super::{
    DenseArrayError, Geometry, GeometryData, GeometryMut, Positions, Structure, StructureError,
    StructureView,
};

mod error;

pub use error::StructureSetError;

/// Geometries of one shared topology in a stable order: a trajectory, a
/// scan, the conformers of a search.
///
/// A set is an `Arc<Topology>`, a `Vec<Geometry>`, and set properties, all in
/// memory. It knows nothing about what its order means: times, steps, and
/// per-geometry scalars such as an energy are fields and owner properties
/// of each geometry, and [`Self::column`] reads one scalar across the set.
/// Weights and clusterings are values beside the set, indexed by its
/// geometries. Out-of-core access is
/// [`IndexedTrajectory`](crate::traj::IndexedTrajectory).
///
/// Geometries are bound to the shared topology on insertion, so they read as
/// [`StructureView`]s without further checks. Editing them never reorders
/// them, so geometry indices held elsewhere stay valid. Each geometry's state
/// is shared storage (see [`Geometry`]), so cloning a set copies no
/// coordinates, and [`Self::select`] shares the selected geometries.
///
/// ```
/// use kekule::structure::{Geometry, Positions, StructureSet};
/// use kekule::units::Time;
///
/// let topology = kekule::smiles::to_topology("O")?;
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
    /// Each bound to `topology`.
    geometries: Vec<Geometry>,
    properties: OwnerProperties,
    /// The one type and unit of each own property key of the geometries.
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

    /// Validates and collects each geometry in order, binding its bond
    /// property rows. Fails on the first invalid geometry.
    pub fn from_geometries(
        topology: impl Into<Arc<Topology>>,
        geometries: impl IntoIterator<Item = Geometry>,
    ) -> Result<Self, StructureSetError> {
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
    /// Every structure's topology must have the first one's layout
    /// ([`Topology::same_layout`]), so structures read from separate files are
    /// accepted as well as structures sharing one published layout. Only the
    /// first topology is kept.
    ///
    /// # Errors
    ///
    /// [`StructureSetError::EmptySource`] without structures, and
    /// [`StructureSetError::TopologyMismatch`] for a structure of another
    /// layout.
    pub fn from_structures(
        structures: impl IntoIterator<Item = Structure>,
    ) -> Result<Self, StructureSetError> {
        let mut structures = structures.into_iter();
        let first = structures.next().ok_or(StructureSetError::EmptySource)?;
        let mut set = Self::new(first.shared_topology());
        set.push(Geometry::from_structure(first))?;
        for structure in structures {
            if !structure.topology().same_layout(&set.topology) {
                return Err(StructureSetError::TopologyMismatch(
                    TopologyMismatch::Structure,
                ));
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

    /// The geometries in set order, each bound to the topology.
    pub fn geometries(&self) -> &[Geometry] {
        &self.geometries
    }

    /// One geometry by stable index, viewed with the topology, or `None`
    /// past the last.
    pub fn get(&self, index: usize) -> Option<StructureView<'_>> {
        self.geometries
            .get(index)
            .map(|geometry| StructureView::bound(&self.topology, geometry))
    }

    /// A dimension-preserving editor for one geometry, or `None` past the
    /// last. Whole-geometry replacement goes through [`Self::replace`].
    ///
    /// The editor keeps each of the geometry's own property keys at the type
    /// and unit the key has in the other geometries of the set.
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
    /// and unit across its geometries, so the column always exists.
    ///
    /// ```
    /// use kekule::properties::{PropertyColumn, PropertyKey, PropertyUnit, PropertyValue};
    /// use kekule::structure::{Geometry, Positions, StructureSet};
    ///
    /// let topology = kekule::smiles::to_topology("O")?;
    /// let energy = PropertyKey::new("energy")?;
    /// let mut first = Geometry::new(Positions::zeros(topology.atom_count()));
    /// let value = PropertyValue::real(-1.5, PropertyUnit::KilojoulePerMole)?;
    /// first.properties_mut().owner_mut().insert(energy.clone(), value)?;
    /// let second = Geometry::new(Positions::zeros(topology.atom_count()));
    /// let set = StructureSet::from_geometries(topology, [first, second])?;
    /// assert_eq!(
    ///     set.column(&energy),
    ///     Some(PropertyColumn::Real { unit: PropertyUnit::KilojoulePerMole, values: vec![Some(-1.5), None] }),
    /// );
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn column(&self, key: &PropertyKey) -> Option<PropertyColumn> {
        let values = self
            .geometries
            .iter()
            .map(|geometry| geometry.properties().owner().get(key))
            .collect::<Vec<_>>();
        // Every value of the key has the first one's type and unit.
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
            PropertyValue::Real { unit, .. } => PropertyColumn::Real {
                unit: *unit,
                values: values
                    .iter()
                    .map(|value| match value {
                        Some(PropertyValue::Real { value, .. }) => Some(*value),
                        _ => None,
                    })
                    .collect(),
            },
        })
    }

    /// Installs default perception through one new shared topology snapshot.
    ///
    /// Delegates to [`Topology::perceived`] once and keeps every geometry and
    /// the set properties without copying. Failure leaves the set unchanged.
    /// The new snapshot shares the original layout, so selections, buffers,
    /// and prepared potentials stay usable.
    pub fn perceive(&mut self) -> Result<(), crate::perception::PerceptionError> {
        self.topology = Arc::new(self.topology.perceived()?);
        Ok(())
    }

    /// [`Self::perceive`] under a [`Run`], through
    /// [`Topology::perceived_with`].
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

    /// Validates and appends one geometry, binding its bond property rows,
    /// and returns its index. Failure changes nothing.
    ///
    /// # Errors
    ///
    /// [`StructureSetError::Geometry`] for a geometry that does not bind to
    /// the topology, and [`StructureSetError::PropertyTypeMismatch`] for an
    /// own property of another type or unit than in the other geometries.
    pub fn push(&mut self, mut geometry: Geometry) -> Result<usize, StructureSetError> {
        self.bind(&mut geometry)?;
        self.check_kinds(&geometry, None, self.geometries.len())?;
        self.kinds.add(geometry.properties().owner());
        self.geometries.push(geometry);
        Ok(self.geometries.len() - 1)
    }

    /// Validates and replaces one geometry, returning the previous one. The
    /// index is checked first; failure leaves the set unchanged.
    pub fn replace(
        &mut self,
        index: usize,
        mut geometry: Geometry,
    ) -> Result<Geometry, StructureSetError> {
        self.check_index(index)?;
        self.bind(&mut geometry)?;
        let previous = self.geometries[index].properties().owner();
        self.check_kinds(&geometry, Some(previous), index)?;
        self.kinds.remove(previous);
        self.kinds.add(geometry.properties().owner());
        Ok(std::mem::replace(&mut self.geometries[index], geometry))
    }

    /// Removes and returns one geometry, shifting later geometries down.
    pub fn remove(&mut self, index: usize) -> Result<Geometry, StructureSetError> {
        self.check_index(index)?;
        let removed = self.geometries.remove(index);
        self.kinds.remove(removed.properties().owner());
        Ok(removed)
    }

    /// Replaces the positions of every geometry transactionally, in order.
    /// Other state is kept, and no replaced positions are copied.
    pub fn replace_positions(
        &mut self,
        positions: impl IntoIterator<Item = Positions>,
    ) -> Result<(), StructureSetError> {
        let count = self.geometries.len();
        let positions = positions.into_iter().collect::<Vec<_>>();
        if positions.len() != count {
            return Err(StructureSetError::GeometryCountMismatch(
                LengthMismatch::new(Countable::Geometry, count, positions.len()),
            ));
        }
        let atoms = self.topology.atom_count();
        if let Some(values) = positions.iter().find(|values| values.len() != atoms) {
            return Err(
                StructureError::Positions(Box::new(DenseArrayError::CountMismatch(
                    LengthMismatch::new(Countable::Row, atoms, values.len()),
                )))
                .into(),
            );
        }
        for (geometry, positions) in self.geometries.iter_mut().zip(positions) {
            GeometryData::replace_positions(geometry.data_mut(), positions);
        }
        Ok(())
    }

    /// Copies geometries in the requested order, sharing the topology and each
    /// geometry's state. Ranges and strides can be written as
    /// `(start..end).step_by(stride)`; duplicates and reordering are
    /// allowed. Set properties are kept.
    pub fn select(
        &self,
        indices: impl IntoIterator<Item = usize>,
    ) -> Result<Self, StructureSetError> {
        let geometries = indices
            .into_iter()
            .map(|index| {
                self.check_index(index)?;
                Ok(self.geometries[index].clone())
            })
            .collect::<Result<Vec<_>, StructureSetError>>()?;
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

    /// Publishes one induced topology subset and projects every geometry onto
    /// it, keeping each geometry's own fields: its time, step, and own
    /// properties, and the rows of the kept atoms and bonds. Set properties
    /// are dropped.
    pub fn subset(&self, selection: &AtomSelection) -> Result<Self, StructureSetError> {
        let subset = Topology::subset(self.topology.clone(), selection)?;
        let (atoms, bonds) = subset_rows(&subset);
        let geometries = self
            .geometries
            .iter()
            .map(|geometry| {
                let mut projected = geometry.projected(&atoms, &bonds)?;
                projected.keep_owner_properties(geometry);
                Ok(projected)
            })
            .collect::<Result<Vec<_>, StructureError>>()?;
        Ok(Self {
            topology: subset.shared_topology(),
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
    pub(crate) fn transform_geometries(
        &mut self,
        transforms: &[RigidTransform],
    ) -> Result<(), StructureError> {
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
            .collect::<Result<Vec<_>, StructureError>>()?;
        self.geometries = geometries;
        Ok(())
    }

    fn check_index(&self, index: usize) -> Result<(), StructureSetError> {
        if index >= self.len() {
            return Err(StructureSetError::IndexOutOfRange(IndexOutOfRange::new(
                Countable::Geometry,
                index,
                self.len(),
            )));
        }
        Ok(())
    }

    fn bind(&self, geometry: &mut Geometry) -> Result<(), StructureSetError> {
        Ok(GeometryData::bind(geometry.data_mut(), &self.topology)?)
    }

    /// Checks that the own properties of `geometry`, entering at `index` in
    /// place of a geometry with `replacing`, keep one type and unit per key.
    fn check_kinds(
        &self,
        geometry: &Geometry,
        replacing: Option<&OwnerProperties>,
        index: usize,
    ) -> Result<(), StructureSetError> {
        match self
            .kinds
            .mismatch(geometry.properties().owner(), replacing)
        {
            Some(key) => Err(StructureSetError::PropertyTypeMismatch {
                key: key.clone(),
                geometry: index,
            }),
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
            .map(|geometry| StructureView::bound(topology, geometry))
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
