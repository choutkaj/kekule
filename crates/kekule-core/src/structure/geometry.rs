//! [`Geometry`], the one owned coordinate payload of structures, structure
//! sets, and trajectory frames, and its guard [`GeometryMut`].

mod data;

pub(crate) use data::GeometryData;

use std::sync::Arc;

use crate::diagnostics::EditError;
use crate::math::{PeriodicCell, Point3, RigidTransform};
use crate::structure::properties::ScalarKinds;
use crate::structure::{GeometryProperties, GeometryPropertiesMut};
use crate::topology::{AtomIndex, EditMap, Topology};
use crate::units::{Area, Time};

use super::geometry_validation::check_property_rows;
use super::scalars::{b_factor_quantities, b_factor_quantity, canonical_b_factor};
use super::{Forces, Positions, Structure, Velocities};

/// One arrangement of a topology's atoms: positions in dense topology atom
/// order, an optional periodic cell, geometry properties, and, only when
/// stated, occupancies, B-factors, velocities, forces, a time, and an MD
/// step.
///
/// A [`Structure`] is a topology and one geometry, and reads it through
/// `Deref`; a [`StructureSet`](super::StructureSet) is a topology and many.
/// A trajectory frame is a geometry with its time and step, and a streaming
/// reader fills a caller's geometry frame by frame. Per-geometry scalars,
/// such as an energy, are the geometry's owner properties.
///
/// The geometry carries no topology. It fits one when it has a position and
/// a property row per atom of it, which its owners check.
///
/// Its state is shared storage: cloning a geometry, and therefore a set, copies
/// no coordinates. Editing a clone first copies its storage, so the other
/// holders are unaffected. An edit that fails, and one that changes nothing
/// such as clearing absent velocities or setting the same cell, keeps the
/// storage shared.
///
/// ```
/// use kekule::structure::{Positions, Geometry};
/// let geometry = Geometry::new(Positions::zeros(3));
/// let mut moved = geometry.clone();
/// assert!(moved.shares_storage_with(&geometry));
/// moved.set_occupancies(Some(vec![Some(0.5); 3]))?;
/// assert!(!moved.shares_storage_with(&geometry));
/// assert_eq!(geometry.occupancies(), None);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Geometry {
    data: Arc<GeometryData>,
}

impl Geometry {
    /// A non-periodic geometry without properties, occupancies, B-factors,
    /// velocities, forces, time, or step.
    pub fn new(positions: Positions) -> Self {
        Self::from_data(GeometryData::new(positions))
    }

    /// A structure's geometry, moved without copying; the structure's
    /// topology is dropped. See [`Structure::into_parts`].
    pub fn from_structure(structure: Structure) -> Self {
        structure.into_parts().1
    }

    /// This geometry carried through a topology edit: the [`EditMap`] that
    /// [`TopologyEditor::finish`](crate::topology::TopologyEditor::finish),
    /// [`Topology::subset`], or another edit of this geometry's topology
    /// returned.
    ///
    /// Surviving atoms keep their rows in every per-atom column (positions,
    /// occupancies, B-factors, velocities, forces, and atom properties) in
    /// their new order. The surviving added atoms take the positions of
    /// `added`, in their new order, and missing occupancies, B-factors, and
    /// properties. The cell and owner properties are kept. `topology` is the
    /// edited topology, which the result fits.
    ///
    /// ```
    /// use kekule::{math::Point3, smiles, structure::{Geometry, Positions}};
    /// use kekule::molecule::{Atom, BondOrder, Element};
    ///
    /// let topology = smiles::read("C")?;
    /// let geometry = Geometry::new(Positions::zeros(1));
    /// let mut editor = topology.edit();
    /// let carbon = topology.atom_indices().next().unwrap();
    /// let oxygen = editor.add_atom(Atom::new(Element::O))?;
    /// editor.add_bond(carbon, oxygen, BondOrder::Single)?;
    /// let (methanol, map) = editor.finish()?;
    /// let geometry = geometry.remap(&map, &methanol, &[Point3::new(0.143, 0.0, 0.0)])?;
    /// assert_eq!(geometry.atom_count(), methanol.atom_count());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch)
    /// or
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite)
    /// when the geometry does not have one position per source atom of `map`,
    /// `topology` does not have its atoms, or an added position is not finite;
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch)
    /// when `added` does not hold one position per surviving added atom; and
    /// [`EditErrorKind::AddedAtomDynamics`](crate::diagnostics::EditErrorKind::AddedAtomDynamics)
    /// when atoms are added to a geometry with velocities or forces, which have
    /// no values for them: take them off first ([`Self::take_velocities`],
    /// [`Self::take_forces`]) and set them on the result.
    pub fn remap(
        &self,
        map: &EditMap,
        topology: &Topology,
        added: &[Point3],
    ) -> Result<Self, EditError> {
        Ok(Self::from_data(self.data.remap(map, topology, added)?))
    }

    /// Returns this geometry with a periodic cell.
    #[must_use]
    pub fn with_cell(mut self, cell: PeriodicCell) -> Self {
        self.set_cell(Some(cell));
        self
    }

    /// Number of atoms, the length of every dense per-atom array of the
    /// geometry.
    pub fn atom_count(&self) -> usize {
        self.data.positions.len()
    }

    /// Whether this geometry and `other` share their storage, so
    /// that neither has copied the other's coordinates. Clones share until
    /// one of them is edited.
    pub fn shares_storage_with(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.data, &other.data)
    }

    /// Positions in dense topology atom order.
    pub fn positions(&self) -> &Positions {
        &self.data.positions
    }

    /// The periodic cell, or `None` for a non-periodic geometry.
    pub fn cell(&self) -> Option<&PeriodicCell> {
        self.data.cell.as_ref()
    }

    /// Geometry annotations: owner values plus one row per dense atom and
    /// bond.
    pub fn properties(&self) -> &GeometryProperties {
        &self.data.properties
    }

    /// Occupancy of one atom; `None` when it was never recorded or `atom` is
    /// out of range.
    pub fn occupancy(&self, atom: AtomIndex) -> Option<f64> {
        self.data.occupancies.get(atom)
    }

    /// Every occupancy in dense atom order, or `None` when none was recorded.
    pub fn occupancies(&self) -> Option<&[Option<f64>]> {
        self.data.occupancies.values()
    }

    /// Isotropic B-factor of one atom; `None` when it was never recorded or
    /// `atom` is out of range.
    pub fn b_factor(&self, atom: AtomIndex) -> Option<Area> {
        b_factor_quantity(self.data.b_factors.get(atom))
    }

    /// Every B-factor in dense atom order and square nanometers, or `None`
    /// when none was recorded.
    pub fn b_factors(&self) -> Option<&[Option<f64>]> {
        b_factor_quantities(&self.data.b_factors)
    }

    /// The simulation time, when stated.
    pub fn time(&self) -> Option<Time> {
        self.data.time
    }

    /// The MD step, when stated.
    pub fn step(&self) -> Option<u64> {
        self.data.step
    }

    /// Sets or clears the simulation time.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite)
    /// for a time that is not finite; the geometry is then unchanged.
    pub fn set_time(&mut self, time: Option<Time>) -> Result<(), EditError> {
        if time.is_some_and(|time| !time.is_finite()) {
            return Err(EditError::non_finite_time());
        }
        if self.data.time != time {
            Arc::make_mut(&mut self.data).time = time;
        }
        Ok(())
    }

    /// Sets or clears the MD step.
    pub fn set_step(&mut self, step: Option<u64>) {
        if self.data.step != step {
            Arc::make_mut(&mut self.data).step = step;
        }
    }

    /// Per-atom velocities (nm/ps), or `None` when the geometry has none.
    pub fn velocities(&self) -> Option<&Velocities> {
        self.data.velocities.as_ref()
    }

    /// Per-atom forces (kJ/(mol·nm)), or `None` when the geometry has none.
    pub fn forces(&self) -> Option<&Forces> {
        self.data.forces.as_ref()
    }

    /// Sets or clears the velocities.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch)
    /// unless there is one vector per atom.
    pub fn set_velocities(&mut self, velocities: Option<Velocities>) -> Result<(), EditError> {
        match &velocities {
            Some(values) => self.data.check_len(values.len())?,
            None if self.data.velocities.is_none() => return Ok(()),
            None => {}
        }
        Arc::make_mut(&mut self.data).velocities = velocities;
        Ok(())
    }

    /// Sets or clears the forces.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch)
    /// unless there is one vector per atom.
    pub fn set_forces(&mut self, forces: Option<Forces>) -> Result<(), EditError> {
        match &forces {
            Some(values) => self.data.check_len(values.len())?,
            None if self.data.forces.is_none() => return Ok(()),
            None => {}
        }
        Arc::make_mut(&mut self.data).forces = forces;
        Ok(())
    }

    /// Removes velocities, returning them.
    pub fn take_velocities(&mut self) -> Option<Velocities> {
        self.data.velocities.as_ref()?;
        Arc::make_mut(&mut self.data).velocities.take()
    }

    /// Removes forces, returning them.
    pub fn take_forces(&mut self) -> Option<Forces> {
        self.data.forces.as_ref()?;
        Arc::make_mut(&mut self.data).forces.take()
    }

    /// Replaces every position, in nm.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch)
    /// unless there is one position per atom, and
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite)
    /// for one that is not finite. The geometry is then unchanged.
    pub fn set_positions(&mut self, positions: &[Point3]) -> Result<(), EditError> {
        // Validate first, so that no shared array is copied for a failing edit.
        self.data.positions.validate_all(positions)?;
        self.edit(|data| data.positions.set_all(positions))
    }

    /// Sets the position of one atom, in nm.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange)
    /// when the geometry has no such atom, and
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite)
    /// for a position that is not finite.
    pub fn set_position_at(&mut self, atom: AtomIndex, position: Point3) -> Result<(), EditError> {
        self.edit(|data| data.positions.set(atom.index(), position))
    }

    /// Replaces the periodic cell; `None` makes the geometry non-periodic.
    /// Positions are not wrapped or rescaled.
    pub fn set_cell(&mut self, cell: Option<PeriodicCell>) {
        if self.data.cell != cell {
            Arc::make_mut(&mut self.data).cell = cell;
        }
    }

    /// Replaces the geometry properties, for example with those of another
    /// geometry of the same topology.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch)
    /// unless they have one row per atom.
    pub fn set_properties(&mut self, properties: GeometryProperties) -> Result<(), EditError> {
        check_property_rows(self.data.positions.len(), &properties)?;
        Arc::make_mut(&mut self.data).properties = properties;
        Ok(())
    }

    /// Length-preserving mutable access to geometry annotations. A shared
    /// geometry is copied when the guard is taken.
    pub fn properties_mut(&mut self) -> GeometryPropertiesMut<'_> {
        GeometryPropertiesMut::new(&mut Arc::make_mut(&mut self.data).properties)
    }

    /// Sets or clears the occupancy of one atom.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange)
    /// when the geometry has no such atom, and
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite)
    /// for a value that is not finite.
    pub fn set_occupancy(&mut self, atom: AtomIndex, value: Option<f64>) -> Result<(), EditError> {
        self.edit(|data| {
            let len = data.positions.len();
            data.occupancies.set(atom, len, value)
        })
    }

    /// Replaces every occupancy, in dense atom order, or clears them all.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch)
    /// unless there is one value per atom, and
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite)
    /// for a value that is not finite.
    pub fn set_occupancies(&mut self, values: Option<Vec<Option<f64>>>) -> Result<(), EditError> {
        self.edit(|data| {
            let len = data.positions.len();
            data.occupancies.replace(len, values)
        })
    }

    /// Sets or clears the isotropic B-factor of one atom.
    ///
    /// # Errors
    ///
    /// As [`Self::set_occupancy`].
    pub fn set_b_factor(&mut self, atom: AtomIndex, value: Option<Area>) -> Result<(), EditError> {
        let value = canonical_b_factor(value);
        self.edit(|data| {
            let len = data.positions.len();
            data.b_factors.set(atom, len, value)
        })
    }

    /// Replaces every B-factor, in nm² and dense atom order, or clears them
    /// all.
    ///
    /// # Errors
    ///
    /// As [`Self::set_occupancies`].
    pub fn set_b_factors(&mut self, values: Option<Vec<Option<f64>>>) -> Result<(), EditError> {
        self.edit(|data| {
            let len = data.positions.len();
            data.b_factors.replace(len, values)
        })
    }

    /// Moves the whole geometry. The cell moves with the positions, so every
    /// atom keeps its fractional coordinates; velocities and forces rotate.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite)
    /// when a moved vector, and
    /// [`EditErrorKind::Cell`](crate::diagnostics::EditErrorKind::Cell) when
    /// the moved cell, leaves the range of `f64`. The geometry is then
    /// unchanged.
    pub fn apply_rigid_transform(&mut self, transform: &RigidTransform) -> Result<(), EditError> {
        self.data = Arc::new(self.data.transformed(*transform)?);
        Ok(())
    }

    /// Runs an edit that changes nothing when it fails. A shared state is
    /// edited as a copy that replaces it only on success, so a failed edit
    /// keeps the state shared.
    fn edit<R>(
        &mut self,
        edit: impl FnOnce(&mut GeometryData) -> Result<R, EditError>,
    ) -> Result<R, EditError> {
        if let Some(owned) = Arc::get_mut(&mut self.data) {
            return edit(owned);
        }
        let mut copy = GeometryData::clone(&self.data);
        let result = edit(&mut copy)?;
        self.data = Arc::new(copy);
        Ok(result)
    }
}

/// Dimension-preserving mutable access to a geometry its owner keeps fitting
/// a topology: the geometry of a [`Structure`]
/// ([`Structure::geometry_mut`]) or of a
/// [`StructureSet`](super::StructureSet) ([`super::StructureSet::get_mut`]).
///
/// Reads use `Deref`. There is deliberately no `DerefMut`, so no edit changes
/// the atom count; replace a whole geometry through its owner, such as
/// [`super::StructureSet::replace`] or [`Structure::from_parts`].
///
/// A geometry of a set keeps each of its own property keys at the one type
/// the key has in the other geometries of the set.
#[derive(Debug)]
pub struct GeometryMut<'a> {
    geometry: &'a mut Geometry,
    kinds: Option<&'a mut ScalarKinds>,
}

impl<'a> GeometryMut<'a> {
    pub(crate) fn new(geometry: &'a mut Geometry) -> Self {
        Self {
            geometry,
            kinds: None,
        }
    }

    /// A geometry of a set whose own property keys keep `kinds`.
    pub(crate) fn in_set(geometry: &'a mut Geometry, kinds: &'a mut ScalarKinds) -> Self {
        Self {
            geometry,
            kinds: Some(kinds),
        }
    }
}

impl std::ops::Deref for GeometryMut<'_> {
    type Target = Geometry;

    fn deref(&self) -> &Self::Target {
        self.geometry
    }
}

impl GeometryMut<'_> {
    /// Sets or clears the time; see [`Geometry::set_time`].
    ///
    /// # Errors
    ///
    /// Those of [`Geometry::set_time`].
    pub fn set_time(&mut self, time: Option<Time>) -> Result<(), EditError> {
        self.geometry.set_time(time)
    }

    /// Sets or clears the MD step; see [`Geometry::set_step`].
    pub fn set_step(&mut self, step: Option<u64>) {
        self.geometry.set_step(step);
    }

    /// Sets or clears velocities; see [`Geometry::set_velocities`].
    ///
    /// # Errors
    ///
    /// Those of [`Geometry::set_velocities`].
    pub fn set_velocities(&mut self, velocities: Option<Velocities>) -> Result<(), EditError> {
        self.geometry.set_velocities(velocities)
    }

    /// Sets or clears forces; see [`Geometry::set_forces`].
    ///
    /// # Errors
    ///
    /// Those of [`Geometry::set_forces`].
    pub fn set_forces(&mut self, forces: Option<Forces>) -> Result<(), EditError> {
        self.geometry.set_forces(forces)
    }

    /// Removes velocities, returning them.
    pub fn take_velocities(&mut self) -> Option<Velocities> {
        self.geometry.take_velocities()
    }

    /// Removes forces, returning them.
    pub fn take_forces(&mut self) -> Option<Forces> {
        self.geometry.take_forces()
    }

    /// Moves the whole geometry; see [`Geometry::apply_rigid_transform`].
    ///
    /// # Errors
    ///
    /// Those of [`Geometry::apply_rigid_transform`].
    pub fn apply_rigid_transform(&mut self, transform: &RigidTransform) -> Result<(), EditError> {
        self.geometry.apply_rigid_transform(transform)
    }

    /// Replaces every position; see [`Geometry::set_positions`].
    ///
    /// # Errors
    ///
    /// Those of [`Geometry::set_positions`].
    pub fn set_positions(&mut self, positions: &[Point3]) -> Result<(), EditError> {
        self.geometry.set_positions(positions)
    }

    /// Sets one position; see [`Geometry::set_position_at`].
    ///
    /// # Errors
    ///
    /// Those of [`Geometry::set_position_at`].
    pub fn set_position_at(&mut self, atom: AtomIndex, position: Point3) -> Result<(), EditError> {
        self.geometry.set_position_at(atom, position)
    }

    /// Replaces the periodic cell; see [`Geometry::set_cell`].
    pub fn set_cell(&mut self, cell: Option<PeriodicCell>) {
        self.geometry.set_cell(cell);
    }

    /// Replaces every geometry annotation; see [`Geometry::set_properties`].
    ///
    /// # Errors
    ///
    /// Those of [`Geometry::set_properties`], and, in a set,
    /// [`EditErrorKind::SetPropertyTypeMismatch`](crate::diagnostics::EditErrorKind::SetPropertyTypeMismatch)
    /// for an own value of another type than the key has in the other
    /// geometries; nothing changes.
    pub fn set_properties(&mut self, properties: GeometryProperties) -> Result<(), EditError> {
        if let Some(kinds) = self.kinds.as_deref()
            && let Some(key) =
                kinds.mismatch(properties.owner(), Some(self.geometry.properties().owner()))
        {
            return Err(EditError::set_property_type_mismatch(key));
        }
        let previous = self.geometry.properties().owner().clone();
        self.geometry.set_properties(properties)?;
        if let Some(kinds) = self.kinds.as_deref_mut() {
            kinds.remove(&previous);
            kinds.add(self.geometry.properties().owner());
        }
        Ok(())
    }

    /// Length-preserving mutable access to geometry annotations; see
    /// [`Geometry::properties_mut`]. In a set, its own values keep one type
    /// per key across the set.
    pub fn properties_mut(&mut self) -> GeometryPropertiesMut<'_> {
        GeometryPropertiesMut::in_set(
            &mut Arc::make_mut(&mut self.geometry.data).properties,
            self.kinds.as_deref_mut(),
        )
    }

    /// Sets or clears one occupancy; see [`Geometry::set_occupancy`].
    ///
    /// # Errors
    ///
    /// Those of [`Geometry::set_occupancy`].
    pub fn set_occupancy(&mut self, atom: AtomIndex, value: Option<f64>) -> Result<(), EditError> {
        self.geometry.set_occupancy(atom, value)
    }

    /// Replaces or clears every occupancy; see [`Geometry::set_occupancies`].
    ///
    /// # Errors
    ///
    /// Those of [`Geometry::set_occupancies`].
    pub fn set_occupancies(&mut self, values: Option<Vec<Option<f64>>>) -> Result<(), EditError> {
        self.geometry.set_occupancies(values)
    }

    /// Sets or clears one B-factor; see [`Geometry::set_b_factor`].
    ///
    /// # Errors
    ///
    /// Those of [`Geometry::set_b_factor`].
    pub fn set_b_factor(&mut self, atom: AtomIndex, value: Option<Area>) -> Result<(), EditError> {
        self.geometry.set_b_factor(atom, value)
    }

    /// Replaces or clears every B-factor; see [`Geometry::set_b_factors`].
    ///
    /// # Errors
    ///
    /// Those of [`Geometry::set_b_factors`].
    pub fn set_b_factors(&mut self, values: Option<Vec<Option<f64>>>) -> Result<(), EditError> {
        self.geometry.set_b_factors(values)
    }
}
