//! Annotations of a geometry.
use std::collections::BTreeMap;

use crate::diagnostics::{Countable, LengthMismatch};
use crate::properties::{
    LiveRows, OwnerProperties, PropertyError, PropertyKey, PropertyTable, PropertyTableMut,
    PropertyUnit, PropertyValue, RawPropertyTable,
};
use crate::topology::{TopologyAtomIndex, TopologyBondIndex};

/// The type of a geometry's own property value, a real's with its unit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ScalarKind {
    Bool,
    Int,
    String,
    Real(PropertyUnit),
}

impl ScalarKind {
    fn of(value: &PropertyValue) -> Self {
        match value {
            PropertyValue::Bool(_) => Self::Bool,
            PropertyValue::Int(_) => Self::Int,
            PropertyValue::String(_) => Self::String,
            PropertyValue::Real { unit, .. } => Self::Real(*unit),
        }
    }
}

/// The one type and unit of each own property key of the geometries of a
/// structure set, with the number of geometries that have it.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct ScalarKinds {
    kinds: BTreeMap<PropertyKey, (ScalarKind, usize)>,
}

impl ScalarKinds {
    /// Whether `value` fits `key` in a geometry that holds `current` under
    /// it: its key is new, of the same type and unit, or held by that
    /// geometry alone.
    fn allows(&self, key: &PropertyKey, value: &PropertyValue, current: bool) -> bool {
        self.kinds
            .get(key)
            .is_none_or(|(kind, count)| *kind == ScalarKind::of(value) || (*count == 1 && current))
    }

    /// The first key of `owner` that does not fit a geometry that holds
    /// `replacing`.
    pub(crate) fn mismatch<'a>(
        &self,
        owner: &'a OwnerProperties,
        replacing: Option<&OwnerProperties>,
    ) -> Option<&'a PropertyKey> {
        owner.iter().find_map(|(key, value)| {
            let current = replacing.is_some_and(|replacing| replacing.get(key).is_some());
            (!self.allows(key, value, current)).then_some(key)
        })
    }

    fn add_value(&mut self, key: &PropertyKey, value: &PropertyValue) {
        let entry = self
            .kinds
            .entry(key.clone())
            .or_insert((ScalarKind::of(value), 0));
        entry.0 = ScalarKind::of(value);
        entry.1 += 1;
    }

    fn remove_value(&mut self, key: &PropertyKey) {
        if let Some(entry) = self.kinds.get_mut(key) {
            entry.1 -= 1;
            if entry.1 == 0 {
                self.kinds.remove(key);
            }
        }
    }

    /// Counts the values of a geometry that enters the set.
    pub(crate) fn add(&mut self, owner: &OwnerProperties) {
        for (key, value) in owner.iter() {
            self.add_value(key, value);
        }
    }

    /// Forgets the values of a geometry that leaves the set.
    pub(crate) fn remove(&mut self, owner: &OwnerProperties) {
        for key in owner.keys() {
            self.remove_value(key);
        }
    }
}

/// Mutable access to a geometry's own property values. Of a geometry of a
/// structure set, it keeps each key at one type and unit across the set.
#[derive(Debug)]
pub struct OwnerPropertiesMut<'a> {
    owner: &'a mut OwnerProperties,
    kinds: Option<&'a mut ScalarKinds>,
}

impl std::ops::Deref for OwnerPropertiesMut<'_> {
    type Target = OwnerProperties;

    fn deref(&self) -> &Self::Target {
        self.owner
    }
}

impl OwnerPropertiesMut<'_> {
    /// Inserts a validated value, returning the one it replaces. The value
    /// may change type or unit only where no other geometry of the set has
    /// the key.
    ///
    /// # Errors
    ///
    /// [`PropertyError::NonFiniteValue`] for a NaN or infinite real, and
    /// [`PropertyError::SetTypeMismatch`] for a value of another type or
    /// unit than the key has in the other geometries of the set; nothing
    /// is stored.
    pub fn insert(
        &mut self,
        key: PropertyKey,
        value: PropertyValue,
    ) -> Result<Option<PropertyValue>, PropertyError> {
        let Some(kinds) = self.kinds.as_deref_mut() else {
            return self.owner.insert(key, value);
        };
        if !kinds.allows(&key, &value, self.owner.get(&key).is_some()) {
            return Err(PropertyError::SetTypeMismatch { key });
        }
        let previous = self.owner.insert(key.clone(), value)?;
        if previous.is_some() {
            kinds.remove_value(&key);
        }
        let stored = self.owner.get(&key).expect("the value was just stored");
        kinds.add_value(&key, stored);
        Ok(previous)
    }

    /// Removes and returns the value under `key`, if present.
    pub fn remove(&mut self, key: &PropertyKey) -> Option<PropertyValue> {
        let removed = self.owner.remove(key);
        if let (Some(_), Some(kinds)) = (&removed, self.kinds.as_deref_mut()) {
            kinds.remove_value(key);
        }
        removed
    }

    /// Removes every value.
    pub fn clear(&mut self) {
        if let Some(kinds) = self.kinds.as_deref_mut() {
            kinds.remove(self.owner);
        }
        self.owner.clear();
    }
}

/// Coordinate-dependent annotations of one structure: owner values plus one
/// row per topology atom and bond, in dense topology order.
///
/// A detached structure payload has atom rows only; bond rows are allocated
/// when the payload is bound to a topology.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct GeometryProperties {
    owner: OwnerProperties,
    atoms: PropertyTable<TopologyAtomIndex>,
    bonds: PropertyTable<TopologyBondIndex>,
}

impl GeometryProperties {
    pub(crate) fn new(atoms: usize) -> Self {
        Self {
            owner: OwnerProperties::new(),
            atoms: PropertyTable::new(atoms),
            bonds: PropertyTable::new(0),
        }
    }

    /// Owner-level values.
    pub fn owner(&self) -> &OwnerProperties {
        &self.owner
    }

    /// One row per topology atom, addressed by its dense [`TopologyAtomIndex`].
    pub fn atoms(&self) -> &PropertyTable<TopologyAtomIndex> {
        &self.atoms
    }

    /// One row per topology bond, addressed by its dense
    /// [`TopologyBondIndex`]; empty until a detached payload is bound to a
    /// topology.
    pub fn bonds(&self) -> &PropertyTable<TopologyBondIndex> {
        &self.bonds
    }

    /// Whether no owner value and no column is stored.
    pub fn is_empty(&self) -> bool {
        self.owner.is_empty() && !self.atoms.has_data() && !self.bonds.has_data()
    }

    pub(crate) fn owner_mut(&mut self) -> &mut OwnerProperties {
        &mut self.owner
    }

    /// Whether bond rows can be bound to a topology with `bond_count` bonds:
    /// either they already match or none were allocated yet.
    pub(crate) fn validate_bond_rows(&self, bond_count: usize) -> Result<(), PropertyError> {
        if self.bonds.len() == bond_count || self.bonds.is_empty() {
            return Ok(());
        }
        Err(PropertyError::LengthMismatch(LengthMismatch::new(
            Countable::Value,
            bond_count,
            self.bonds.len(),
        )))
    }

    /// Allocates bond rows after [`Self::validate_bond_rows`] succeeded.
    pub(crate) fn bind_bond_rows(&mut self, bond_count: usize) {
        debug_assert!(self.validate_bond_rows(bond_count).is_ok());
        self.bonds.raw_mut().resize_missing(bond_count);
    }

    pub(crate) fn atoms_raw_mut(&mut self) -> &mut RawPropertyTable {
        self.atoms.raw_mut()
    }

    pub(crate) fn bonds_raw_mut(&mut self) -> &mut RawPropertyTable {
        self.bonds.raw_mut()
    }

    /// Whether the atom and bond tables take the rows of `source`'s, which
    /// has a row for each of `atoms` and `bonds`; see
    /// [`RawPropertyTable::accepts_rows_of`].
    pub(crate) fn accepts_rows_of(&self, source: &Self, atoms: usize, bonds: usize) -> bool {
        source.atoms.len() == atoms
            && source.bonds.len() == bonds
            && self.atoms.raw().accepts_rows_of(source.atoms.raw())
            && self.bonds.raw().accepts_rows_of(source.bonds.raw())
    }

    // Typed tables, for the guards of an editing draft.
    pub(crate) fn atom_table_mut(&mut self) -> &mut PropertyTable<TopologyAtomIndex> {
        &mut self.atoms
    }
    pub(crate) fn bond_table_mut(&mut self) -> &mut PropertyTable<TopologyBondIndex> {
        &mut self.bonds
    }

    /// Grows staged rows with missing values.
    pub(crate) fn resize(&mut self, atoms: usize, bonds: usize) {
        self.atoms.raw_mut().resize_missing(atoms);
        self.bonds.raw_mut().resize_missing(bonds);
    }

    /// Reorders atom rows; `previous[new]` is the old row.
    pub(crate) fn reorder_atoms(&mut self, previous: &[usize]) -> Result<(), PropertyError> {
        self.atoms = PropertyTable::from_raw(self.atoms.raw().select_indices(previous)?);
        Ok(())
    }

    /// Projects atom and bond rows; owner values are dropped because the
    /// projected structure is a new owner.
    pub(crate) fn project(&self, atoms: &[usize], bonds: &[usize]) -> Result<Self, PropertyError> {
        let bonds = if self.bonds.is_empty() {
            RawPropertyTable::new(0)
        } else {
            self.bonds.raw().select_indices(bonds)?
        };
        Ok(Self {
            owner: OwnerProperties::new(),
            atoms: PropertyTable::from_raw(self.atoms.raw().select_indices(atoms)?),
            bonds: PropertyTable::from_raw(bonds),
        })
    }
}

/// Length-preserving mutable access to [`GeometryProperties`].
#[derive(Debug)]
pub struct GeometryPropertiesMut<'a> {
    properties: &'a mut GeometryProperties,
    kinds: Option<&'a mut ScalarKinds>,
}

impl std::ops::Deref for GeometryPropertiesMut<'_> {
    type Target = GeometryProperties;

    fn deref(&self) -> &Self::Target {
        self.properties
    }
}

impl<'a> GeometryPropertiesMut<'a> {
    pub(crate) fn new(properties: &'a mut GeometryProperties) -> Self {
        Self {
            properties,
            kinds: None,
        }
    }

    /// The properties of a geometry of a structure set, whose own values
    /// keep `kinds`.
    pub(crate) fn in_set(
        properties: &'a mut GeometryProperties,
        kinds: Option<&'a mut ScalarKinds>,
    ) -> Self {
        Self { properties, kinds }
    }

    /// Mutable own values of the geometry.
    pub fn owner_mut(&mut self) -> OwnerPropertiesMut<'_> {
        OwnerPropertiesMut {
            owner: &mut self.properties.owner,
            kinds: self.kinds.as_deref_mut(),
        }
    }

    /// Mutable topology-atom columns.
    pub fn atoms_mut(&mut self) -> PropertyTableMut<'_, TopologyAtomIndex> {
        PropertyTableMut::new(&mut self.properties.atoms, LiveRows::All, None)
    }

    /// Mutable topology-bond columns.
    pub fn bonds_mut(&mut self) -> PropertyTableMut<'_, TopologyBondIndex> {
        PropertyTableMut::new(&mut self.properties.bonds, LiveRows::All, None)
    }

    /// Removes every owner value and column, keeping row counts.
    pub fn clear(&mut self) {
        self.owner_mut().clear();
        self.properties.atoms.raw_mut().clear_columns();
        self.properties.bonds.raw_mut().clear_columns();
    }
}

#[cfg(test)]
mod tests;
