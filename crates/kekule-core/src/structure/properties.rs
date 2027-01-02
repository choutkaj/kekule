//! Annotations of a geometry.
use crate::diagnostics::EditError;
use std::collections::BTreeMap;

use crate::properties::{OwnerProperties, PropertyTable, PropertyTableMut, PropertyValue};
use crate::topology::AtomIndex;

/// The type of a geometry's own property value.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ScalarKind {
    Bool,
    Int,
    String,
    Real,
}

impl ScalarKind {
    fn of(value: &PropertyValue) -> Self {
        match value {
            PropertyValue::Bool(_) => Self::Bool,
            PropertyValue::Int(_) => Self::Int,
            PropertyValue::String(_) => Self::String,
            PropertyValue::Real(_) => Self::Real,
        }
    }
}

/// The one type of each own property key of the geometries of a
/// structure set, with the number of geometries that have it.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct ScalarKinds {
    kinds: BTreeMap<String, (ScalarKind, usize)>,
}

impl ScalarKinds {
    /// Whether `value` fits `key` in a geometry that holds `current` under
    /// it: its key is new, of the same type, or held by that
    /// geometry alone.
    fn allows(&self, key: &str, value: &PropertyValue, current: bool) -> bool {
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
    ) -> Option<&'a str> {
        owner.iter().find_map(|(key, value)| {
            let current = replacing.is_some_and(|replacing| replacing.get(key).is_some());
            (!self.allows(key, value, current)).then_some(key)
        })
    }

    fn add_value(&mut self, key: &str, value: &PropertyValue) {
        let entry = self
            .kinds
            .entry(key.to_owned())
            .or_insert((ScalarKind::of(value), 0));
        entry.0 = ScalarKind::of(value);
        entry.1 += 1;
    }

    fn remove_value(&mut self, key: &str) {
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
/// structure set, it keeps each key at one type across the set.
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
    /// Inserts a validated value, returning the one it replaces. Any string
    /// is a key. The value may change type only where no other geometry of
    /// the set has the key.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite)
    /// for a NaN or infinite real, and
    /// [`EditErrorKind::SetPropertyTypeMismatch`](crate::diagnostics::EditErrorKind::SetPropertyTypeMismatch)
    /// for a value of another type than the key has in the other geometries of
    /// the set; nothing is stored.
    pub fn insert(
        &mut self,
        key: impl Into<String>,
        value: PropertyValue,
    ) -> Result<Option<PropertyValue>, EditError> {
        let key = key.into();
        let Some(kinds) = self.kinds.as_deref_mut() else {
            return self.owner.insert(key, value);
        };
        if !kinds.allows(&key, &value, self.owner.get(&key).is_some()) {
            return Err(EditError::set_property_type_mismatch(&key));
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
    pub fn remove(&mut self, key: &str) -> Option<PropertyValue> {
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

/// Annotations of one geometry: scalars, such as a frame's energy, plus one
/// row per atom in dense topology order.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct GeometryProperties {
    owner: OwnerProperties,
    atoms: PropertyTable<AtomIndex>,
}

impl GeometryProperties {
    pub(crate) fn new(atoms: usize) -> Self {
        Self {
            owner: OwnerProperties::new(),
            atoms: PropertyTable::new(atoms),
        }
    }

    /// Scalars of the geometry as a whole.
    pub fn owner(&self) -> &OwnerProperties {
        &self.owner
    }

    /// One row per atom.
    pub fn atoms(&self) -> &PropertyTable<AtomIndex> {
        &self.atoms
    }

    /// Whether no scalar and no column is stored.
    pub fn is_empty(&self) -> bool {
        self.owner.is_empty() && !self.atoms.has_data()
    }

    #[doc(hidden)]
    pub fn owner_mut(&mut self) -> &mut OwnerProperties {
        &mut self.owner
    }

    #[doc(hidden)]
    pub fn atoms_mut(&mut self) -> &mut PropertyTable<AtomIndex> {
        &mut self.atoms
    }

    /// One atom row per entry of `atoms`: the source row it names, or
    /// missing. Scalars are kept.
    pub(crate) fn remap(&self, atoms: &[Option<usize>]) -> Result<Self, EditError> {
        Ok(Self {
            owner: self.owner.clone(),
            atoms: self.atoms.select_optional_indices(atoms)?,
        })
    }
}

/// Writes to [`GeometryProperties`] that keep the row count.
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

    /// Mutable scalars of the geometry.
    pub fn owner_mut(&mut self) -> OwnerPropertiesMut<'_> {
        OwnerPropertiesMut {
            owner: &mut self.properties.owner,
            kinds: self.kinds.as_deref_mut(),
        }
    }

    /// Mutable atom columns.
    pub fn atoms_mut(&mut self) -> PropertyTableMut<'_, AtomIndex> {
        PropertyTableMut::new(&mut self.properties.atoms)
    }

    /// Removes every scalar and column, keeping the row count.
    pub fn clear(&mut self) {
        self.owner_mut().clear();
        self.properties.atoms.clear();
    }
}

#[cfg(test)]
mod tests;
