//! Properties of an owner as a whole.

use super::{PropertyKey, PropertyValue};
use crate::diagnostics::EditError;
use std::collections::BTreeMap;

/// Owner-level scalar annotations, keyed deterministically.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct OwnerProperties {
    pub(super) values: BTreeMap<PropertyKey, PropertyValue>,
}

impl OwnerProperties {
    /// An empty set of owner values.
    pub fn new() -> Self {
        Self::default()
    }

    /// The number of stored values.
    pub fn len(&self) -> usize {
        self.values.len()
    }

    /// Whether no value is stored.
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    /// The value stored under `key`, if any.
    pub fn get(&self, key: &PropertyKey) -> Option<&PropertyValue> {
        self.values.get(key)
    }

    /// Values in deterministic key order.
    pub fn iter(
        &self,
    ) -> impl ExactSizeIterator<Item = (&PropertyKey, &PropertyValue)> + DoubleEndedIterator {
        self.values.iter()
    }

    /// Keys in deterministic order.
    pub fn keys(&self) -> impl ExactSizeIterator<Item = &PropertyKey> + DoubleEndedIterator {
        self.values.keys()
    }

    /// Inserts a validated value, returning the one it replaces. Unlike a
    /// table column, an owner value may change type or unit on replacement.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite) with `index: None` for a NaN or
    /// infinite real value; nothing is stored.
    pub fn insert(
        &mut self,
        key: PropertyKey,
        value: PropertyValue,
    ) -> Result<Option<PropertyValue>, EditError> {
        value.validate()?;
        Ok(self.values.insert(key, value))
    }

    /// Removes and returns the value under `key`, if present.
    pub fn remove(&mut self, key: &PropertyKey) -> Option<PropertyValue> {
        self.values.remove(key)
    }

    /// Removes every value.
    pub fn clear(&mut self) {
        self.values.clear();
    }
}
