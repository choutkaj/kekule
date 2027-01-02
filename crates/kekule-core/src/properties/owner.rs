//! Properties of an owner as a whole.

use super::PropertyValue;
use crate::diagnostics::EditError;
use std::collections::BTreeMap;

/// Owner-level scalar annotations, keyed deterministically.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct OwnerProperties {
    pub(super) values: BTreeMap<String, PropertyValue>,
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
    pub fn get(&self, key: &str) -> Option<&PropertyValue> {
        self.values.get(key)
    }

    /// Values in deterministic key order.
    pub fn iter(
        &self,
    ) -> impl ExactSizeIterator<Item = (&str, &PropertyValue)> + DoubleEndedIterator {
        self.values.iter().map(|(key, value)| (key.as_str(), value))
    }

    /// Keys in deterministic order.
    pub fn keys(&self) -> impl ExactSizeIterator<Item = &str> + DoubleEndedIterator {
        self.values.keys().map(String::as_str)
    }

    /// Inserts a validated value, returning the one it replaces. Any string
    /// is a key. Unlike a table column, an owner value may change type on
    /// replacement.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite)
    /// with `index: None` for a NaN or infinite real value; nothing is stored.
    pub fn insert(
        &mut self,
        key: impl Into<String>,
        value: PropertyValue,
    ) -> Result<Option<PropertyValue>, EditError> {
        value.validate()?;
        Ok(self.values.insert(key.into(), value))
    }

    /// Removes and returns the value under `key`, if present.
    pub fn remove(&mut self, key: &str) -> Option<PropertyValue> {
        self.values.remove(key)
    }

    /// Removes every value.
    pub fn clear(&mut self) {
        self.values.clear();
    }
}
