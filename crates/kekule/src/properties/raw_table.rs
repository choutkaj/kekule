//! The untyped storage of one property table.

use super::{PropertyColumn, PropertyError, PropertyKey, PropertyValue, PropertyValueRef};
use crate::failure::{Countable, IndexOutOfRange, LengthMismatch};
use std::collections::BTreeMap;

/// Untyped row storage shared by every typed [`PropertyTable`].
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct RawPropertyTable {
    pub(super) len: usize,
    pub(super) columns: BTreeMap<PropertyKey, PropertyColumn>,
    pub(super) populated: BTreeMap<PropertyKey, usize>,
}

impl RawPropertyTable {
    pub(crate) fn new(len: usize) -> Self {
        Self {
            len,
            columns: BTreeMap::new(),
            populated: BTreeMap::new(),
        }
    }

    pub(crate) fn len(&self) -> usize {
        self.len
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.len == 0
    }

    pub(crate) fn has_data(&self) -> bool {
        !self.columns.is_empty()
    }

    pub(crate) fn row_has_data(&self, index: usize) -> Result<bool, PropertyError> {
        self.validate_index(index)?;
        Ok(self
            .columns
            .values()
            .any(|column| column.is_populated_at(index)))
    }

    pub(crate) fn get(&self, key: &PropertyKey) -> Option<&PropertyColumn> {
        self.columns.get(key)
    }

    pub(crate) fn iter(
        &self,
    ) -> impl ExactSizeIterator<Item = (&PropertyKey, &PropertyColumn)> + DoubleEndedIterator {
        self.columns.iter()
    }

    /// Inserts or replaces a complete column transactionally.
    ///
    /// Replacing a real column preserves its existing storage unit and converts
    /// compatible input values into it. An all-missing input removes the key.
    pub(crate) fn insert(
        &mut self,
        key: PropertyKey,
        column: PropertyColumn,
    ) -> Result<Option<PropertyColumn>, PropertyError> {
        self.insert_validated(key, column)
    }

    pub(super) fn insert_validated(
        &mut self,
        key: PropertyKey,
        mut column: PropertyColumn,
    ) -> Result<Option<PropertyColumn>, PropertyError> {
        if column.len() != self.len {
            return Err(PropertyError::LengthMismatch(LengthMismatch::new(
                Countable::Value,
                self.len,
                column.len(),
            )));
        }
        column.validate()?;
        if column.is_all_missing() {
            self.populated.remove(&key);
            return Ok(self.columns.remove(&key));
        }
        if let Some(PropertyColumn::Real { unit, .. }) = self.columns.get(&key) {
            column = match column {
                PropertyColumn::Real { .. } => column.converted_to(*unit)?,
                _ => return Err(PropertyError::TypeMismatch { key }),
            };
        } else if let Some(existing) = self.columns.get(&key) {
            if std::mem::discriminant(existing) != std::mem::discriminant(&column) {
                return Err(PropertyError::TypeMismatch { key });
            }
        }
        let populated = column.populated_len();
        self.populated.insert(key.clone(), populated);
        Ok(self.columns.insert(key, column))
    }

    pub(crate) fn remove(&mut self, key: &PropertyKey) -> Option<PropertyColumn> {
        self.populated.remove(key);
        self.columns.remove(key)
    }

    /// Stages one column for a transactional sequence of ordinary cell updates.
    /// Other columns are not copied. Commit only after every update succeeds.
    pub(crate) fn stage_column(&self, key: &PropertyKey) -> Self {
        let mut staged = Self::new(self.len);
        if let Some(column) = self.columns.get(key) {
            staged.columns.insert(key.clone(), column.clone());
            staged.populated.insert(key.clone(), self.populated[key]);
        }
        staged
    }

    /// Installs the final staged column, preserving its exact stored values.
    /// A sequence may clear a column and recreate it with a new type or unit.
    pub(crate) fn commit_column(&mut self, key: PropertyKey, mut staged: Self) {
        debug_assert_eq!(self.len, staged.len);
        self.remove(&key);
        if let Some(column) = staged.columns.remove(&key) {
            let populated = staged.populated.remove(&key).expect("staged column count");
            self.populated.insert(key.clone(), populated);
            self.columns.insert(key, column);
        }
    }

    pub(crate) fn value(
        &self,
        key: &PropertyKey,
        index: usize,
    ) -> Result<Option<PropertyValue>, PropertyError> {
        self.value_ref(key, index)
            .map(|value| value.map(PropertyValueRef::to_value))
    }

    /// Borrows one property cell without allocating.
    ///
    /// Missing keys and missing cells return `None`; an invalid row is an error
    /// even when the key is absent.
    pub(crate) fn value_ref(
        &self,
        key: &PropertyKey,
        index: usize,
    ) -> Result<Option<PropertyValueRef<'_>>, PropertyError> {
        self.validate_index(index)?;
        self.columns
            .get(key)
            .map(|column| column.value_ref(index))
            .transpose()
            .map(Option::flatten)
    }

    /// Sets or clears one cell transactionally, removing an all-missing column.
    pub(crate) fn set_value(
        &mut self,
        key: PropertyKey,
        index: usize,
        value: Option<PropertyValue>,
    ) -> Result<(), PropertyError> {
        self.set_value_validated(key, index, value)
    }

    pub(super) fn set_value_validated(
        &mut self,
        key: PropertyKey,
        index: usize,
        value: Option<PropertyValue>,
    ) -> Result<(), PropertyError> {
        self.validate_index(index)?;
        if let Some(value) = &value {
            value.validate()?;
        }
        let Some(column) = self.columns.get(&key) else {
            let Some(value) = value else {
                return Ok(());
            };
            let mut column = match &value {
                PropertyValue::Bool(_) => PropertyColumn::Bool(vec![None; self.len]),
                PropertyValue::Int(_) => PropertyColumn::Int(vec![None; self.len]),
                PropertyValue::Real { unit, .. } => PropertyColumn::Real {
                    unit: *unit,
                    values: vec![None; self.len],
                },
                PropertyValue::String(_) => PropertyColumn::String(vec![None; self.len]),
            };
            assign_value(&mut column, index, Some(value));
            self.populated.insert(key.clone(), 1);
            self.columns.insert(key, column);
            return Ok(());
        };

        let value = validate_value_for_column(column, &key, index, value)?;
        let was_populated = column.is_populated_at(index);
        let will_be_populated = value.is_some();
        let column = self
            .columns
            .get_mut(&key)
            .expect("validated property column must remain present");
        assign_value(column, index, value);

        let populated = self
            .populated
            .get_mut(&key)
            .expect("published property column must have a populated count");
        match (was_populated, will_be_populated) {
            (false, true) => *populated += 1,
            (true, false) => *populated -= 1,
            _ => {}
        }
        if *populated == 0 {
            self.populated.remove(&key);
            self.columns.remove(&key);
        }
        Ok(())
    }

    pub(crate) fn select_indices(&self, indices: &[usize]) -> Result<Self, PropertyError> {
        for index in indices {
            self.validate_index(*index)?;
        }
        let columns: BTreeMap<_, _> = self
            .columns
            .iter()
            .filter_map(|(key, column)| {
                let selected = column.select_indices(indices);
                (!selected.is_all_missing()).then(|| (key.clone(), selected))
            })
            .collect();
        let populated = columns
            .iter()
            .map(|(key, column)| (key.clone(), column.populated_len()))
            .collect();
        Ok(Self {
            len: indices.len(),
            columns,
            populated,
        })
    }

    pub(crate) fn select_optional_indices(
        &self,
        indices: &[Option<usize>],
    ) -> Result<Self, PropertyError> {
        for index in indices.iter().flatten() {
            self.validate_index(*index)?;
        }
        let columns: BTreeMap<_, _> = self
            .columns
            .iter()
            .filter_map(|(key, column)| {
                let selected = column.select_optional_indices(indices);
                (!selected.is_all_missing()).then(|| (key.clone(), selected))
            })
            .collect();
        let populated = columns
            .iter()
            .map(|(key, column)| (key.clone(), column.populated_len()))
            .collect();
        Ok(Self {
            len: indices.len(),
            columns,
            populated,
        })
    }

    pub(crate) fn clear_columns(&mut self) {
        self.columns.clear();
        self.populated.clear();
    }

    /// Removes row `index` (checked by the caller), shifting later rows down
    /// and dropping a column left without values.
    pub(crate) fn remove_row(&mut self, index: usize) {
        debug_assert!(index < self.len);
        self.len -= 1;
        let populated = &mut self.populated;
        self.columns.retain(|key, column| {
            let was_populated = column.is_populated_at(index);
            column.remove(index);
            let count = populated
                .get_mut(key)
                .expect("published property column must have a populated count");
            if was_populated {
                *count -= 1;
            }
            if *count == 0 {
                populated.remove(key);
                false
            } else {
                true
            }
        });
    }

    pub(crate) fn resize_missing(&mut self, len: usize) {
        let previous_len = self.len;
        self.len = len;
        if len >= previous_len {
            for column in self.columns.values_mut() {
                column.resize_missing(len);
            }
            return;
        }
        let populated = &mut self.populated;
        self.columns.retain(|key, column| {
            column.resize_missing(len);
            let count = column.populated_len();
            if count == 0 {
                populated.remove(key);
                false
            } else {
                populated.insert(key.clone(), count);
                true
            }
        });
    }

    /// Copies source rows into explicitly allocated destination slots. The caller
    /// stages the containing operation, so errors may leave this private draft changed.
    pub(crate) fn copy_rows_from(
        &mut self,
        source: &Self,
        rows: &[usize],
    ) -> Result<(), PropertyError> {
        if rows.len() != source.len() {
            return Err(PropertyError::LengthMismatch(LengthMismatch::new(
                Countable::Value,
                source.len(),
                rows.len(),
            )));
        }
        for &row in rows {
            self.validate_index(row)?;
        }
        for (key, column) in source.iter() {
            for (index, &row) in rows.iter().enumerate() {
                if let Some(value) = column.value(index)? {
                    self.set_value(key.clone(), row, Some(value))?;
                }
            }
        }
        Ok(())
    }

    /// Whether [`Self::copy_rows_from`] takes every value of `source`. It runs
    /// the check that storing a value in an existing column runs, so the two
    /// cannot disagree.
    pub(crate) fn accepts_rows_of(&self, source: &Self) -> bool {
        source.columns.iter().all(|(key, column)| {
            let Some(own) = self.columns.get(key) else {
                return true;
            };
            (0..column.len()).all(|index| match column.value_ref(index) {
                Ok(Some(value)) => value_for_column(own, key, index, value).is_ok(),
                Ok(None) => true,
                Err(_) => false,
            })
        })
    }

    pub(crate) fn clear_index(&mut self, index: usize) {
        if index >= self.len {
            return;
        }
        let populated = &mut self.populated;
        self.columns.retain(|key, column| {
            let was_populated = column.is_populated_at(index);
            column.clear(index);
            let count = populated
                .get_mut(key)
                .expect("published property column must have a populated count");
            if was_populated {
                *count -= 1;
            }
            if *count == 0 {
                populated.remove(key);
                false
            } else {
                true
            }
        });
    }

    pub(super) fn validate_index(&self, index: usize) -> Result<(), PropertyError> {
        if index >= self.len {
            return Err(PropertyError::InvalidIndex(IndexOutOfRange::new(
                Countable::Row,
                index,
                self.len,
            )));
        }
        Ok(())
    }
}

pub(super) fn validate_value_for_column(
    column: &PropertyColumn,
    key: &PropertyKey,
    index: usize,
    value: Option<PropertyValue>,
) -> Result<Option<PropertyValue>, PropertyError> {
    let Some(value) = value else {
        return Ok(None);
    };
    match value_for_column(column, key, index, value.as_ref())? {
        PropertyValueRef::Real { value, unit } => Ok(Some(PropertyValue::Real { value, unit })),
        _ => Ok(Some(value)),
    }
}

/// `value` as `column` stores it at `index`: of the column's type, with a real
/// value converted to the column's unit and still finite.
pub(super) fn value_for_column<'a>(
    column: &PropertyColumn,
    key: &PropertyKey,
    index: usize,
    value: PropertyValueRef<'a>,
) -> Result<PropertyValueRef<'a>, PropertyError> {
    match (column, value) {
        (PropertyColumn::Bool(_), PropertyValueRef::Bool(_))
        | (PropertyColumn::Int(_), PropertyValueRef::Int(_))
        | (PropertyColumn::String(_), PropertyValueRef::String(_)) => Ok(value),
        (
            PropertyColumn::Real { unit, .. },
            PropertyValueRef::Real {
                value,
                unit: source_unit,
            },
        ) => {
            let factor = source_unit.conversion_factor_to(*unit).ok_or(
                PropertyError::IncompatibleUnits {
                    column: *unit,
                    value: source_unit,
                },
            )?;
            let value = value * factor;
            if !value.is_finite() {
                return Err(PropertyError::NonFiniteValue { index: Some(index) });
            }
            Ok(PropertyValueRef::Real { value, unit: *unit })
        }
        _ => Err(PropertyError::TypeMismatch { key: key.clone() }),
    }
}

pub(super) fn assign_value(
    column: &mut PropertyColumn,
    index: usize,
    value: Option<PropertyValue>,
) {
    match (column, value) {
        (PropertyColumn::Bool(values), None) => values[index] = None,
        (PropertyColumn::Bool(values), Some(PropertyValue::Bool(value))) => {
            values[index] = Some(value)
        }
        (PropertyColumn::Int(values), None) => values[index] = None,
        (PropertyColumn::Int(values), Some(PropertyValue::Int(value))) => {
            values[index] = Some(value)
        }
        (PropertyColumn::String(values), None) => values[index] = None,
        (PropertyColumn::String(values), Some(PropertyValue::String(value))) => {
            values[index] = Some(value)
        }
        (PropertyColumn::Real { values, .. }, None) => values[index] = None,
        (PropertyColumn::Real { values, .. }, Some(PropertyValue::Real { value, unit: _ })) => {
            values[index] = Some(value)
        }
        _ => unreachable!("property cell assignment must be prevalidated"),
    }
}
