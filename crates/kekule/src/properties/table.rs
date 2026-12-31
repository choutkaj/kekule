//! Property tables and the guard that writes them.

use super::{PropertyColumn, PropertyKey, PropertyRow, PropertyValue, PropertyValueRef};
use crate::diagnostics::{Countable, EditError, IndexOutOfRange, LengthMismatch};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::marker::PhantomData;

/// Columnar properties of one entity domain, one row per entity, addressed
/// by `R`.
///
/// The row count is fixed by the owner. Read through this table and write
/// through the owner's [`PropertyTableMut`] guard. In a
/// [`TopologyEditor`](crate::topology::TopologyEditor), rows are draft
/// indices, and a row of a deleted entity fails every read and accepts only
/// missing values.
pub struct PropertyTable<R> {
    len: usize,
    columns: BTreeMap<PropertyKey, PropertyColumn>,
    /// The number of populated cells of each column.
    populated: BTreeMap<PropertyKey, usize>,
    /// Rows of entities deleted from a draft; empty outside one.
    removed: BTreeSet<usize>,
    row: PhantomData<fn() -> R>,
}

impl<R> fmt::Debug for PropertyTable<R> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("PropertyTable")
            .field("len", &self.len)
            .field("columns", &self.columns)
            .field("removed", &self.removed)
            .finish()
    }
}

impl<R> Clone for PropertyTable<R> {
    fn clone(&self) -> Self {
        Self {
            len: self.len,
            columns: self.columns.clone(),
            populated: self.populated.clone(),
            removed: self.removed.clone(),
            row: PhantomData,
        }
    }
}

impl<R> PartialEq for PropertyTable<R> {
    fn eq(&self, other: &Self) -> bool {
        self.len == other.len && self.columns == other.columns && self.removed == other.removed
    }
}

impl<R> Default for PropertyTable<R> {
    fn default() -> Self {
        Self::new(0)
    }
}

impl<R> PropertyTable<R> {
    /// Number of rows fixed by the owner.
    pub fn len(&self) -> usize {
        self.len
    }

    /// Whether the table has no rows.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Whether any column is present. All-missing columns are never stored.
    pub fn has_data(&self) -> bool {
        !self.columns.is_empty()
    }

    /// The column stored under `key`, or `None` when no cell of it is
    /// populated.
    pub fn get(&self, key: &PropertyKey) -> Option<&PropertyColumn> {
        self.columns.get(key)
    }

    /// Columns in deterministic key order.
    pub fn iter(
        &self,
    ) -> impl ExactSizeIterator<Item = (&PropertyKey, &PropertyColumn)> + DoubleEndedIterator {
        self.columns.iter()
    }

    /// Column keys in deterministic order.
    pub fn keys(&self) -> impl ExactSizeIterator<Item = &PropertyKey> + DoubleEndedIterator {
        self.columns.keys()
    }
}

impl<R: PropertyRow> PropertyTable<R> {
    /// Whether any column has a value in `row`.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange) when `row` is outside the table, and
    /// [`EditErrorKind::RemovedRow`](crate::diagnostics::EditErrorKind::RemovedRow) when it is a deleted entity's.
    pub fn row_has_data(&self, row: R) -> Result<bool, EditError> {
        let index = row.row();
        self.check_live(index)?;
        Ok(self
            .columns
            .values()
            .any(|column| column.is_populated_at(index)))
    }

    /// Reads a cell, copying string storage. See [`Self::value_ref`] to borrow.
    ///
    /// # Errors
    ///
    /// As [`Self::value_ref`].
    pub fn value(&self, key: &PropertyKey, row: R) -> Result<Option<PropertyValue>, EditError> {
        self.cell(key, row.row())
            .map(|value| value.map(PropertyValueRef::to_value))
    }

    /// Borrows one cell without allocating.
    ///
    /// Missing keys and missing cells return `None`.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange) when `row` is outside the table, even
    /// when the key is absent, and [`EditErrorKind::RemovedRow`](crate::diagnostics::EditErrorKind::RemovedRow) when it is a
    /// deleted entity's.
    pub fn value_ref(
        &self,
        key: &PropertyKey,
        row: R,
    ) -> Result<Option<PropertyValueRef<'_>>, EditError> {
        self.cell(key, row.row())
    }
}

impl<R> PropertyTable<R> {
    #[doc(hidden)]
    pub fn new(len: usize) -> Self {
        Self {
            len,
            columns: BTreeMap::new(),
            populated: BTreeMap::new(),
            removed: BTreeSet::new(),
            row: PhantomData,
        }
    }

    /// Borrows the cell of row `index`.
    pub(crate) fn cell(
        &self,
        key: &PropertyKey,
        index: usize,
    ) -> Result<Option<PropertyValueRef<'_>>, EditError> {
        self.check_live(index)?;
        self.columns
            .get(key)
            .map(|column| column.value_ref(index))
            .transpose()
            .map(Option::flatten)
    }

    /// Inserts or replaces a complete column transactionally, returning the
    /// replaced one.
    ///
    /// Replacing a real column keeps its unit and converts compatible input
    /// values to it. An all-missing input removes the key.
    #[doc(hidden)]
    pub fn insert(
        &mut self,
        key: PropertyKey,
        mut column: PropertyColumn,
    ) -> Result<Option<PropertyColumn>, EditError> {
        if column.len() != self.len {
            return Err(EditError::length_mismatch(LengthMismatch::new(
                Countable::Value,
                self.len,
                column.len(),
            )));
        }
        column.validate()?;
        if let Some(&index) = self
            .removed
            .iter()
            .find(|&&index| column.is_populated_at(index))
        {
            return Err(EditError::removed_row(index));
        }
        if column.is_all_missing() {
            self.populated.remove(&key);
            return Ok(self.columns.remove(&key));
        }
        if let Some(existing) = self.columns.get(&key) {
            column = match (existing, column) {
                (PropertyColumn::Real { unit, .. }, column @ PropertyColumn::Real { .. }) => {
                    column.converted_to(*unit)?
                }
                (existing, column)
                    if std::mem::discriminant(existing) == std::mem::discriminant(&column) =>
                {
                    column
                }
                _ => return Err(EditError::property_type_mismatch(key)),
            };
        }
        self.populated.insert(key.clone(), column.populated_len());
        Ok(self.columns.insert(key, column))
    }

    pub(crate) fn remove(&mut self, key: &PropertyKey) -> Option<PropertyColumn> {
        self.populated.remove(key);
        self.columns.remove(key)
    }

    /// Removes every column, keeping the rows.
    pub(crate) fn clear(&mut self) {
        self.columns.clear();
        self.populated.clear();
    }

    /// Sets or clears the cell of row `index` transactionally, removing a
    /// column that becomes all-missing.
    pub(crate) fn set_cell(
        &mut self,
        key: PropertyKey,
        index: usize,
        value: Option<PropertyValue>,
    ) -> Result<(), EditError> {
        self.validate_index(index)?;
        if self.removed.contains(&index) {
            return match value {
                Some(_) => Err(EditError::removed_row(index)),
                None => Ok(()),
            };
        }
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
        let value = match value {
            Some(value) => Some(
                match value_for_column(column, &key, index, value.as_ref())? {
                    PropertyValueRef::Real { value, unit } => PropertyValue::Real { value, unit },
                    _ => value,
                },
            ),
            None => None,
        };
        let was_populated = column.is_populated_at(index);
        let column = self
            .columns
            .get_mut(&key)
            .expect("a checked property column is present");
        let will_be_populated = value.is_some();
        assign_value(column, index, value);
        let populated = self
            .populated
            .get_mut(&key)
            .expect("every stored column has a populated count");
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

    /// Applies several cell updates to one column: either every update
    /// succeeds or the table is unchanged. Updates apply in order.
    pub(crate) fn set_cells(
        &mut self,
        key: PropertyKey,
        values: impl IntoIterator<Item = (usize, Option<PropertyValue>)>,
    ) -> Result<(), EditError> {
        let mut staged = Self {
            len: self.len,
            columns: BTreeMap::new(),
            populated: BTreeMap::new(),
            removed: self.removed.clone(),
            row: PhantomData,
        };
        if let Some(column) = self.columns.get(&key) {
            staged.columns.insert(key.clone(), column.clone());
            staged.populated.insert(key.clone(), self.populated[&key]);
        }
        for (index, value) in values {
            staged.set_cell(key.clone(), index, value)?;
        }
        self.remove(&key);
        if let Some(column) = staged.columns.remove(&key) {
            self.populated.insert(key.clone(), column.populated_len());
            self.columns.insert(key, column);
        }
        Ok(())
    }

    /// The rows `indices` names, in that order.
    pub(crate) fn select_indices(&self, indices: &[usize]) -> Result<Self, EditError> {
        for index in indices {
            self.validate_index(*index)?;
        }
        Ok(self.selected(indices.len(), |column| column.select_indices(indices)))
    }

    /// One row per entry of `indices`: the row it names, or missing.
    pub(crate) fn select_optional_indices(
        &self,
        indices: &[Option<usize>],
    ) -> Result<Self, EditError> {
        for index in indices.iter().flatten() {
            self.validate_index(*index)?;
        }
        Ok(self.selected(indices.len(), |column| {
            column.select_optional_indices(indices)
        }))
    }

    fn selected(&self, len: usize, select: impl Fn(&PropertyColumn) -> PropertyColumn) -> Self {
        let columns: BTreeMap<_, _> = self
            .columns
            .iter()
            .filter_map(|(key, column)| {
                let selected = select(column);
                (!selected.is_all_missing()).then(|| (key.clone(), selected))
            })
            .collect();
        let populated = columns
            .iter()
            .map(|(key, column)| (key.clone(), column.populated_len()))
            .collect();
        Self {
            len,
            columns,
            populated,
            removed: BTreeSet::new(),
            row: PhantomData,
        }
    }

    /// Grows or shrinks the table to `len` rows; added rows are missing.
    pub(crate) fn resize_missing(&mut self, len: usize) {
        let previous_len = self.len;
        self.len = len;
        if len >= previous_len {
            for column in self.columns.values_mut() {
                column.resize_missing(len);
            }
            return;
        }
        self.removed.retain(|&index| index < len);
        let populated = &mut self.populated;
        self.columns.retain(|key, column| {
            column.resize_missing(len);
            let count = column.populated_len();
            populated.insert(key.clone(), count);
            if count == 0 {
                populated.remove(key);
            }
            count > 0
        });
    }

    /// Copies each row of `source` into the row `rows` gives for it. It
    /// checks every value before it writes one, so a failure leaves the
    /// table unchanged.
    pub(crate) fn copy_rows_from(
        &mut self,
        source: &Self,
        rows: &[usize],
    ) -> Result<(), EditError> {
        if rows.len() != source.len() {
            return Err(EditError::length_mismatch(LengthMismatch::new(
                Countable::Value,
                source.len(),
                rows.len(),
            )));
        }
        self.check_rows_of(source)?;
        for (index, &row) in rows.iter().enumerate() {
            self.validate_index(row)?;
            let filled = source.columns.values().any(|c| c.is_populated_at(index));
            if filled && self.removed.contains(&row) {
                return Err(EditError::removed_row(row));
            }
        }
        for (key, column) in source.iter() {
            for (index, &row) in rows.iter().enumerate() {
                if let Some(value) = column.value(index)? {
                    self.set_cell(key.clone(), row, Some(value))?;
                }
            }
        }
        Ok(())
    }

    /// Fails when a value of `source` does not fit this table's column of
    /// the same key, with the check that storing a value runs.
    /// [`Self::copy_rows_from`] runs it before it writes.
    pub(crate) fn check_rows_of(&self, source: &Self) -> Result<(), EditError> {
        for (key, column) in &source.columns {
            let Some(own) = self.columns.get(key) else {
                continue;
            };
            for index in 0..column.len() {
                if let Some(value) = column.value_ref(index)? {
                    value_for_column(own, key, index, value)?;
                }
            }
        }
        Ok(())
    }

    /// Clears row `index` of a draft and marks it deleted.
    pub(crate) fn remove_row(&mut self, index: usize) {
        if index >= self.len {
            return;
        }
        self.removed.insert(index);
        let populated = &mut self.populated;
        self.columns.retain(|key, column| {
            let count = populated
                .get_mut(key)
                .expect("every stored column has a populated count");
            if column.is_populated_at(index) {
                column.clear(index);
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

    fn validate_index(&self, index: usize) -> Result<(), EditError> {
        if index >= self.len {
            return Err(EditError::index_out_of_range(IndexOutOfRange::new(
                Countable::Row,
                index,
                self.len,
            )));
        }
        Ok(())
    }

    fn check_live(&self, index: usize) -> Result<(), EditError> {
        self.validate_index(index)?;
        if self.removed.contains(&index) {
            return Err(EditError::removed_row(index));
        }
        Ok(())
    }
}

/// Mutable columns of an owner's table, addressed by `R`. The row count
/// cannot change, and every write is transactional: on error the table is
/// unchanged.
///
/// ```compile_fail
/// use kekule::{properties::PropertyTable, topology::TopologyEditor};
/// let mut editor = TopologyEditor::new();
/// let mut properties = editor.properties_mut();
/// *properties.atoms_mut() = PropertyTable::default();
/// ```
pub struct PropertyTableMut<'a, R> {
    table: &'a mut PropertyTable<R>,
}

impl<R> fmt::Debug for PropertyTableMut<'_, R> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.table.fmt(formatter)
    }
}

impl<R> std::ops::Deref for PropertyTableMut<'_, R> {
    type Target = PropertyTable<R>;

    fn deref(&self) -> &Self::Target {
        self.table
    }
}

impl<'a, R: PropertyRow> PropertyTableMut<'a, R> {
    pub(crate) fn new(table: &'a mut PropertyTable<R>) -> Self {
        Self { table }
    }

    /// Inserts or replaces a complete column, returning the replaced one.
    ///
    /// Replacing a real column keeps its unit and converts compatible input
    /// values. An all-missing input removes the key.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch) when the column length differs from
    /// the number of rows, [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite) for a NaN or
    /// infinite real value, [`EditErrorKind::PropertyTypeMismatch`](crate::diagnostics::EditErrorKind::PropertyTypeMismatch) when an existing
    /// column under `key` has another type,
    /// [`EditErrorKind::IncompatibleUnits`](crate::diagnostics::EditErrorKind::IncompatibleUnits) when real values do not convert
    /// to the existing column's unit, and [`EditErrorKind::RemovedRow`](crate::diagnostics::EditErrorKind::RemovedRow) when
    /// a value lands in a deleted entity's row.
    pub fn insert(
        &mut self,
        key: PropertyKey,
        column: PropertyColumn,
    ) -> Result<Option<PropertyColumn>, EditError> {
        self.table.insert(key, column)
    }

    /// Removes and returns the column under `key`, if present.
    pub fn remove(&mut self, key: &PropertyKey) -> Option<PropertyColumn> {
        self.table.remove(key)
    }

    /// Removes every column, keeping the row count.
    pub fn clear(&mut self) {
        self.table.clear();
    }

    /// Sets or clears one cell, removing a column that becomes all-missing.
    ///
    /// Setting a cell of an absent key creates a column of the value's type
    /// (and unit, for a real value); a real value written to an existing real
    /// column is converted to its unit.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange) when `row` is outside the table,
    /// [`EditErrorKind::RemovedRow`](crate::diagnostics::EditErrorKind::RemovedRow) for a value in a deleted entity's row,
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite) for a NaN or infinite real value,
    /// before or after conversion, [`EditErrorKind::PropertyTypeMismatch`](crate::diagnostics::EditErrorKind::PropertyTypeMismatch) when the
    /// existing column has another type, and
    /// [`EditErrorKind::IncompatibleUnits`](crate::diagnostics::EditErrorKind::IncompatibleUnits) when the value's unit is of
    /// another kind than the column's.
    pub fn set_value(
        &mut self,
        key: PropertyKey,
        row: R,
        value: Option<PropertyValue>,
    ) -> Result<(), EditError> {
        self.table.set_cell(key, row.row(), value)
    }

    /// Applies several cell updates to one column: either every update
    /// succeeds or the table is unchanged. Updates apply in order, so a later
    /// update of a row wins.
    ///
    /// # Errors
    ///
    /// The first error [`Self::set_value`] would return for an update.
    pub fn set_values(
        &mut self,
        key: PropertyKey,
        values: impl IntoIterator<Item = (R, Option<PropertyValue>)>,
    ) -> Result<(), EditError> {
        self.table.set_cells(
            key,
            values.into_iter().map(|(row, value)| (row.row(), value)),
        )
    }
}

/// `value` as `column` stores it at `index`: of the column's type, with a real
/// value converted to the column's unit and still finite.
fn value_for_column<'a>(
    column: &PropertyColumn,
    key: &PropertyKey,
    index: usize,
    value: PropertyValueRef<'a>,
) -> Result<PropertyValueRef<'a>, EditError> {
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
            let factor = source_unit
                .conversion_factor_to(*unit)
                .ok_or_else(|| EditError::incompatible_units(*unit, source_unit))?;
            let value = value * factor;
            if !value.is_finite() {
                return Err(EditError::non_finite_property(Some(index)));
            }
            Ok(PropertyValueRef::Real { value, unit: *unit })
        }
        _ => Err(EditError::property_type_mismatch(key.clone())),
    }
}

fn assign_value(column: &mut PropertyColumn, index: usize, value: Option<PropertyValue>) {
    match (column, value) {
        (column, None) => column.clear(index),
        (PropertyColumn::Bool(values), Some(PropertyValue::Bool(value))) => {
            values[index] = Some(value);
        }
        (PropertyColumn::Int(values), Some(PropertyValue::Int(value))) => {
            values[index] = Some(value);
        }
        (PropertyColumn::String(values), Some(PropertyValue::String(value))) => {
            values[index] = Some(value);
        }
        (PropertyColumn::Real { values, .. }, Some(PropertyValue::Real { value, .. })) => {
            values[index] = Some(value);
        }
        _ => unreachable!("a property cell is checked against its column before assignment"),
    }
}
