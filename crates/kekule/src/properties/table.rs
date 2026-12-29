//! Published property tables and the one guard that writes every table.

use super::rows::{HandleSlots, LiveRows};
use super::{
    property_row, PropertyColumn, PropertyError, PropertyKey, PropertyRow, PropertyValue,
    PropertyValueRef, RawPropertyTable, TableRow,
};
use std::fmt;
use std::marker::PhantomData;

/// Columnar properties for one homogeneous entity domain, addressed by `R`.
///
/// The row count is fixed by the owning object. Read through this table and
/// mutate through the owner's [`PropertyTableMut`] guard.
pub struct PropertyTable<R> {
    pub(super) raw: RawPropertyTable,
    pub(super) row: PhantomData<fn() -> R>,
}

impl<R> fmt::Debug for PropertyTable<R> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.raw.fmt(formatter)
    }
}

impl<R> Clone for PropertyTable<R> {
    fn clone(&self) -> Self {
        Self::from_raw(self.raw.clone())
    }
}

impl<R> PartialEq for PropertyTable<R> {
    fn eq(&self, other: &Self) -> bool {
        self.raw == other.raw
    }
}

impl<R> Default for PropertyTable<R> {
    fn default() -> Self {
        Self::from_raw(RawPropertyTable::default())
    }
}

impl<R> PropertyTable<R> {
    pub(crate) fn new(len: usize) -> Self {
        Self::from_raw(RawPropertyTable::new(len))
    }

    pub(crate) const fn from_raw(raw: RawPropertyTable) -> Self {
        Self {
            raw,
            row: PhantomData,
        }
    }

    pub(crate) const fn raw(&self) -> &RawPropertyTable {
        &self.raw
    }

    pub(crate) fn raw_mut(&mut self) -> &mut RawPropertyTable {
        &mut self.raw
    }

    /// Grows or shrinks the table to `len` rows; new rows are missing.
    pub(crate) fn resize_missing(&mut self, len: usize) {
        self.raw.resize_missing(len);
    }

    /// Removes row `index`, shifting later rows down. A column left without
    /// values is dropped.
    pub(crate) fn remove_row(&mut self, index: usize) {
        self.raw.remove_row(index);
    }

    /// The rows `indices`, each checked, in the given order; rows may repeat.
    pub(crate) fn select_rows(&self, indices: &[usize]) -> Result<Self, PropertyError> {
        self.raw.select_indices(indices).map(Self::from_raw)
    }

    /// Number of rows fixed by the owner.
    pub fn len(&self) -> usize {
        self.raw.len()
    }

    /// Whether the table has no rows.
    pub fn is_empty(&self) -> bool {
        self.raw.is_empty()
    }

    /// Whether any column is present. All-missing columns are never stored.
    pub fn has_data(&self) -> bool {
        self.raw.has_data()
    }

    /// The column stored under `key`, or `None` when no cell of it is
    /// populated.
    pub fn get(&self, key: &PropertyKey) -> Option<&PropertyColumn> {
        self.raw.get(key)
    }

    /// Columns in deterministic key order.
    pub fn iter(
        &self,
    ) -> impl ExactSizeIterator<Item = (&PropertyKey, &PropertyColumn)> + DoubleEndedIterator {
        self.raw.iter()
    }

    /// Column keys in deterministic order.
    pub fn keys(&self) -> impl ExactSizeIterator<Item = &PropertyKey> + DoubleEndedIterator {
        self.raw.columns.keys()
    }
}

impl<R: PropertyRow> PropertyTable<R> {
    /// Whether any column has a value in `row`.
    ///
    /// # Errors
    ///
    /// [`PropertyError::InvalidIndex`] when `row` is outside the table.
    pub fn row_has_data(&self, row: R) -> Result<bool, PropertyError> {
        self.raw.row_has_data(property_row(row))
    }

    /// Reads a cell, copying string storage. See [`Self::value_ref`] to borrow.
    ///
    /// # Errors
    ///
    /// As [`Self::value_ref`].
    pub fn value(&self, key: &PropertyKey, row: R) -> Result<Option<PropertyValue>, PropertyError> {
        self.raw.value(key, property_row(row))
    }

    /// Borrows one cell without allocating.
    ///
    /// Missing keys and missing cells return `None`; a row outside the table
    /// is an error even when the key is absent.
    ///
    /// # Errors
    ///
    /// [`PropertyError::InvalidIndex`] when `row` is outside the table.
    pub fn value_ref(
        &self,
        key: &PropertyKey,
        row: R,
    ) -> Result<Option<PropertyValueRef<'_>>, PropertyError> {
        self.raw.value_ref(key, property_row(row))
    }
}

/// Mutable columns of an owner-sized table, addressed by row key `R`. The row
/// count cannot change.
///
/// With a [`PropertyRow`] identifier, columns are in row order and reads are
/// available through `Deref`; rows of atoms and bonds removed from a molecule
/// draft accept missing values alone and fail with
/// [`PropertyError::RemovedRow`]. With an editing handle of a topology or
/// structure draft, columns are read and inserted in live-handle order, which
/// publication keeps except that an added atom joins its residue's atoms and a
/// residue added before or after another stands there with its atoms, and a deleted or foreign handle fails with the editor's matching error
/// (`InvalidAtom`, `InvalidBond`, ...).
///
/// Every mutation is transactional: on error the table is unchanged.
///
/// ```compile_fail
/// use kekule::{properties::PropertyTable, topology::edit::TopologyEditor};
/// let mut editor = TopologyEditor::new();
/// let mut properties = editor.properties_mut();
/// *properties.atoms_mut() = PropertyTable::default();
/// ```
pub struct PropertyTableMut<'a, R: TableRow> {
    pub(super) table: &'a mut PropertyTable<R::Storage>,
    pub(super) live: LiveRows<'a>,
    // A draft's edit counter, advanced only when a write changes the table, so
    // an unchanged draft still publishes its source.
    pub(super) revision: Option<&'a mut u64>,
    pub(super) row: PhantomData<fn() -> R>,
}

impl<R: TableRow> fmt::Debug for PropertyTableMut<'_, R> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.table.fmt(formatter)
    }
}

impl<R: PropertyRow> std::ops::Deref for PropertyTableMut<'_, R> {
    type Target = PropertyTable<R>;

    fn deref(&self) -> &Self::Target {
        self.table
    }
}

impl<'a, R: TableRow> PropertyTableMut<'a, R> {
    pub(crate) fn new(
        table: &'a mut PropertyTable<R::Storage>,
        live: LiveRows<'a>,
        revision: Option<&'a mut u64>,
    ) -> Self {
        Self {
            table,
            live,
            revision,
            row: PhantomData,
        }
    }

    /// The raw table and its row policy, for the draft reads beside this guard.
    pub(crate) fn parts(&self) -> (&RawPropertyTable, LiveRows<'_>) {
        (&self.table.raw, self.live)
    }

    pub(super) fn changed(&mut self) {
        if let Some(revision) = self.revision.as_deref_mut() {
            *revision += 1;
        }
    }

    pub(super) fn slot(&self, row: R) -> Result<usize, R::Error> {
        let slot = row.slot(self.live)?;
        if slot < self.table.len() {
            self.live.check(slot)?;
        }
        Ok(slot)
    }

    /// Inserts or replaces a complete column, returning the replaced one.
    ///
    /// Replacing a real column preserves its storage unit and converts
    /// compatible input values. An all-missing input removes the key.
    ///
    /// # Errors
    ///
    /// [`PropertyError::LengthMismatch`] when the column length differs from
    /// the number of rows (live rows, for editing handles),
    /// [`PropertyError::NonFiniteValue`] for a NaN or
    /// infinite real value, [`PropertyError::TypeMismatch`] when an existing
    /// column under `key` has another type,
    /// [`PropertyError::IncompatibleUnits`] when real values cannot be
    /// converted to the existing column's unit, and
    /// [`PropertyError::RemovedRow`] when a value lands in a removed row.
    pub fn insert(
        &mut self,
        key: PropertyKey,
        column: PropertyColumn,
    ) -> Result<Option<PropertyColumn>, R::Error> {
        let LiveRows::Handles(handles) = self.live else {
            if column.len() == self.table.len() {
                self.live.check_column(&column)?;
            }
            let previous = self.table.raw.insert(key.clone(), column)?;
            if self.revision.is_some() && previous.as_ref() != self.table.raw.get(&key) {
                self.changed();
            }
            return Ok(previous);
        };
        let previous = live_column(&self.table.raw, handles, &key);
        install_column(
            &mut self.table.raw,
            &handles.live_slots(),
            key.clone(),
            column,
        )?;
        if previous != live_column(&self.table.raw, handles, &key) {
            self.changed();
        }
        Ok(previous)
    }

    /// Removes and returns the column under `key`, if present.
    pub fn remove(&mut self, key: &PropertyKey) -> Option<PropertyColumn> {
        let previous = match self.live {
            LiveRows::Handles(handles) => {
                let previous = live_column(&self.table.raw, handles, key);
                self.table.raw.remove(key);
                previous
            }
            LiveRows::All | LiveRows::Slots(_) => self.table.raw.remove(key),
        };
        if previous.is_some() {
            self.changed();
        }
        previous
    }

    /// Removes every column, keeping the row count.
    pub fn clear(&mut self) {
        if self.table.raw.has_data() {
            self.table.raw.clear_columns();
            self.changed();
        }
    }

    /// Sets or clears one cell, removing a column that becomes all-missing.
    ///
    /// Setting a cell of an absent key creates a column of the value's type
    /// (and unit, for a real value); a real value written to an existing real
    /// column is converted to its unit.
    ///
    /// # Errors
    ///
    /// [`PropertyError::InvalidIndex`] when `row` is outside the table,
    /// [`PropertyError::RemovedRow`] when it is a removed row,
    /// [`PropertyError::NonFiniteValue`] for a NaN or infinite real value,
    /// before or after conversion, [`PropertyError::TypeMismatch`] when the
    /// existing column has another type, and
    /// [`PropertyError::IncompatibleUnits`] when the value's unit is of
    /// another kind than the column's.
    pub fn set_value(
        &mut self,
        key: PropertyKey,
        row: R,
        value: Option<PropertyValue>,
    ) -> Result<(), R::Error> {
        let slot = self.slot(row)?;
        let tracked = self.revision.is_some();
        let previous = tracked
            .then(|| self.table.raw.value(&key, slot))
            .transpose()?;
        self.table.raw.set_value(key.clone(), slot, value)?;
        if tracked && previous != Some(self.table.raw.value(&key, slot)?) {
            self.changed();
        }
        Ok(())
    }

    /// Clears one cell; the same as [`Self::set_value`] with `None`. Clearing
    /// a cell of an absent key is a no-op.
    ///
    /// # Errors
    ///
    /// [`PropertyError::InvalidIndex`] when `row` is outside the table, and
    /// [`PropertyError::RemovedRow`] when it is a removed row.
    pub fn clear_value(&mut self, key: PropertyKey, row: R) -> Result<(), R::Error> {
        self.set_value(key, row, None)
    }

    /// Applies several cell updates to one column transactionally: either
    /// every update succeeds or the column is unchanged. Other columns are
    /// never copied. Updates apply in order, so a later update of a row wins.
    ///
    /// # Errors
    ///
    /// The first error [`Self::set_value`] would return for an update.
    pub fn set_values(
        &mut self,
        key: PropertyKey,
        values: impl IntoIterator<Item = (R, Option<PropertyValue>)>,
    ) -> Result<(), R::Error> {
        let mut staged = self.table.raw.stage_column(&key);
        for (row, value) in values {
            staged.set_value(key.clone(), self.slot(row)?, value)?;
        }
        // An equal column may still differ in signed zeros;
        // only a draft that tracks publication keeps its stored column then.
        let changed = staged.get(&key) != self.table.raw.get(&key);
        if changed || self.revision.is_none() {
            self.table.raw.commit_column(key, staged);
        }
        if changed {
            self.changed();
        }
        Ok(())
    }
}

/// One column of a draft's live rows, in handle order.
pub(crate) fn live_column(
    table: &RawPropertyTable,
    handles: &dyn HandleSlots,
    key: &PropertyKey,
) -> Option<PropertyColumn> {
    table.get(key)?;
    table
        .select_indices(&handles.live_slots())
        .expect("live slots are allocated rows")
        .remove(key)
}

/// Stores a column given in live-handle order at the live slots `live`.
pub(super) fn install_column(
    table: &mut RawPropertyTable,
    live: &[usize],
    key: PropertyKey,
    column: PropertyColumn,
) -> Result<(), PropertyError> {
    let mut dense = RawPropertyTable::new(live.len());
    dense.insert(key.clone(), column)?;
    let mut slots = vec![None; table.len()];
    for (index, &slot) in live.iter().enumerate() {
        slots[slot] = Some(index);
    }
    let mut projected = dense.select_optional_indices(&slots)?;
    if let Some(column) = projected.remove(&key) {
        table.insert(key, column)?;
    } else {
        table.remove(&key);
    }
    Ok(())
}
