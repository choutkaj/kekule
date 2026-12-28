//! Row addressing shared by [`PropertyTableMut`](super::PropertyTableMut) and
//! the draft tables beside it. [`RowKey`] is the sealing supertrait of [`TableRow`]. Its
//! items are `pub` only so that it can be a supertrait: no public path reaches
//! them, so callers can neither name nor implement them.

use super::{PropertyError, TableRow};

/// How a row key reaches its storage row.
pub trait RowKey: Copy {
    /// The row type of the table that stores these rows.
    type Storage;

    /// The storage row of `self` among `rows`.
    fn slot(self, rows: LiveRows<'_>) -> Result<usize, <Self as TableRow>::Error>
    where
        Self: TableRow;

    /// The row of an identifier in its owner's table; `None` for an
    /// editing handle, whose row depends on its draft.
    fn row(self) -> Option<usize>;
}

/// The row-liveness policy of a table: every row of a published owner,
/// the live slots of a molecule draft, whose removed rows accept missing
/// values alone, or the live handles of a topology or structure draft.
#[derive(Clone, Copy)]
pub enum LiveRows<'a> {
    All,
    Slots(&'a dyn RowLiveness),
    Handles(&'a dyn HandleSlots),
}

/// Which slots of a draft identifier space are live.
pub trait RowLiveness {
    fn is_live(&self, row: usize) -> bool;
}

/// The storage slots of a draft's editing handles.
pub trait HandleSlots {
    /// The slot of the live handle at `position`, or `None`.
    fn slot(&self, position: u64) -> Option<usize>;
    /// Live slots in handle order. Publication keeps it, except that an
    /// added atom joins its residue's atoms and a residue added before or
    /// after another stands there.
    fn live_slots(&self) -> Vec<usize>;
}

impl std::fmt::Debug for LiveRows<'_> {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str(match self {
            Self::All => "All",
            Self::Slots(_) => "Slots",
            Self::Handles(_) => "Handles",
        })
    }
}

impl LiveRows<'_> {
    pub(crate) fn handle_slot(self, position: u64) -> Option<usize> {
        match self {
            Self::Handles(handles) => handles.slot(position),
            Self::All | Self::Slots(_) => None,
        }
    }

    pub(super) fn check(self, row: usize) -> Result<(), PropertyError> {
        match self {
            Self::Slots(slots) if !slots.is_live(row) => {
                Err(PropertyError::RemovedRow { index: row })
            }
            _ => Ok(()),
        }
    }

    pub(super) fn check_column(self, column: &super::PropertyColumn) -> Result<(), PropertyError> {
        if !matches!(self, Self::Slots(_)) {
            return Ok(());
        }
        (0..column.len())
            .filter(|row| column.is_populated_at(*row))
            .try_for_each(|row| self.check(row))
    }
}
