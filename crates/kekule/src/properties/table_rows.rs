//! The row keys of property tables.

use super::PropertyError;

/// The row key of a [`PropertyTableMut`]: a [`PropertyRow`] identifier, or an
/// editing handle of a topology or structure draft (`EditAtomId`, ...).
///
/// The trait is sealed: Kekule's identifiers and editing handles implement it.
pub trait TableRow: super::rows::RowKey {
    /// What a write or a read of one row fails with: [`PropertyError`] for
    /// identifiers, the editor's error for editing handles.
    type Error: std::error::Error + From<PropertyError>;
}

/// Typed row address of one property table.
///
/// Each table is indexed by the identifier of the domain it annotates, so a
/// molecule atom table cannot be read with a topology index by accident. The
/// trait is sealed: Kekule's identifiers implement it, and their own `index`
/// is the row.
pub trait PropertyRow:
    TableRow<Error = PropertyError> + super::rows::RowKey<Storage = Self>
{
}

/// The row of a [`PropertyRow`] identifier.
pub(crate) fn property_row<R: PropertyRow>(row: R) -> usize {
    super::rows::RowKey::row(row).expect("a property row identifier has a row")
}

/// Makes identifiers with an `index` address the rows of property tables. The
/// module that owns an identifier calls it.
macro_rules! property_rows {
    ($($row:ty),* $(,)?) => {$(
        impl $crate::properties::rows::RowKey for $row {
            type Storage = Self;

            fn slot(
                self,
                _: $crate::properties::LiveRows<'_>,
            ) -> Result<usize, $crate::properties::PropertyError> {
                Ok(self.index())
            }

            fn row(self) -> Option<usize> {
                Some(self.index())
            }
        }
        impl $crate::properties::TableRow for $row {
            type Error = $crate::properties::PropertyError;
        }
        impl $crate::properties::PropertyRow for $row {}
    )*};
}
#[cfg(doc)]
use super::PropertyTableMut;
pub(crate) use property_rows;
