//! The row identifiers of property tables.

/// The sealing supertrait of [`PropertyRow`]. It is `pub` only so that it
/// can be a supertrait: no public path reaches it, so callers can neither
/// name nor implement it.
pub trait Row: Copy {
    /// The row of `self` in its owner's table.
    fn row(self) -> usize;
}

/// The identifier that addresses the rows of one property table.
///
/// Each table is indexed by the identifier of the domain it annotates, so an
/// atom table cannot be read with a bond index by accident. The trait is
/// sealed: Kekule's identifiers implement it, and their own `index` is the
/// row.
pub trait PropertyRow: Row {}

/// Makes identifiers with an `index` address the rows of property tables. The
/// module that owns an identifier calls it.
macro_rules! property_rows {
    ($($row:ty),* $(,)?) => {$(
        impl $crate::properties::rows::Row for $row {
            fn row(self) -> usize {
                self.index()
            }
        }
        impl $crate::properties::PropertyRow for $row {}
    )*};
}
pub(crate) use property_rows;
