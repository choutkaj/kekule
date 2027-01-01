//! The messages of invalid property columns and values.

use crate::diagnostics::{EditError, EditErrorKind};

impl EditError {
    /// The row belongs to an entity deleted from a topology editor's draft.
    pub(crate) fn removed_row(index: usize) -> Self {
        Self::new(
            EditErrorKind::RemovedRow { index },
            format!("Property row {index} belongs to a deleted entity."),
        )
    }

    /// A column or value has a different type than the existing column.
    pub(crate) fn property_type_mismatch(key: &str) -> Self {
        let message = format!("The property {key:?} already has another type.");
        Self::new(
            EditErrorKind::PropertyTypeMismatch {
                key: key.to_owned(),
            },
            message,
        )
    }

    /// A real value is NaN or infinite: the value of row `index`, or a single
    /// value for `None`.
    pub(crate) fn non_finite_property(index: Option<usize>) -> Self {
        let message = match index {
            Some(index) => format!("The property value in row {index} is not finite."),
            None => "The property value is not finite.".to_owned(),
        };
        Self::new(EditErrorKind::NonFinite { index }, message)
    }

    /// A geometry property has another type than the same property of the
    /// other geometries of its structure set.
    pub(crate) fn set_property_type_mismatch(key: &str) -> Self {
        let message =
            format!("The property {key:?} has another type in the other geometries of the set.");
        Self::new(
            EditErrorKind::SetPropertyTypeMismatch {
                key: key.to_owned(),
                geometry: None,
            },
            message,
        )
    }
}
