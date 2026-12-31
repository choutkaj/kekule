//! The messages of invalid property keys, columns and values.

use super::{PropertyKey, PropertyUnit, MAX_PROPERTY_KEY_LEN};
use crate::diagnostics::{EditError, EditErrorKind};

impl EditError {
    /// The text is not a 1 to `MAX_PROPERTY_KEY_LEN` character ASCII
    /// identifier.
    pub(crate) fn invalid_property_key(key: impl Into<String>) -> Self {
        let key = key.into();
        Self::new(
            EditErrorKind::InvalidPropertyKey,
            format!(
                "The property key {key:?} is invalid. Use an ASCII identifier of 1 to {MAX_PROPERTY_KEY_LEN} characters."
            ),
        )
    }

    /// The row belongs to an entity deleted from a topology editor's draft.
    pub(crate) fn removed_row(index: usize) -> Self {
        Self::new(
            EditErrorKind::RemovedRow { index },
            format!("Property row {index} belongs to a deleted entity."),
        )
    }

    /// A column or value has a different type than the existing column.
    pub(crate) fn property_type_mismatch(key: PropertyKey) -> Self {
        let message = format!("The property \"{key}\" already has another type.");
        Self::new(EditErrorKind::PropertyTypeMismatch { key }, message)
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

    /// A real value or column is in a unit of another kind than the unit of
    /// the existing column, so it does not convert to it.
    pub(crate) fn incompatible_units(column: PropertyUnit, value: PropertyUnit) -> Self {
        let message = format!(
            "The unit {value} does not convert to {column}, the unit of the property's column."
        );
        Self::new(EditErrorKind::IncompatibleUnits { column, value }, message)
    }

    /// A geometry property has another type or unit than the same property
    /// of the other geometries of its structure set.
    pub(crate) fn set_property_type_mismatch(key: PropertyKey) -> Self {
        let message = format!(
            "The property \"{key}\" has another type or unit in the other geometries of the set."
        );
        Self::new(
            EditErrorKind::SetPropertyTypeMismatch {
                key,
                geometry: None,
            },
            message,
        )
    }
}
