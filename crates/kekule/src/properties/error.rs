//! The one error of properties.

use super::{PropertyKey, PropertyUnit, MAX_PROPERTY_KEY_LEN};
use crate::failure::{IndexOutOfRange, LengthMismatch};
use std::fmt;

/// A property key, column or value is invalid for its table.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PropertyError {
    /// The text is not a 1 to `MAX_PROPERTY_KEY_LEN` character ASCII identifier.
    InvalidKey(String),
    /// A column or row set has a different length than the table.
    LengthMismatch(LengthMismatch),
    /// A row index is outside the table.
    InvalidIndex(IndexOutOfRange),
    /// The row belongs to an atom or bond removed from an editing draft.
    RemovedRow {
        /// The removed row's index.
        index: usize,
    },
    /// A column or value has a different type than the existing column.
    TypeMismatch {
        /// The key of the existing column.
        key: PropertyKey,
    },
    /// A real value is NaN or infinite.
    NonFiniteValue {
        /// The row of the value, or `None` for a single value.
        index: Option<usize>,
    },
    /// A real value or column is in a unit of another kind than the unit of
    /// the existing column, so it does not convert to it.
    IncompatibleUnits {
        /// The unit of the existing column.
        column: PropertyUnit,
        /// The unit of the value or column written to it.
        value: PropertyUnit,
    },
    /// A geometry property has another type or unit than the same property
    /// of the other geometries of its structure set.
    SetTypeMismatch {
        /// The key of the property.
        key: PropertyKey,
    },
}

impl fmt::Display for PropertyError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidKey(key) => write!(
                formatter,
                "The property key {key:?} is invalid. Use an ASCII identifier of 1 to {MAX_PROPERTY_KEY_LEN} characters."
            ),
            Self::LengthMismatch(error) => error.fmt(formatter),
            Self::InvalidIndex(error) => error.fmt(formatter),
            Self::RemovedRow { index } => write!(
                formatter,
                "Property row {index} belongs to a removed atom or bond."
            ),
            Self::TypeMismatch { key } => write!(
                formatter,
                "The property \"{key}\" already has another type."
            ),
            Self::NonFiniteValue { index: Some(index) } => {
                write!(formatter, "The property value in row {index} is not finite.")
            }
            Self::NonFiniteValue { index: None } => {
                formatter.write_str("The property value is not finite.")
            }
            Self::IncompatibleUnits { column, value } => write!(
                formatter,
                "The unit {value} does not convert to {column}, the unit of the property's column."
            ),
            Self::SetTypeMismatch { key } => write!(
                formatter,
                "The property \"{key}\" has another type or unit in the other geometries of the set."
            ),
        }
    }
}

impl std::error::Error for PropertyError {}
