//! The one error of properties.

#[cfg(doc)]
use super::Period;
use super::{PropertyKey, MAX_PROPERTY_KEY_LEN};
use crate::failure::{IndexOutOfRange, LengthMismatch};
use crate::units::UnitError;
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
    /// A real column could not be converted to the existing column's unit; see
    /// the source.
    Unit(UnitError),
    /// A period's minimum is not below its maximum ([`Period::new`]).
    InvalidPeriod,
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
            Self::Unit(_) => formatter.write_str("Cannot convert the property to the column's unit."),
            Self::InvalidPeriod => {
                formatter.write_str("The start of the period is not below its end.")
            }
        }
    }
}

impl std::error::Error for PropertyError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Unit(error) => Some(error),
            _ => None,
        }
    }
}

impl From<UnitError> for PropertyError {
    fn from(error: UnitError) -> Self {
        Self::Unit(error)
    }
}
