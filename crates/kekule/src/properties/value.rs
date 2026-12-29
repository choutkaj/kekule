//! Single property values, owned and borrowed.

use super::PropertyError;
use super::PropertyUnit;

/// One generic scalar annotation.
///
/// Stored real values are finite; [`Self::real`] validates one, and storing
/// a value validates it.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PropertyValue {
    /// A boolean.
    Bool(bool),
    /// A signed integer.
    Int(i64),
    /// A real number with its physical unit.
    Real {
        /// The magnitude, in `unit`.
        value: f64,
        /// The unit of `value`; [`PropertyUnit::Dimensionless`] for a pure
        /// number.
        unit: PropertyUnit,
    },
    /// A UTF-8 string.
    String(String),
}

impl PropertyValue {
    /// Borrows this scalar without copying its string storage.
    pub fn as_ref(&self) -> PropertyValueRef<'_> {
        match self {
            Self::Bool(value) => PropertyValueRef::Bool(*value),
            Self::Int(value) => PropertyValueRef::Int(*value),
            Self::Real { value, unit } => PropertyValueRef::Real {
                value: *value,
                unit: *unit,
            },
            Self::String(value) => PropertyValueRef::String(value),
        }
    }

    /// A [`Self::Real`] value.
    ///
    /// # Errors
    ///
    /// [`PropertyError::NonFiniteValue`] with `index: None` when `value` is NaN
    /// or infinite.
    pub fn real(value: f64, unit: PropertyUnit) -> Result<Self, PropertyError> {
        let value = Self::Real { value, unit };
        value.validate()?;
        Ok(value)
    }

    pub(super) fn validate(&self) -> Result<(), PropertyError> {
        if let Self::Real { value, .. } = self {
            if !value.is_finite() {
                return Err(PropertyError::NonFiniteValue { index: None });
            }
        }
        Ok(())
    }
}

/// A scalar property view that borrows string storage from its owner or column.
///
/// Numerical values and units are copied; strings remain borrowed. Use
/// [`Self::to_value`] when an independently owned value is needed.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PropertyValueRef<'a> {
    /// A boolean.
    Bool(bool),
    /// A signed integer.
    Int(i64),
    /// A real number with its physical unit.
    Real {
        /// The magnitude, in `unit`.
        value: f64,
        /// The unit of `value`.
        unit: PropertyUnit,
    },
    /// A borrowed UTF-8 string.
    String(&'a str),
}

impl PropertyValueRef<'_> {
    /// Materializes an owned scalar, copying string storage when present.
    pub fn to_value(self) -> PropertyValue {
        match self {
            Self::Bool(value) => PropertyValue::Bool(value),
            Self::Int(value) => PropertyValue::Int(value),
            Self::Real { value, unit } => PropertyValue::Real { value, unit },
            Self::String(value) => PropertyValue::String(value.to_owned()),
        }
    }
}
