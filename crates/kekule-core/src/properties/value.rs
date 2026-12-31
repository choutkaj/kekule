//! Single property values, owned and borrowed.
use crate::diagnostics::EditError;

/// One generic scalar annotation.
///
/// Stored real values are finite; [`Self::real`] validates one, and storing
/// a value validates it.
#[derive(Debug, Clone, PartialEq)]
pub enum PropertyValue {
    /// A boolean.
    Bool(bool),
    /// A signed integer.
    Int(i64),
    /// A real number, in the unit the key's documentation states.
    Real(f64),
    /// A UTF-8 string.
    String(String),
}

impl PropertyValue {
    /// Borrows this scalar without copying its string storage.
    pub fn as_ref(&self) -> PropertyValueRef<'_> {
        match self {
            Self::Bool(value) => PropertyValueRef::Bool(*value),
            Self::Int(value) => PropertyValueRef::Int(*value),
            Self::Real(value) => PropertyValueRef::Real(*value),
            Self::String(value) => PropertyValueRef::String(value),
        }
    }

    /// A [`Self::Real`] value.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite) with `index: None` when `value` is NaN
    /// or infinite.
    pub fn real(value: f64) -> Result<Self, EditError> {
        let value = Self::Real(value);
        value.validate()?;
        Ok(value)
    }

    pub(super) fn validate(&self) -> Result<(), EditError> {
        if let Self::Real(value) = self {
            if !value.is_finite() {
                return Err(EditError::non_finite_property(None));
            }
        }
        Ok(())
    }
}

/// A scalar property view that borrows string storage from its owner or column.
///
/// Numerical values are copied; strings remain borrowed. Use
/// [`Self::to_value`] when an independently owned value is needed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PropertyValueRef<'a> {
    /// A boolean.
    Bool(bool),
    /// A signed integer.
    Int(i64),
    /// A real number, in the unit the key's documentation states.
    Real(f64),
    /// A borrowed UTF-8 string.
    String(&'a str),
}

impl PropertyValueRef<'_> {
    /// Materializes an owned scalar, copying string storage when present.
    pub fn to_value(self) -> PropertyValue {
        match self {
            Self::Bool(value) => PropertyValue::Bool(value),
            Self::Int(value) => PropertyValue::Int(value),
            Self::Real(value) => PropertyValue::Real(value),
            Self::String(value) => PropertyValue::String(value.to_owned()),
        }
    }
}
