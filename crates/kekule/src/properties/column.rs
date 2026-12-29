//! Typed property columns.

use super::{
    validate_value_for_column, PropertyError, PropertyKey, PropertyUnit, PropertyValue,
    PropertyValueRef,
};
use crate::failure::{Countable, IndexOutOfRange};

/// One homogeneous optional-valued property column.
///
/// Element `i` is the cell of row `i`; `None` is a missing cell. Storing a
/// column requires every real value to be finite.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PropertyColumn {
    /// Boolean cells.
    Bool(Vec<Option<bool>>),
    /// Signed integer cells.
    Int(Vec<Option<i64>>),
    /// Real cells sharing one unit.
    Real {
        /// The unit of every value.
        unit: PropertyUnit,
        /// The magnitudes, in `unit`.
        values: Vec<Option<f64>>,
    },
    /// UTF-8 string cells.
    String(Vec<Option<String>>),
}

impl PropertyColumn {
    /// The number of cells, missing ones included.
    pub fn len(&self) -> usize {
        match self {
            Self::Bool(values) => values.len(),
            Self::Int(values) => values.len(),
            Self::Real { values, .. } => values.len(),
            Self::String(values) => values.len(),
        }
    }

    /// Whether the column has no cells.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Whether every cell is missing; true for an empty column.
    pub fn is_all_missing(&self) -> bool {
        match self {
            Self::Bool(values) => values.iter().all(Option::is_none),
            Self::Int(values) => values.iter().all(Option::is_none),
            Self::Real { values, .. } => values.iter().all(Option::is_none),
            Self::String(values) => values.iter().all(Option::is_none),
        }
    }

    /// Reads a scalar, copying string storage. See [`Self::value_ref`] to borrow.
    ///
    /// # Errors
    ///
    /// As [`Self::value_ref`].
    pub fn value(&self, index: usize) -> Result<Option<PropertyValue>, PropertyError> {
        self.value_ref(index)
            .map(|value| value.map(PropertyValueRef::to_value))
    }

    /// Borrows one cell without allocating; a missing cell is `None`.
    ///
    /// # Errors
    ///
    /// [`PropertyError::InvalidIndex`] when `index` is outside the column.
    pub fn value_ref(&self, index: usize) -> Result<Option<PropertyValueRef<'_>>, PropertyError> {
        if index >= self.len() {
            return Err(PropertyError::InvalidIndex(IndexOutOfRange::new(
                Countable::Row,
                index,
                self.len(),
            )));
        }
        Ok(match self {
            Self::Bool(values) => values[index].map(PropertyValueRef::Bool),
            Self::Int(values) => values[index].map(PropertyValueRef::Int),
            Self::Real { unit, values } => {
                values[index].map(|value| PropertyValueRef::Real { value, unit: *unit })
            }
            Self::String(values) => values[index].as_deref().map(PropertyValueRef::String),
        })
    }

    /// Checks that `value` can be stored in this column under `key`, as
    /// [`PropertyTableMut::set_value`] would store it.
    pub(crate) fn check_value(
        &self,
        key: &PropertyKey,
        value: &PropertyValue,
    ) -> Result<(), PropertyError> {
        validate_value_for_column(self, key, 0, Some(value.clone())).map(drop)
    }

    pub(super) fn validate(&self) -> Result<(), PropertyError> {
        if let Self::Real { values, .. } = self {
            if let Some(index) = values
                .iter()
                .position(|value| value.is_some_and(|value| !value.is_finite()))
            {
                return Err(PropertyError::NonFiniteValue { index: Some(index) });
            }
        }
        Ok(())
    }

    pub(super) fn converted_to(self, unit: PropertyUnit) -> Result<Self, PropertyError> {
        let Self::Real {
            unit: source_unit,
            values,
        } = self
        else {
            return Ok(self);
        };
        let factor =
            source_unit
                .conversion_factor_to(unit)
                .ok_or(PropertyError::IncompatibleUnits {
                    column: unit,
                    value: source_unit,
                })?;
        let values = values
            .into_iter()
            .enumerate()
            .map(|(index, value)| {
                let converted = value.map(|value| value * factor);
                if converted.is_some_and(|value| !value.is_finite()) {
                    return Err(PropertyError::NonFiniteValue { index: Some(index) });
                }
                Ok(converted)
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self::Real { unit, values })
    }

    pub(super) fn select_indices(&self, indices: &[usize]) -> Self {
        match self {
            Self::Bool(values) => Self::Bool(indices.iter().map(|index| values[*index]).collect()),
            Self::Int(values) => Self::Int(indices.iter().map(|index| values[*index]).collect()),
            Self::Real { unit, values } => Self::Real {
                unit: *unit,
                values: indices.iter().map(|index| values[*index]).collect(),
            },
            Self::String(values) => {
                Self::String(indices.iter().map(|index| values[*index].clone()).collect())
            }
        }
    }

    pub(super) fn select_optional_indices(&self, indices: &[Option<usize>]) -> Self {
        match self {
            Self::Bool(values) => Self::Bool(
                indices
                    .iter()
                    .map(|index| index.and_then(|index| values[index]))
                    .collect(),
            ),
            Self::Int(values) => Self::Int(
                indices
                    .iter()
                    .map(|index| index.and_then(|index| values[index]))
                    .collect(),
            ),
            Self::Real { unit, values } => Self::Real {
                unit: *unit,
                values: indices
                    .iter()
                    .map(|index| index.and_then(|index| values[index]))
                    .collect(),
            },
            Self::String(values) => Self::String(
                indices
                    .iter()
                    .map(|index| index.and_then(|index| values[index].clone()))
                    .collect(),
            ),
        }
    }

    pub(super) fn populated_len(&self) -> usize {
        match self {
            Self::Bool(values) => values.iter().filter(|value| value.is_some()).count(),
            Self::Int(values) => values.iter().filter(|value| value.is_some()).count(),
            Self::Real { values, .. } => values.iter().filter(|value| value.is_some()).count(),
            Self::String(values) => values.iter().filter(|value| value.is_some()).count(),
        }
    }

    pub(crate) fn is_populated_at(&self, index: usize) -> bool {
        match self {
            Self::Bool(values) => values[index].is_some(),
            Self::Int(values) => values[index].is_some(),
            Self::Real { values, .. } => values[index].is_some(),
            Self::String(values) => values[index].is_some(),
        }
    }

    pub(super) fn resize_missing(&mut self, len: usize) {
        match self {
            Self::Bool(values) => values.resize(len, None),
            Self::Int(values) => values.resize(len, None),
            Self::Real { values, .. } => values.resize(len, None),
            Self::String(values) => values.resize(len, None),
        }
    }

    pub(super) fn remove(&mut self, index: usize) {
        match self {
            Self::Bool(values) => {
                values.remove(index);
            }
            Self::Int(values) => {
                values.remove(index);
            }
            Self::Real { values, .. } => {
                values.remove(index);
            }
            Self::String(values) => {
                values.remove(index);
            }
        }
    }

    pub(super) fn clear(&mut self, index: usize) {
        match self {
            Self::Bool(values) => values[index] = None,
            Self::Int(values) => values[index] = None,
            Self::Real { values, .. } => values[index] = None,
            Self::String(values) => values[index] = None,
        }
    }
}
