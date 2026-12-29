use crate::diagnostics::{Countable, IndexOutOfRange, LengthMismatch};
use std::fmt;
use std::sync::Arc;

use crate::math::Point3;
use crate::units::Length;

/// A dense numerical coordinate array, in nm.
///
/// `Positions` has no topology context. Structural owners such as [`super::Structure`]
/// validate its length and translate semantic atom identifiers to dense indices.
/// Construction takes nm, ångström or bohr and stores nm. Non-finite values
/// are rejected.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Positions {
    // Shared by clones until one is written, so copying a structure or starting
    // an editor from one copies no coordinates.
    values: Arc<Vec<Point3>>,
}

/// Whether `indices` selects every row of `len` in order.
pub(crate) fn is_identity(indices: &[usize], len: usize) -> bool {
    indices.len() == len && indices.iter().enumerate().all(|(row, &index)| row == index)
}

impl Positions {
    /// Publishes a checked sparse batch without cloning the complete array.
    pub(super) fn set_canonical_batch(
        &mut self,
        values: &[(usize, Point3)],
    ) -> Result<(), DenseArrayError> {
        for &(index, point) in values {
            if index >= self.values.len() {
                return Err(DenseArrayError::IndexOutOfRange(IndexOutOfRange::new(
                    Countable::Row,
                    index,
                    self.values.len(),
                )));
            }
            if !point.is_finite() {
                return Err(DenseArrayError::NonFinite { index });
            }
        }
        if values.is_empty() {
            return Ok(());
        }
        let stored = Arc::make_mut(&mut self.values);
        for &(index, point) in values {
            stored[index] = point;
        }
        Ok(())
    }

    pub(crate) fn try_reserve(
        &mut self,
        additional: usize,
    ) -> Result<(), std::collections::TryReserveError> {
        Arc::make_mut(&mut self.values).try_reserve(additional)
    }
    pub(super) fn resize_canonical(&mut self, len: usize) {
        if len != self.values.len() {
            Arc::make_mut(&mut self.values).resize(len, Point3::origin());
        }
    }
    pub(crate) fn extend_canonical(&mut self, positions: &Positions) {
        if !positions.is_empty() {
            Arc::make_mut(&mut self.values).extend_from_slice(&positions.values);
        }
    }

    /// Takes coordinates in nm, checking that every one is finite. A `Vec`
    /// keeps its allocation.
    pub fn from_nm(positions: impl Into<Vec<Point3>>) -> Result<Self, DenseArrayError> {
        let values = positions.into();
        if let Some(index) = values.iter().position(|point| !point.is_finite()) {
            return Err(DenseArrayError::NonFinite { index });
        }
        Ok(Self {
            values: Arc::new(values),
        })
    }

    /// Takes coordinates in ångström, converting them to nm.
    pub fn from_angstrom(positions: impl Into<Vec<Point3>>) -> Result<Self, DenseArrayError> {
        Self::from_scaled(positions.into(), Length::from_angstrom(1.0).as_nm())
    }

    /// Takes coordinates in bohr, converting them to nm.
    pub fn from_bohr(positions: impl Into<Vec<Point3>>) -> Result<Self, DenseArrayError> {
        Self::from_scaled(positions.into(), Length::from_bohr(1.0).as_nm())
    }

    /// Takes coordinates in a unit that `factor` converts to nm.
    pub(crate) fn from_scaled(
        mut values: Vec<Point3>,
        factor: f64,
    ) -> Result<Self, DenseArrayError> {
        if factor == 1.0 {
            return Self::from_nm(values);
        }
        for (index, point) in values.iter_mut().enumerate() {
            *point = Point3::new(point.x * factor, point.y * factor, point.z * factor);
            if !point.is_finite() {
                return Err(DenseArrayError::NonFinite { index });
            }
        }
        Ok(Self {
            values: Arc::new(values),
        })
    }

    /// Transfers the coordinate vector, in nm.
    pub fn into_values(self) -> Vec<Point3> {
        Arc::unwrap_or_clone(self.values)
    }

    /// Constructs a zero-filled coordinate array with `len` entries.
    pub fn zeros(len: usize) -> Self {
        Self {
            values: Arc::new(vec![Point3::origin(); len]),
        }
    }

    /// Number of coordinate rows.
    pub fn len(&self) -> usize {
        self.values.len()
    }

    /// Whether the array holds no coordinates.
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    /// Borrows all coordinates, in nm.
    pub fn values(&self) -> &[Point3] {
        self.values.as_slice()
    }

    /// Copies a deterministic dense projection in the requested index order.
    /// Selecting every row in order shares this array instead.
    pub fn select_indices(&self, indices: &[usize]) -> Result<Self, DenseArrayError> {
        if is_identity(indices, self.len()) {
            return Ok(self.clone());
        }
        let len = self.values.len();
        if let Some(&index) = indices.iter().find(|&&index| index >= len) {
            return Err(DenseArrayError::IndexOutOfRange(IndexOutOfRange::new(
                Countable::Row,
                index,
                len,
            )));
        }
        let values = indices.iter().map(|&index| self.values[index]).collect();
        Ok(Self {
            values: Arc::new(values),
        })
    }

    /// One position in nm, or `None` when `index` is out of range.
    pub fn get(&self, index: usize) -> Option<Point3> {
        self.values.get(index).copied()
    }

    /// Replaces one position, in nm, after checking that it is finite.
    pub fn set(&mut self, index: usize, point: Point3) -> Result<(), DenseArrayError> {
        if !point.is_finite() {
            return Err(DenseArrayError::NonFinite { index });
        }
        let len = self.values.len();
        if index >= len {
            return Err(DenseArrayError::IndexOutOfRange(IndexOutOfRange::new(
                Countable::Row,
                index,
                len,
            )));
        }
        Arc::make_mut(&mut self.values)[index] = point;
        Ok(())
    }

    /// Replaces all positions, in nm, transactionally while reusing the
    /// current allocation when the capacity permits.
    pub fn set_all(&mut self, positions: &[Point3]) -> Result<(), DenseArrayError> {
        self.validate_all(positions)?;
        self.copy_from_validated(positions, 1.0);
        Ok(())
    }

    /// Validates a complete replacement, in nm, without changing this array.
    pub fn validate_all(&self, positions: &[Point3]) -> Result<(), DenseArrayError> {
        self.validate_scaled(positions, 1.0)
    }

    /// Validates a complete replacement in a unit that `factor` converts
    /// to nm.
    pub(crate) fn validate_scaled(
        &self,
        source: &[Point3],
        factor: f64,
    ) -> Result<(), DenseArrayError> {
        if source.len() != self.len() {
            return Err(DenseArrayError::CountMismatch(LengthMismatch::new(
                Countable::Row,
                self.len(),
                source.len(),
            )));
        }
        for (index, point) in source.iter().copied().enumerate() {
            let converted = Point3::new(point.x * factor, point.y * factor, point.z * factor);
            if !converted.is_finite() {
                return Err(DenseArrayError::NonFinite { index });
            }
        }
        Ok(())
    }

    /// The coordinates for writing in place, copied first when a clone
    /// shares them. The caller keeps every value finite.
    pub(crate) fn as_mut_slice(&mut self) -> &mut [Point3] {
        Arc::make_mut(&mut self.values).as_mut_slice()
    }

    pub(crate) fn copy_from_validated(&mut self, source: &[Point3], factor: f64) {
        let values = Arc::make_mut(&mut self.values);
        for (destination, source) in values.iter_mut().zip(source.iter().copied()) {
            *destination = Point3::new(source.x * factor, source.y * factor, source.z * factor);
        }
    }
}

/// Invalid dense per-atom state: positions, velocities, forces and per-atom
/// scalars. Every `index` is a dense row, the atom's position in the
/// topology's dense atom order.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DenseArrayError {
    /// The dense row index is outside an array of `len` rows.
    IndexOutOfRange(IndexOutOfRange),
    /// The array has the wrong number of rows.
    CountMismatch(LengthMismatch),
    /// The value at dense row `index` is not finite.
    NonFinite {
        /// The row.
        index: usize,
    },
}

impl fmt::Display for DenseArrayError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::IndexOutOfRange(error) => error.fmt(formatter),
            Self::CountMismatch(error) => error.fmt(formatter),
            Self::NonFinite { index } => {
                write!(formatter, "The value in row {index} is not finite.")
            }
        }
    }
}

impl std::error::Error for DenseArrayError {}
