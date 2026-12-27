use crate::diagnostics::{Countable, LengthMismatch};
use std::sync::Arc;

use crate::structure::DenseArrayError;
use crate::topology::TopologyAtomIndex;
use crate::units::{Quantity, SQUARE_NANOMETER};

use super::geometry_validation::atom_row;
use super::StructureError;

/// One optional per-atom scalar column in dense atom order, such as the
/// occupancies or B-factors of a structure or geometry.
///
/// The column is allocated on its first recorded value; a column whose values
/// are all missing equals one that was never recorded. Atom indices are checked
/// against the owner's atom count `len`.
#[derive(Debug, Clone, Default)]
pub(crate) struct AtomScalars(Option<Arc<Vec<Option<f64>>>>);

impl PartialEq for AtomScalars {
    fn eq(&self, other: &Self) -> bool {
        match (&self.0, &other.0) {
            (Some(left), Some(right)) => left == right,
            (Some(values), None) | (None, Some(values)) => values.iter().all(Option::is_none),
            (None, None) => true,
        }
    }
}

impl AtomScalars {
    /// Every value in dense atom order, or `None` when none was recorded.
    pub(crate) fn values(&self) -> Option<&[Option<f64>]> {
        self.0.as_deref().map(Vec::as_slice)
    }

    /// One recorded value, or `None` when it is unset or `atom` is out of range.
    pub(crate) fn get(&self, atom: TopologyAtomIndex) -> Option<f64> {
        self.0.as_ref()?.get(atom.index()).copied().flatten()
    }

    /// Sets or clears one value; values must be finite.
    pub(crate) fn set(
        &mut self,
        atom: TopologyAtomIndex,
        len: usize,
        value: Option<f64>,
    ) -> Result<(), StructureError> {
        let row = atom_row(len, atom)?;
        self.set_row(row, len, value)
    }

    /// Replaces every value in dense atom order, or clears them all.
    pub(crate) fn replace(
        &mut self,
        len: usize,
        values: Option<Vec<Option<f64>>>,
    ) -> Result<(), StructureError> {
        if let Some(values) = &values {
            if values.len() != len {
                return Err(StructureError::Positions(Box::new(
                    DenseArrayError::CountMismatch(LengthMismatch::new(
                        Countable::Row,
                        len,
                        values.len(),
                    )),
                )));
            }
            if let Some(index) = values
                .iter()
                .position(|value| value.is_some_and(|value| !value.is_finite()))
            {
                return Err(StructureError::Positions(Box::new(
                    DenseArrayError::NonFinite { index },
                )));
            }
        }
        self.0 = values
            .filter(|values| values.iter().any(Option::is_some))
            .map(Arc::new);
        Ok(())
    }

    /// The given rows in order; selecting every row in order shares the
    /// values instead of copying them.
    pub(crate) fn select(&self, rows: &[usize]) -> Self {
        Self(self.0.as_ref().map(|values| {
            if super::positions::is_identity(rows, values.len()) {
                Arc::clone(values)
            } else {
                Arc::new(rows.iter().map(|row| values[*row]).collect())
            }
        }))
    }

    pub(crate) fn resize(&mut self, len: usize) {
        if let Some(values) = &mut self.0 {
            if values.len() != len {
                Arc::make_mut(values).resize(len, None);
            }
        }
    }

    pub(crate) fn clear(&mut self, row: usize) {
        if let Some(values) = &mut self.0 {
            if values[row].is_some() {
                Arc::make_mut(values)[row] = None;
            }
        }
    }

    /// Copies every source row into the given destination rows of an owner
    /// with `len` atoms.
    pub(crate) fn copy_rows_from(&mut self, source: &Self, rows: &[usize], len: usize) {
        if let Some(values) = source.values() {
            for (&row, value) in rows.iter().zip(values) {
                self.set_row(row, len, *value)
                    .expect("source values are finite");
            }
        }
    }

    fn set_row(
        &mut self,
        row: usize,
        len: usize,
        value: Option<f64>,
    ) -> Result<(), StructureError> {
        if value.is_some_and(|value| !value.is_finite()) {
            return Err(StructureError::Positions(Box::new(
                DenseArrayError::NonFinite { index: row },
            )));
        }
        match (&mut self.0, value) {
            (Some(values), value) => {
                if values[row] != value {
                    Arc::make_mut(values)[row] = value;
                }
            }
            (None, Some(value)) => {
                let mut values = vec![None; len];
                values[row] = Some(value);
                self.0 = Some(Arc::new(values));
            }
            (None, None) => {}
        }
        Ok(())
    }
}

/// Converts one B-factor to the stored square nanometres.
pub(crate) fn canonical_b_factor(
    value: Option<Quantity<f64>>,
) -> Result<Option<f64>, StructureError> {
    Ok(value
        .map(|value| value.into_unit(SQUARE_NANOMETER).map(Quantity::into_value))
        .transpose()?)
}

/// Converts a B-factor column to the stored square nanometres.
pub(crate) fn canonical_b_factors(
    values: Option<Quantity<Vec<Option<f64>>>>,
) -> Result<Option<Vec<Option<f64>>>, StructureError> {
    values
        .map(|values| {
            let factor = values.unit().conversion_factor_to(SQUARE_NANOMETER)?;
            Ok(values
                .into_value()
                .into_iter()
                .map(|value| value.map(|value| value * factor))
                .collect())
        })
        .transpose()
}

/// Reads one stored B-factor with its unit.
pub(crate) fn b_factor_quantity(value: Option<f64>) -> Option<Quantity<f64>> {
    value.map(|value| Quantity::new(value, SQUARE_NANOMETER))
}

/// Reads a stored B-factor column with its unit.
pub(crate) fn b_factor_quantities(values: &AtomScalars) -> Option<Quantity<&[Option<f64>]>> {
    values
        .values()
        .map(|values| Quantity::new(values, SQUARE_NANOMETER))
}
