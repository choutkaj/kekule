//! The periods of a set's periodic columns: [`Periods`].

use crate::properties::{Period, PropertyColumn, PropertyKey, PropertyTable, PropertyValue};

use super::{GeometryStorage, StructureSet, StructureSetError};

/// The period of each periodic column of a set, in key order, each key
/// once. A column with a period is a real column of the period's dimension,
/// or absent.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Periods(Vec<(PropertyKey, Period)>);

impl Periods {
    /// The periods, in key order.
    pub(crate) fn as_slice(&self) -> &[(PropertyKey, Period)] {
        &self.0
    }

    /// The period of the column `key`.
    pub(crate) fn get(&self, key: &PropertyKey) -> Option<Period> {
        self.position(key).ok().map(|index| self.0[index].1)
    }

    /// Gives the column `key` a period, or takes it away. Unchecked.
    pub(crate) fn set(&mut self, key: PropertyKey, period: Option<Period>) {
        match (self.position(&key), period) {
            (Ok(index), Some(period)) => self.0[index].1 = period,
            (Ok(index), None) => {
                self.0.remove(index);
            }
            (Err(index), Some(period)) => self.0.insert(index, (key, period)),
            (Err(_), None) => {}
        }
    }

    /// The periods `periods`, of keys in any order; the last period of a key
    /// counts. Unchecked.
    pub(crate) fn from_entries(periods: impl IntoIterator<Item = (PropertyKey, Period)>) -> Self {
        let mut result = Self::default();
        for (key, period) in periods {
            result.set(key, Some(period));
        }
        result
    }

    fn position(&self, key: &PropertyKey) -> Result<usize, usize> {
        self.0.binary_search_by(|(other, _)| other.cmp(key))
    }

    /// Checks that each column with a period is a real column of the
    /// period's dimension in `columns`, or absent.
    pub(crate) fn check_columns<R>(
        &self,
        columns: &PropertyTable<R>,
    ) -> Result<(), StructureSetError> {
        for (key, period) in &self.0 {
            if let Some(column) = columns.get(key) {
                check_column(key, column, *period)?;
            }
        }
        Ok(())
    }

    /// Checks that `column`, stored under `key`, keeps a periodic column
    /// real numbers of its period's dimension.
    pub(crate) fn check_insert(
        &self,
        key: &PropertyKey,
        column: &PropertyColumn,
    ) -> Result<(), StructureSetError> {
        match self.get(key) {
            Some(period) if !column.is_all_missing() => check_column(key, column, period),
            _ => Ok(()),
        }
    }

    /// Checks that `value`, written to the column `key`, keeps a periodic
    /// column real numbers of its period's dimension.
    pub(crate) fn check_value(
        &self,
        key: &PropertyKey,
        value: Option<&PropertyValue>,
    ) -> Result<(), StructureSetError> {
        let Some(period) = self.get(key) else {
            return Ok(());
        };
        match value {
            None => Ok(()),
            Some(PropertyValue::Real { unit, .. }) if unit.is_compatible(period.unit()) => Ok(()),
            Some(_) => Err(StructureSetError::PeriodColumn { key: key.clone() }),
        }
    }
}

/// Checks that `column`, under `key`, holds real numbers of `period`'s
/// dimension.
fn check_column(
    key: &PropertyKey,
    column: &PropertyColumn,
    period: Period,
) -> Result<(), StructureSetError> {
    match column {
        PropertyColumn::Real { unit, .. } if unit.is_compatible(period.unit()) => Ok(()),
        _ => Err(StructureSetError::PeriodColumn { key: key.clone() }),
    }
}

impl<S: GeometryStorage> StructureSet<S> {
    /// The period of the column `key`, when its values lie on a circle, such
    /// as a dihedral's from −180° to 180°.
    ///
    /// A period belongs to its column's key, as the sampling record's names
    /// do: the column keeps it through the operations that keep columns, and
    /// a column joined from a frame table takes the table's
    /// ([`Self::join_frames`]).
    ///
    /// ```
    /// use kekule::properties::{Period, PropertyColumn, PropertyKey};
    /// use kekule::structure::{Geometry, Positions, StructureSet};
    /// use kekule::units::{Quantity, DEGREE};
    ///
    /// let topology = kekule::smiles::to_topology("O")?;
    /// let geometry = || Geometry::new(Positions::zeros(topology.atom_count()));
    /// let mut set = StructureSet::from_geometries(topology.clone(), [geometry(), geometry()])?;
    /// let phi = PropertyKey::new("cv.phi")?;
    /// set.columns_mut().insert(
    ///     phi.clone(),
    ///     PropertyColumn::Real { unit: DEGREE, values: vec![Some(179.0), Some(-179.0)] },
    /// )?;
    /// let period = Period::new(Quantity::new(-180.0, DEGREE), Quantity::new(180.0, DEGREE))?;
    /// set.set_period(phi.clone(), Some(period))?;
    /// assert_eq!(set.period(&phi), Some(period));
    /// // The column stays real angles.
    /// assert!(set.columns_mut().insert(phi.clone(), PropertyColumn::Int(vec![Some(1), None])).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn period(&self, key: &PropertyKey) -> Option<Period> {
        self.periods.get(key)
    }

    /// The period of every periodic column, in key order.
    pub fn periods(&self) -> &[(PropertyKey, Period)] {
        self.periods.as_slice()
    }

    /// Gives the column `key` a period, or takes it away. Failure changes
    /// nothing.
    ///
    /// The column must be a real column of the period's dimension, or
    /// absent: a column without values. Edits that would put other values in
    /// it fail while it has a period.
    ///
    /// # Errors
    ///
    /// [`StructureSetError::PeriodColumn`] when the set's column `key` holds
    /// other values than real numbers of the period's dimension.
    pub fn set_period(
        &mut self,
        key: PropertyKey,
        period: Option<Period>,
    ) -> Result<(), StructureSetError> {
        if let (Some(period), Some(column)) = (period, self.columns.get(&key)) {
            check_column(&key, column, period)?;
        }
        self.periods.set(key, period);
        Ok(())
    }
}
