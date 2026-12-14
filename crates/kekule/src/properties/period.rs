//! The period of a periodic real column: [`Period`].

use crate::units::{Quantity, Unit};

use super::PropertyError;

/// The period of a periodic real column, such as a dihedral: its values lie
/// on a circle from [`Self::min`] up to [`Self::max`], where `max` is `min`
/// again.
///
/// Means, histograms, and free-energy maps of such a column go round the
/// circle: on the period from −180° to 180°, 179° and −179° are 2° apart.
/// The period only describes the values; it does not wrap or check them.
///
/// ```
/// use kekule::properties::Period;
/// use kekule::units::{Quantity, DEGREE};
///
/// let period = Period::new(Quantity::new(-180.0, DEGREE), Quantity::new(180.0, DEGREE))?;
/// assert_eq!(period.length(), Quantity::new(360.0, DEGREE));
/// assert!(Period::new(Quantity::new(1.0, DEGREE), Quantity::new(1.0, DEGREE)).is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Period {
    min: f64,
    max: f64,
    unit: Unit,
}

impl Period {
    /// The period from `min` up to `max`, in the unit of `min`.
    ///
    /// # Errors
    ///
    /// [`PropertyError::Unit`] when `max` does not convert to the unit of
    /// `min`, [`PropertyError::NonFiniteValue`] for a bound or a length that
    /// is not finite, and [`PropertyError::InvalidPeriod`] when `min` is not
    /// below `max`.
    pub fn new(min: Quantity<f64>, max: Quantity<f64>) -> Result<Self, PropertyError> {
        let unit = min.unit();
        let (min, max) = (min.into_value(), max.value_in(unit)?);
        if !min.is_finite() || !max.is_finite() {
            return Err(PropertyError::NonFiniteValue { index: None });
        }
        if min >= max {
            return Err(PropertyError::InvalidPeriod);
        }
        if !(max - min).is_finite() {
            return Err(PropertyError::NonFiniteValue { index: None });
        }
        Ok(Self { min, max, unit })
    }

    /// Where the period starts.
    pub const fn min(&self) -> Quantity<f64> {
        Quantity::new(self.min, self.unit)
    }

    /// Where the period ends, which is [`Self::min`] again.
    pub const fn max(&self) -> Quantity<f64> {
        Quantity::new(self.max, self.unit)
    }

    /// The length of the period: [`Self::max`] minus [`Self::min`].
    pub fn length(&self) -> Quantity<f64> {
        Quantity::new(self.max - self.min, self.unit)
    }

    /// The unit of the bounds.
    pub const fn unit(&self) -> Unit {
        self.unit
    }
}
