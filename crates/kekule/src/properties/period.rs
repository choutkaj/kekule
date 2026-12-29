//! The period of a periodic real column: [`Period`].

use super::{PropertyError, PropertyUnit};

/// The period of a periodic real column, such as a dihedral: its values lie
/// on a circle from [`Self::min`] up to [`Self::max`], where `max` is `min`
/// again, both in [`Self::unit`].
///
/// Means, histograms, and free-energy maps of such a column go round the
/// circle: on the period from −180° to 180°, 179° and −179° are 2° apart.
/// The period only describes the values; it does not wrap or check them.
///
/// ```
/// use kekule::properties::{Period, PropertyUnit};
///
/// let period = Period::new(-180.0, 180.0, PropertyUnit::Degree)?;
/// assert_eq!(period.length(), 360.0);
/// assert!(Period::new(1.0, 1.0, PropertyUnit::Degree).is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Period {
    min: f64,
    max: f64,
    unit: PropertyUnit,
}

impl Period {
    /// The period from `min` up to `max`, both in `unit`.
    ///
    /// # Errors
    ///
    /// [`PropertyError::NonFiniteValue`] for a bound or a length that is not
    /// finite, and [`PropertyError::InvalidPeriod`] when `min` is not below
    /// `max`.
    pub fn new(min: f64, max: f64, unit: PropertyUnit) -> Result<Self, PropertyError> {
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

    /// Where the period starts, in [`Self::unit`].
    pub const fn min(&self) -> f64 {
        self.min
    }

    /// Where the period ends, which is [`Self::min`] again, in
    /// [`Self::unit`].
    pub const fn max(&self) -> f64 {
        self.max
    }

    /// The length of the period: [`Self::max`] minus [`Self::min`].
    pub fn length(&self) -> f64 {
        self.max - self.min
    }

    /// The unit of the bounds.
    pub const fn unit(&self) -> PropertyUnit {
        self.unit
    }
}
