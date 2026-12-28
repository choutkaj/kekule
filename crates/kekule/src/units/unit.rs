//! Units: a dimension, a linear scale, and an optional symbol.

use super::{Dimension, UnitError};
use std::fmt;

/// A linear physical unit represented by dimensions and a reference scale.
///
/// `scale` converts a magnitude in this unit to the reference SI-scale unit for
/// its dimensions. Quantity values are not normalized eagerly; the scale is
/// used only for explicit conversions.
///
/// Every unit has a finite, strictly positive scale. Compose units with
/// [`Self::try_mul`], [`Self::try_div`], and [`Self::try_powi`], which reject
/// a scale or dimension exponent that cannot be represented.
#[derive(Debug, Clone, Copy)]
pub struct Unit {
    pub(super) dimension: Dimension,
    pub(super) scale: f64,
    pub(super) symbol: Option<&'static str>,
}

impl Unit {
    /// Creates a custom linear unit.
    ///
    /// The scale converts a value in this unit to the SI-scale reference for
    /// `dimension`. Symbols are static so [`Unit`] remains a small `Copy` value.
    ///
    /// # Errors
    ///
    /// [`UnitError::InvalidScale`] when `scale` is not finite and strictly
    /// positive.
    pub fn new(
        dimension: Dimension,
        scale: f64,
        symbol: Option<&'static str>,
    ) -> Result<Self, UnitError> {
        if !scale.is_finite() || scale <= 0.0 {
            return Err(UnitError::InvalidScale(scale));
        }
        Ok(Self {
            dimension,
            scale,
            symbol,
        })
    }

    pub(super) const fn named(dimension: Dimension, scale: f64, symbol: &'static str) -> Self {
        Self {
            dimension,
            scale,
            symbol: Some(symbol),
        }
    }

    /// The physical dimension of the unit.
    pub const fn dimension(self) -> Dimension {
        self.dimension
    }

    /// Returns the multiplier from this unit to its SI-scale reference.
    pub const fn scale(self) -> f64 {
        self.scale
    }

    /// Whether the unit's dimension is dimensionless.
    pub const fn is_dimensionless(self) -> bool {
        self.dimension.is_dimensionless()
    }

    /// Whether `other` has the same dimension, so that values convert between
    /// the two units.
    pub fn is_compatible(self, other: Self) -> bool {
        self.dimension == other.dimension
    }

    /// The display symbol, or `None` for an unnamed custom or composed unit.
    ///
    /// The symbol is presentational: equality compares dimension and scale
    /// only.
    pub const fn symbol(self) -> Option<&'static str> {
        self.symbol
    }

    /// Returns a finite, strictly positive factor for a compatible unit.
    ///
    /// A ratio that overflows or underflows to zero returns
    /// [`UnitError::UnrepresentableConversion`], even if a particular quantity
    /// could be converted using a different order of arithmetic operations.
    ///
    /// # Errors
    ///
    /// [`UnitError::IncompatibleUnits`] when the dimensions differ, and
    /// [`UnitError::UnrepresentableConversion`] as above.
    pub fn conversion_factor_to(self, other: Self) -> Result<f64, UnitError> {
        if !self.is_compatible(other) {
            return Err(UnitError::IncompatibleUnits {
                from: self,
                to: other,
            });
        }
        let factor = self.scale / other.scale;
        if !factor.is_finite() || factor <= 0.0 {
            return Err(UnitError::UnrepresentableConversion {
                from: self,
                to: other,
            });
        }
        Ok(factor)
    }

    /// Multiplies units, rejecting scale underflow/overflow or exponent overflow.
    ///
    /// # Errors
    ///
    /// [`UnitError::DimensionOverflow`] when an exponent overflows `i32`, and
    /// [`UnitError::InvalidScale`] when the product scale is not finite and
    /// strictly positive.
    pub fn try_mul(self, other: Self) -> Result<Self, UnitError> {
        let dimension = self
            .dimension
            .checked_multiply(other.dimension)
            .ok_or(UnitError::DimensionOverflow)?;
        Self::new(dimension, self.scale * other.scale, None)
    }

    /// Divides units, rejecting scale underflow/overflow or exponent overflow.
    ///
    /// # Errors
    ///
    /// As [`Self::try_mul`].
    pub fn try_div(self, other: Self) -> Result<Self, UnitError> {
        let dimension = self
            .dimension
            .checked_divide(other.dimension)
            .ok_or(UnitError::DimensionOverflow)?;
        Self::new(dimension, self.scale / other.scale, None)
    }

    /// Raises a unit to an integer power, rejecting an unrepresentable result.
    ///
    /// # Errors
    ///
    /// As [`Self::try_mul`].
    pub fn try_powi(self, power: i32) -> Result<Self, UnitError> {
        let dimension = self
            .dimension
            .checked_powi(power)
            .ok_or(UnitError::DimensionOverflow)?;
        Self::new(dimension, self.scale.powi(power), None)
    }
}

impl PartialEq for Unit {
    fn eq(&self, other: &Self) -> bool {
        self.dimension == other.dimension && self.scale == other.scale
    }
}

impl fmt::Display for Unit {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        if let Some(symbol) = self.symbol {
            formatter.write_str(symbol)
        } else if self.is_dimensionless() && self.scale == 1.0 {
            formatter.write_str("1")
        } else {
            write!(formatter, "{} [{}]", self.scale, self.dimension)
        }
    }
}
