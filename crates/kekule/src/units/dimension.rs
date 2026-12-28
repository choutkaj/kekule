//! Base dimensions and their integer powers.

#[cfg(doc)]
use super::Unit;
use std::fmt;

pub(super) const DIMENSION_COUNT: usize = 7;

/// Independent physical dimensions supported by [`Unit`].
///
/// This enum is closed: the base dimensions define the unit system, so a new
/// variant would be a different system rather than an extension of this one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(usize)]
pub enum BaseDimension {
    /// Length, with SI reference unit the metre.
    Length = 0,
    /// Mass, with SI reference unit the kilogram.
    Mass = 1,
    /// Time, with SI reference unit the second.
    Time = 2,
    /// Thermodynamic temperature, with SI reference unit the kelvin.
    Temperature = 3,
    /// Amount of substance, with SI reference unit the mole.
    Amount = 4,
    /// Electric charge, with SI reference unit the coulomb.
    Charge = 5,
    /// Plane angle, with reference unit the radian; tracked as a dimension so
    /// that angles and dimensionless ratios are not interchangeable.
    Angle = 6,
}

/// Integer powers of the independent physical dimensions.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Dimension {
    pub(super) exponents: [i32; DIMENSION_COUNT],
}

impl Dimension {
    /// Every exponent zero.
    pub const DIMENSIONLESS: Self = Self::from_exponents([0; DIMENSION_COUNT]);
    /// [`BaseDimension::Length`] to the first power.
    pub const LENGTH: Self = Self::base(BaseDimension::Length);
    /// [`BaseDimension::Mass`] to the first power.
    pub const MASS: Self = Self::base(BaseDimension::Mass);
    /// [`BaseDimension::Time`] to the first power.
    pub const TIME: Self = Self::base(BaseDimension::Time);
    /// [`BaseDimension::Temperature`] to the first power.
    pub const TEMPERATURE: Self = Self::base(BaseDimension::Temperature);
    /// [`BaseDimension::Amount`] to the first power.
    pub const AMOUNT: Self = Self::base(BaseDimension::Amount);
    /// [`BaseDimension::Charge`] to the first power.
    pub const CHARGE: Self = Self::base(BaseDimension::Charge);
    /// [`BaseDimension::Angle`] to the first power.
    pub const ANGLE: Self = Self::base(BaseDimension::Angle);
    /// Molar mass (`Mass / Amount`).
    pub const MOLAR_MASS: Self = Self::from_exponents([0, 1, 0, 0, -1, 0, 0]);

    pub(super) const fn from_exponents(exponents: [i32; DIMENSION_COUNT]) -> Self {
        Self { exponents }
    }

    /// This dimension with the power of one base dimension replaced, for
    /// building composite dimensions:
    ///
    /// ```
    /// use kekule::units::{BaseDimension, Dimension};
    /// let velocity = Dimension::LENGTH.with_exponent(BaseDimension::Time, -1);
    /// assert_eq!(velocity.exponent(BaseDimension::Length), 1);
    /// assert_eq!(velocity.exponent(BaseDimension::Time), -1);
    /// ```
    #[must_use]
    pub const fn with_exponent(mut self, dimension: BaseDimension, exponent: i32) -> Self {
        self.exponents[dimension as usize] = exponent;
        self
    }

    /// `dimension` to the first power, every other exponent zero.
    pub const fn base(dimension: BaseDimension) -> Self {
        let mut exponents = [0; DIMENSION_COUNT];
        exponents[dimension as usize] = 1;
        Self { exponents }
    }

    /// The power of `dimension` in this dimension.
    pub const fn exponent(self, dimension: BaseDimension) -> i32 {
        self.exponents[dimension as usize]
    }

    /// Whether every exponent is zero.
    pub const fn is_dimensionless(self) -> bool {
        let mut index = 0;
        while index < DIMENSION_COUNT {
            if self.exponents[index] != 0 {
                return false;
            }
            index += 1;
        }
        true
    }

    pub(super) fn checked_multiply(self, other: Self) -> Option<Self> {
        let mut result = [0; DIMENSION_COUNT];
        let mut index = 0;
        while index < DIMENSION_COUNT {
            result[index] = self.exponents[index].checked_add(other.exponents[index])?;
            index += 1;
        }
        Some(Self::from_exponents(result))
    }

    pub(super) fn checked_divide(self, other: Self) -> Option<Self> {
        let mut result = [0; DIMENSION_COUNT];
        let mut index = 0;
        while index < DIMENSION_COUNT {
            result[index] = self.exponents[index].checked_sub(other.exponents[index])?;
            index += 1;
        }
        Some(Self::from_exponents(result))
    }

    pub(super) fn checked_powi(self, power: i32) -> Option<Self> {
        let mut result = [0; DIMENSION_COUNT];
        for (result, exponent) in result.iter_mut().zip(self.exponents) {
            *result = exponent.checked_mul(power)?;
        }
        Some(Self::from_exponents(result))
    }
}

impl fmt::Display for Dimension {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_dimensionless() {
            return formatter.write_str("dimensionless");
        }
        let labels = ["L", "M", "T", "Theta", "N", "Q", "A"];
        let mut first = true;
        for (label, exponent) in labels.into_iter().zip(self.exponents) {
            if exponent == 0 {
                continue;
            }
            if !first {
                formatter.write_str(" ")?;
            }
            first = false;
            if exponent == 1 {
                formatter.write_str(label)?;
            } else {
                write!(formatter, "{label}^{exponent}")?;
            }
        }
        Ok(())
    }
}
