//! Quantities, and the sealed scaling of their values.

use super::{Unit, UnitError};
use std::cmp::Ordering;
use std::ops::{Div, Mul, Neg};

/// A value or collection paired with one physical unit.
///
/// Equality and scalar ordering compare stored representations. Different units
/// are unordered; convert with [`Self::value_in`] for physical ordering, or use
/// [`Self::equivalent_to`] and [`Self::is_close`] for explicit physical comparisons.
#[derive(Debug, Clone, Copy)]
pub struct Quantity<T> {
    pub(super) value: T,
    pub(super) unit: Unit,
}

impl<T> Quantity<T> {
    /// Pairs `value` with `unit`, without conversion.
    pub const fn new(value: T, unit: Unit) -> Self {
        Self { value, unit }
    }

    /// The stored value, in [`Self::unit`].
    pub const fn value(&self) -> &T {
        &self.value
    }

    /// Consumes the quantity and returns its stored value without converting units.
    pub fn into_value(self) -> T {
        self.value
    }

    /// The unit of the stored value.
    pub const fn unit(&self) -> Unit {
        self.unit
    }

    /// Borrows the value, keeping the unit.
    pub fn as_ref(&self) -> Quantity<&T> {
        Quantity::new(&self.value, self.unit)
    }

    /// Transforms the stored value and keeps the unit unchanged; `map` must
    /// return a value expressed in the same unit.
    pub fn map<U>(self, map: impl FnOnce(T) -> U) -> Quantity<U> {
        Quantity::new(map(self.value), self.unit)
    }
}

impl<T> Quantity<T>
where
    T: Clone + ScaleValue,
{
    /// Converts a cloned value, leaving the source quantity available and unchanged.
    ///
    /// # Errors
    ///
    /// As [`Unit::conversion_factor_to`].
    pub fn to_unit(&self, unit: Unit) -> Result<Self, UnitError> {
        let factor = self.unit.conversion_factor_to(unit)?;
        Ok(Self::new(self.value.clone().scaled(factor), unit))
    }

    /// The value converted to `unit`, leaving the quantity unchanged.
    ///
    /// # Errors
    ///
    /// As [`Unit::conversion_factor_to`].
    pub fn value_in(&self, unit: Unit) -> Result<T, UnitError> {
        self.to_unit(unit).map(Self::into_value)
    }
}

impl<T> Quantity<T>
where
    T: ScaleValue,
{
    /// Consumes the quantity and converts its value without requiring a clone.
    ///
    /// # Errors
    ///
    /// As [`Unit::conversion_factor_to`].
    pub fn into_unit(self, unit: Unit) -> Result<Self, UnitError> {
        let factor = self.unit.conversion_factor_to(unit)?;
        Ok(Self::new(self.value.scaled(factor), unit))
    }
}

impl<T: PartialEq> PartialEq for Quantity<T> {
    fn eq(&self, other: &Self) -> bool {
        self.unit == other.unit && self.value == other.value
    }
}

impl<T> Quantity<T>
where
    T: Clone + PartialEq + ScaleValue,
{
    /// Compares values after converting `other` to this quantity's unit.
    ///
    /// # Errors
    ///
    /// As [`Unit::conversion_factor_to`].
    pub fn equivalent_to(&self, other: &Self) -> Result<bool, UnitError> {
        Ok(self.value == other.value_in(self.unit)?)
    }
}

impl Quantity<f64> {
    /// Multiplies scalar quantities with checked unit composition.
    ///
    /// Magnitudes follow ordinary floating-point arithmetic, including its
    /// non-finite results; errors describe unrepresentable units.
    ///
    /// # Errors
    ///
    /// As [`Unit::try_mul`].
    pub fn try_mul(self, other: Self) -> Result<Self, UnitError> {
        Ok(Self::new(
            self.value * other.value,
            self.unit.try_mul(other.unit)?,
        ))
    }

    /// Divides scalar quantities with checked unit composition.
    ///
    /// Magnitudes follow ordinary floating-point arithmetic, including its
    /// non-finite results; errors describe unrepresentable units.
    ///
    /// # Errors
    ///
    /// As [`Unit::try_div`].
    pub fn try_div(self, other: Self) -> Result<Self, UnitError> {
        Ok(Self::new(
            self.value / other.value,
            self.unit.try_div(other.unit)?,
        ))
    }

    /// The sum, in this quantity's unit.
    ///
    /// # Errors
    ///
    /// As [`Unit::conversion_factor_to`] for converting `other`.
    pub fn try_add(self, other: Self) -> Result<Self, UnitError> {
        let other_value = other.value_in(self.unit)?;
        Ok(Self::new(self.value + other_value, self.unit))
    }

    /// The difference `self - other`, in this quantity's unit.
    ///
    /// # Errors
    ///
    /// As [`Unit::conversion_factor_to`] for converting `other`.
    pub fn try_sub(self, other: Self) -> Result<Self, UnitError> {
        let other_value = other.value_in(self.unit)?;
        Ok(Self::new(self.value - other_value, self.unit))
    }

    /// Compares compatible scalar quantities with explicit tolerances.
    ///
    /// `absolute_tolerance` is a quantity compatible with this one; the
    /// relative tolerance is dimensionless. Invalid tolerances and non-finite
    /// values (including values made non-finite by conversion) are never
    /// close, even to themselves.
    ///
    /// # Errors
    ///
    /// As [`Unit::conversion_factor_to`] for converting `other` or
    /// `absolute_tolerance` to this quantity's unit.
    pub fn is_close(
        &self,
        other: &Self,
        relative_tolerance: f64,
        absolute_tolerance: Quantity<f64>,
    ) -> Result<bool, UnitError> {
        let absolute_tolerance = absolute_tolerance.value_in(self.unit)?;
        if !relative_tolerance.is_finite()
            || relative_tolerance < 0.0
            || !absolute_tolerance.is_finite()
            || absolute_tolerance < 0.0
        {
            return Ok(false);
        }
        let other_value = other.value_in(self.unit)?;
        if !self.value.is_finite() || !other_value.is_finite() {
            return Ok(false);
        }
        let scale = self.value.abs().max(other_value.abs());
        if scale == 0.0 {
            return Ok(true);
        }
        let difference = (self.value - other_value).abs();
        // Normalize the comparison so finite opposite-sign extremes do not
        // turn both sides into infinity and pass regardless of tolerance.
        let relative_difference = if difference.is_finite() {
            difference / scale
        } else {
            (self.value / scale - other_value / scale).abs()
        };
        Ok(relative_difference <= relative_tolerance + absolute_tolerance / scale)
    }
}

impl PartialOrd for Quantity<f64> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        if self.unit != other.unit {
            return None;
        }
        self.value.partial_cmp(&other.value)
    }
}

impl Mul<f64> for Quantity<f64> {
    type Output = Self;

    fn mul(self, factor: f64) -> Self::Output {
        Self::new(self.value * factor, self.unit)
    }
}

impl Div<f64> for Quantity<f64> {
    type Output = Self;

    fn div(self, divisor: f64) -> Self::Output {
        Self::new(self.value / divisor, self.unit)
    }
}

impl Neg for Quantity<f64> {
    type Output = Self;

    fn neg(self) -> Self::Output {
        Self::new(-self.value, self.unit)
    }
}

impl Mul<Unit> for f64 {
    type Output = Quantity<Self>;

    fn mul(self, unit: Unit) -> Self::Output {
        Quantity::new(self, unit)
    }
}

pub(crate) mod sealed {
    /// Restricts [`super::super::ScaleValue`] to the value types Kekule converts.
    pub trait Sealed {}
}

/// Scaling operation used to convert complete [`Quantity`] values.
///
/// This trait is sealed: it is implemented for `f64`, the geometry types, and
/// arrays, `Option`s and `Vec`s of them, and cannot be implemented outside
/// Kekule.
pub trait ScaleValue: Sized + sealed::Sealed {
    /// Multiplies every magnitude in the value by `factor`.
    fn scaled(self, factor: f64) -> Self;
}

impl sealed::Sealed for f64 {}

impl<T: ScaleValue> sealed::Sealed for Option<T> {}

impl<T: ScaleValue, const N: usize> sealed::Sealed for [T; N] {}

impl<T: ScaleValue> sealed::Sealed for Vec<T> {}

impl ScaleValue for f64 {
    fn scaled(self, factor: f64) -> Self {
        self * factor
    }
}

impl<T> ScaleValue for Option<T>
where
    T: ScaleValue,
{
    fn scaled(self, factor: f64) -> Self {
        self.map(|value| value.scaled(factor))
    }
}

impl<T, const N: usize> ScaleValue for [T; N]
where
    T: ScaleValue,
{
    fn scaled(self, factor: f64) -> Self {
        self.map(|value| value.scaled(factor))
    }
}

impl<T> ScaleValue for Vec<T>
where
    T: ScaleValue,
{
    fn scaled(self, factor: f64) -> Self {
        self.into_iter().map(|value| value.scaled(factor)).collect()
    }
}
