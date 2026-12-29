//! Bounded, non-evaluating parser for OFFXML multiplicative unit expressions.
use super::{error, invalid};
use crate::openff::Result;

/// A linear unit of the parser: integer exponents of length, mass, time,
/// temperature, amount, charge and angle, and the SI scale of one unit.
///
/// The scales and their arithmetic are those of Kekule's unit constants, so
/// a parsed value converts to its fixed unit bit for bit as Kekule does.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct UnitScale {
    dimension: [i32; 7],
    scale: f64,
    symbol: &'static str,
}

impl UnitScale {
    const fn named(dimension: [i32; 7], scale: f64, symbol: &'static str) -> Self {
        Self {
            dimension,
            scale,
            symbol,
        }
    }

    /// The unit with `dimension` and `scale`, unless the scale is not finite
    /// and positive.
    fn new(dimension: Option<[i32; 7]>, scale: f64) -> Option<Self> {
        let dimension = dimension?;
        (scale.is_finite() && scale > 0.0).then_some(Self {
            dimension,
            scale,
            symbol: "",
        })
    }

    fn combine(self, other: Self, exponent: impl Fn(i32, i32) -> Option<i32>) -> Option<[i32; 7]> {
        let mut dimension = [0; 7];
        for ((result, a), b) in dimension
            .iter_mut()
            .zip(self.dimension)
            .zip(other.dimension)
        {
            *result = exponent(a, b)?;
        }
        Some(dimension)
    }

    fn try_mul(self, other: Self) -> Option<Self> {
        Self::new(
            self.combine(other, i32::checked_add),
            self.scale * other.scale,
        )
    }

    fn try_div(self, other: Self) -> Option<Self> {
        Self::new(
            self.combine(other, i32::checked_sub),
            self.scale / other.scale,
        )
    }

    fn try_powi(self, power: i32) -> Option<Self> {
        let mut dimension = [0; 7];
        for (result, exponent) in dimension.iter_mut().zip(self.dimension) {
            *result = exponent.checked_mul(power)?;
        }
        Self::new(Some(dimension), self.scale.powi(power))
    }
}

const ENERGY: [i32; 7] = [2, 1, -2, 0, 0, 0, 0];
const MOLAR_ENERGY: [i32; 7] = [2, 1, -2, 0, -1, 0, 0];

const ONE: UnitScale = UnitScale::named([0; 7], 1.0, "1");
const ANG: UnitScale = UnitScale::named([1, 0, 0, 0, 0, 0, 0], 1.0e-10, "A");
const DEG: UnitScale = UnitScale::named([0, 0, 0, 0, 0, 0, 1], std::f64::consts::PI / 180.0, "deg");
const KCAL_PER_MOL: UnitScale = UnitScale::named(MOLAR_ENERGY, 4.184e3, "kcal/mol");
const KCAL: UnitScale = UnitScale::named(ENERGY, 4.184e3, "kcal");
const KJ: UnitScale = UnitScale::named(ENERGY, 1.0e3, "kJ");
const MOL: UnitScale = UnitScale::named([0, 0, 0, 0, 1, 0, 0], 1.0, "mol");

/// Lengths, in nm.
pub(crate) const NM: UnitScale = UnitScale::named([1, 0, 0, 0, 0, 0, 0], 1.0e-9, "nm");
/// Angles, in rad.
pub(crate) const RAD: UnitScale = UnitScale::named([0, 0, 0, 0, 0, 0, 1], 1.0, "rad");
/// Molar energies, in kJ/mol.
pub(crate) const KJ_PER_MOL: UnitScale = UnitScale::named(MOLAR_ENERGY, 1.0e3, "kJ/mol");
/// Bond force constants, in kJ/(mol nm²).
pub(crate) const KJ_PER_MOL_NM2: UnitScale =
    UnitScale::named([0, 1, -2, 0, -1, 0, 0], 1.0e21, "kJ/mol/nm^2");
/// Angle force constants, in kJ/(mol rad²): kJ/mol divided by rad squared.
pub(crate) const KJ_PER_MOL_RAD2: UnitScale =
    UnitScale::named([2, 1, -2, 0, -1, 0, -2], 1.0e3, "kJ/mol/rad^2");
/// Charges, in e.
pub(crate) const E_CHARGE: UnitScale =
    UnitScale::named([0, 0, 0, 0, 0, 1, 0], 1.602_176_634e-19, "e");

struct Value {
    magnitude: f64,
    unit: UnitScale,
}
struct Parser<'a> {
    source: &'a str,
    position: usize,
}
impl Parser<'_> {
    fn whitespace(&mut self) {
        while self.peek().is_some_and(|c| c.is_ascii_whitespace()) {
            self.position += 1;
        }
    }
    fn peek(&self) -> Option<u8> {
        self.source.as_bytes().get(self.position).copied()
    }
    fn take(&mut self, token: &str) -> bool {
        self.whitespace();
        if self.source[self.position..].starts_with(token) {
            self.position += token.len();
            true
        } else {
            false
        }
    }
    fn expression(&mut self, depth: usize) -> Result<Value> {
        let mut value = self.factor(depth)?;
        loop {
            let divide = if self.take("*") {
                false
            } else if self.take("/") {
                true
            } else {
                break;
            };
            let right = self.factor(depth)?;
            if divide {
                if right.magnitude == 0.0 {
                    return Err(error("The quantity divides by zero."));
                }
                value.magnitude /= right.magnitude;
                value.unit = value.unit.try_div(right.unit).ok_or_else(|| {
                    error("Cannot divide the units of the quantity. The result is out of range.")
                })?;
            } else {
                value.magnitude *= right.magnitude;
                value.unit = value.unit.try_mul(right.unit).ok_or_else(|| {
                    error("Cannot multiply the units of the quantity. The result is out of range.")
                })?;
            }
            finite(value.magnitude)?;
        }
        Ok(value)
    }
    fn factor(&mut self, depth: usize) -> Result<Value> {
        if depth > 32 {
            return Err(error(
                "The quantity nests parentheses more than 32 levels deep.",
            ));
        }
        self.whitespace();
        // Unary signs bind less tightly than powers, as in the reference parser.
        if self.take("+") {
            return self.factor(depth + 1);
        }
        if self.take("-") {
            let mut value = self.factor(depth + 1)?;
            value.magnitude = -value.magnitude;
            return Ok(value);
        }
        let mut value = if self.take("(") {
            let value = self.expression(depth + 1)?;
            if !self.take(")") {
                return Err(error("The quantity has no closing parenthesis."));
            }
            value
        } else if self.peek().is_some_and(|c| c.is_ascii_digit() || c == b'.') {
            let start = self.position;
            while self.peek().is_some_and(|c| c.is_ascii_digit() || c == b'.') {
                self.position += 1;
            }
            if self.peek().is_some_and(|c| c == b'e' || c == b'E') {
                self.position += 1;
                if self.peek().is_some_and(|c| c == b'+' || c == b'-') {
                    self.position += 1;
                }
                while self.peek().is_some_and(|c| c.is_ascii_digit()) {
                    self.position += 1;
                }
            }
            Value {
                magnitude: super::number(&self.source[start..self.position])?,
                unit: ONE,
            }
        } else {
            let start = self.position;
            while self
                .peek()
                .is_some_and(|c| c.is_ascii_alphabetic() || c == b'_')
            {
                self.position += 1;
            }
            Value {
                magnitude: 1.0,
                unit: named_unit(&self.source[start..self.position])?,
            }
        };
        if self.take("**") {
            let parenthesized = self.take("(");
            self.whitespace();
            let start = self.position;
            if self.peek().is_some_and(|c| c == b'+' || c == b'-') {
                self.position += 1;
            }
            while self.peek().is_some_and(|c| c.is_ascii_digit()) {
                self.position += 1;
            }
            let exponent = &self.source[start..self.position];
            let power = exponent.parse::<i32>().map_err(|e| {
                invalid(
                    format!("The quantity exponent {exponent:?} is not an integer."),
                    e,
                )
            })?;
            if !(-32..=32).contains(&power) {
                return Err(error(format!(
                    "The quantity exponent {power} is outside -32 to 32."
                )));
            }
            if parenthesized && !self.take(")") {
                return Err(error(
                    "The parenthesized quantity exponent has no closing parenthesis.",
                ));
            }
            value.magnitude = value.magnitude.powi(power);
            value.unit = value.unit.try_powi(power).ok_or_else(|| {
                error("Cannot raise the unit of the quantity to its power. The result is out of range.")
            })?;
            finite(value.magnitude)?;
        }
        Ok(value)
    }
}

fn finite(value: f64) -> Result<()> {
    if value.is_finite() {
        Ok(())
    } else {
        Err(error("The quantity is not finite."))
    }
}

fn named_unit(name: &str) -> Result<UnitScale> {
    Ok(match name {
        "angstrom" | "angstroms" => ANG,
        "nanometer" | "nanometers" | "nm" => NM,
        "degree" | "degrees" => DEG,
        "radian" | "radians" => RAD,
        "kilocalorie_per_mole" | "kilocalories_per_mole" => KCAL_PER_MOL,
        "kilojoule_per_mole" | "kilojoules_per_mole" => KJ_PER_MOL,
        "kilocalorie" | "kilocalories" | "kcal" => KCAL,
        "kilojoule" | "kilojoules" | "kJ" => KJ,
        "mole" | "moles" | "mol" => MOL,
        "elementary_charge" | "elementary_charges" => E_CHARGE,
        "dimensionless" => ONE,
        _ => {
            return Err(error(format!(
                "The unit or quantity token {name:?} is not supported."
            )))
        }
    })
}

/// The value of `source` in the unit `target`.
pub(crate) fn parse_quantity(source: &str, target: UnitScale) -> Result<f64> {
    if source.len() > 4096 || !source.is_ascii() {
        return Err(error(
            "The quantity is not ASCII or is longer than 4,096 bytes.",
        ));
    }
    let mut parser = Parser {
        source,
        position: 0,
    };
    let value = parser.expression(0)?;
    parser.whitespace();
    if parser.position != source.len() {
        return Err(error(format!(
            "The quantity has unexpected text at byte {}.",
            parser.position
        )));
    }
    let cannot = |reason| {
        error(format!(
            "Cannot convert the quantity {source:?} to {}. {reason}",
            target.symbol
        ))
    };
    if value.unit.dimension != target.dimension {
        return Err(cannot("Its dimension differs."));
    }
    let factor = value.unit.scale / target.scale;
    if !factor.is_finite() || factor <= 0.0 {
        return Err(cannot("The conversion factor is out of range."));
    }
    let converted = value.magnitude * factor;
    finite(converted)?;
    Ok(converted)
}

#[cfg(test)]
mod tests;
