//! Runtime physical quantities and composable units.
//!
//! A [`Quantity`] keeps its value in the unit chosen by the caller. Conversion
//! is explicit and applies one scale factor to the complete scalar or
//! collection value. Units use linear scale conversions and integer powers of
//! the base dimensions supported by molecular structure and modelling.
//!
//! Named units such as [`ANGSTROM`] and [`KILOJOULE_PER_MOLE`] are constants;
//! the `CANONICAL_*` constants name the units Kekule stores and returns
//! (for example nm for length and kJ/mol for energy), and [`constants`] holds
//! exact SI constants as quantities.
//!
//! Energies are molecular or molar, and the two do not convert into each
//! other: [`JOULE`], [`HARTREE`] and [`ELECTRONVOLT`] measure the energy of one
//! molecule, [`KILOJOULE_PER_MOLE`] and [`KILOCALORIE_PER_MOLE`] that of a mole
//! of them. Multiply a molecular energy by [`constants::AVOGADRO`] to compare
//! it with a molar one.
//!
//! # Example
//!
//! ```
//! use kekule::units::{Quantity, ANGSTROM, CANONICAL_LENGTH_UNIT, KELVIN, NANOMETER};
//!
//! let bond = Quantity::new(1.5, ANGSTROM);
//! assert_eq!(CANONICAL_LENGTH_UNIT, NANOMETER);
//! assert_eq!(bond.value_in(NANOMETER)?, 0.15);
//! assert!(bond.value_in(KELVIN).is_err());
//!
//! // The energy of one molecule, as quantum chemistry gives it, per mole.
//! use kekule::units::{constants::AVOGADRO, HARTREE, KILOJOULE_PER_MOLE};
//! let barrier = Quantity::new(0.01, HARTREE);
//! assert!(barrier.value_in(KILOJOULE_PER_MOLE).is_err());
//! let molar = barrier.try_mul(AVOGADRO)?.value_in(KILOJOULE_PER_MOLE)?;
//! assert!((molar - 26.255).abs() < 1.0e-3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod dimension;
mod error;
mod named;
mod quantity;
mod scalar;
mod si_constants;
mod unit;

pub use dimension::{BaseDimension, Dimension};
pub use error::UnitError;
pub(crate) use named::{canonical_symbol, named_unit, unit_with_symbol};
pub use named::{
    ANGSTROM, BAR, BOHR, CANONICAL_ANGLE_UNIT, CANONICAL_AREA_UNIT, CANONICAL_CHARGE_UNIT,
    CANONICAL_ENERGY_UNIT, CANONICAL_FORCE_CONSTANT_UNIT, CANONICAL_FORCE_UNIT,
    CANONICAL_GRADIENT_UNIT, CANONICAL_LENGTH_UNIT, CANONICAL_MOLAR_MASS_UNIT,
    CANONICAL_PRESSURE_UNIT, CANONICAL_TEMPERATURE_UNIT, CANONICAL_TIME_UNIT,
    CANONICAL_VELOCITY_UNIT, COULOMB, CUBIC_BOHR, CUBIC_NANOMETER, DALTON, DEBYE, DEGREE,
    DIMENSIONLESS, ELECTRONVOLT, ELEMENTARY_CHARGE, FEMTOSECOND, HARTREE, JOULE, KELVIN,
    KILOCALORIE, KILOCALORIE_PER_MOLE, KILOGRAM, KILOJOULE, KILOJOULE_PER_MOLE,
    KILOJOULE_PER_MOLE_PER_ANGSTROM, KILOJOULE_PER_MOLE_PER_NANOMETER,
    KILOJOULE_PER_MOLE_PER_SQUARE_ANGSTROM, KILOJOULE_PER_MOLE_PER_SQUARE_NANOMETER, METER, MOLAR,
    MOLE, NANOMETER, NANOMETER_PER_PICOSECOND, PER_NANOMETER, PICOSECOND, RADIAN, SECOND,
    SQUARE_ANGSTROM, SQUARE_NANOMETER,
};
pub(crate) use quantity::sealed;
pub use quantity::{Quantity, ScaleValue};
pub use scalar::{Angle, Area, Charge, Length, MolarEnergy, Temperature, Time};
pub(crate) use scalar::{ANGSTROM_PER_NM, NM_PER_ANGSTROM};
pub use unit::Unit;

/// Exact physical constants of the 2019 SI, as quantities.
pub mod constants {
    pub use super::si_constants::{AVOGADRO, MOLAR_GAS_CONSTANT};
}

#[cfg(test)]
mod tests;
