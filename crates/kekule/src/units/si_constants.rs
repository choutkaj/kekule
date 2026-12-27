//! Exact physical constants of the 2019 SI.

use super::{BaseDimension, Dimension, Quantity, Unit};

const PER_MOLE: Unit = Unit::named(
    Dimension::DIMENSIONLESS.with_exponent(BaseDimension::Amount, -1),
    1.0,
    "1/mol",
);
const JOULE_PER_MOLE_PER_KELVIN: Unit = Unit::named(
    Dimension::from_exponents([2, 1, -2, -1, -1, 0, 0]),
    1.0,
    "J/(mol K)",
);

/// The Avogadro constant, `6.022 140 76e23 1/mol`.
pub const AVOGADRO: Quantity<f64> = Quantity::new(6.022_140_76e23, PER_MOLE);

/// The molar gas constant, the Avogadro constant times the Boltzmann
/// constant: `8.314 462 618 153 24 J/(mol K)`.
pub const MOLAR_GAS_CONSTANT: Quantity<f64> =
    Quantity::new(8.314_462_618_153_24, JOULE_PER_MOLE_PER_KELVIN);
