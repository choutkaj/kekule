//! Named and canonical unit constants, and the lookup that restores a unit
//! stored as text.

#[cfg(doc)]
use super::constants;
use super::{Dimension, Unit, UnitError};

/// The unit of a pure number, with scale 1.
pub const DIMENSIONLESS: Unit = Unit::named(Dimension::DIMENSIONLESS, 1.0, "1");

/// The metre, the SI length unit.
pub const METER: Unit = Unit::named(Dimension::LENGTH, 1.0, "m");

/// The nanometre, `1e-9 m`; Kekule's canonical length unit.
pub const NANOMETER: Unit = Unit::named(Dimension::LENGTH, 1.0e-9, "nm");

/// The ångström, `1e-10 m`, with symbol `A`.
pub const ANGSTROM: Unit = Unit::named(Dimension::LENGTH, 1.0e-10, "A");

/// The bohr, the atomic unit of length (CODATA 2018).
pub const BOHR: Unit = Unit::named(Dimension::LENGTH, 5.291_772_109_03e-11, "bohr");

/// The atomic unit of polarizability volume.
pub const CUBIC_BOHR: Unit = Unit::named(
    Dimension::from_exponents([3, 0, 0, 0, 0, 0, 0]),
    5.291_772_109_03e-11 * 5.291_772_109_03e-11 * 5.291_772_109_03e-11,
    "bohr^3",
);

/// Inverse length, such as the XTC coordinate precision.
pub const PER_NANOMETER: Unit = Unit::named(
    Dimension::from_exponents([-1, 0, 0, 0, 0, 0, 0]),
    1.0e9,
    "1/nm",
);

/// The square ångström, `1e-20 m^2`.
pub const SQUARE_ANGSTROM: Unit = Unit::named(
    Dimension::from_exponents([2, 0, 0, 0, 0, 0, 0]),
    1.0e-20,
    "A^2",
);

/// The cubic nanometre, `1e-27 m^3`.
pub const CUBIC_NANOMETER: Unit = Unit::named(
    Dimension::from_exponents([3, 0, 0, 0, 0, 0, 0]),
    1.0e-27,
    "nm^3",
);

/// The square nanometre, `1e-18 m^2`; Kekule's canonical area unit.
pub const SQUARE_NANOMETER: Unit = Unit::named(
    Dimension::from_exponents([2, 0, 0, 0, 0, 0, 0]),
    1.0e-18,
    "nm^2",
);

/// The kilogram, the SI mass unit.
pub const KILOGRAM: Unit = Unit::named(Dimension::MASS, 1.0, "kg");

/// Molecular-scale molar mass, coherent with `1 Da = 1 g/mol`.
pub const DALTON: Unit = Unit::named(Dimension::MOLAR_MASS, 1.0e-3, "Da");

/// The second, the SI time unit.
pub const SECOND: Unit = Unit::named(Dimension::TIME, 1.0, "s");

/// The picosecond, `1e-12 s`; Kekule's canonical time unit.
pub const PICOSECOND: Unit = Unit::named(Dimension::TIME, 1.0e-12, "ps");

/// The femtosecond, `1e-15 s`.
pub const FEMTOSECOND: Unit = Unit::named(Dimension::TIME, 1.0e-15, "fs");

/// The kelvin, the SI temperature unit.
pub const KELVIN: Unit = Unit::named(Dimension::TEMPERATURE, 1.0, "K");

/// Amount concentration: one mole per liter (1000 mol/m^3).
pub const MOLAR: Unit = Unit::named(
    Dimension::from_exponents([-3, 0, 0, 0, 1, 0, 0]),
    1000.0,
    "M",
);

/// The mole, the SI amount-of-substance unit.
pub const MOLE: Unit = Unit::named(Dimension::AMOUNT, 1.0, "mol");

/// The coulomb, the SI charge unit.
pub const COULOMB: Unit = Unit::named(Dimension::CHARGE, 1.0, "C");

/// The elementary charge `e`, exactly `1.602 176 634e-19 C`.
pub const ELEMENTARY_CHARGE: Unit = Unit::named(Dimension::CHARGE, 1.602_176_634e-19, "e");

/// The debye, `1e-18 statC cm`, which is `1e-21 / 299 792 458 C m`: the usual
/// unit of molecular dipole moments. A dipole in e nm or e Å converts to it.
pub const DEBYE: Unit = Unit::named(
    Dimension::from_exponents([1, 0, 0, 0, 0, 1, 0]),
    1.0e-21 / 299_792_458.0,
    "D",
);

/// The radian, the reference angle unit.
pub const RADIAN: Unit = Unit::named(Dimension::ANGLE, 1.0, "rad");

/// The degree, `pi/180 rad`, with symbol `deg`.
pub const DEGREE: Unit = Unit::named(Dimension::ANGLE, std::f64::consts::PI / 180.0, "deg");

/// The joule, the SI energy unit.
pub const JOULE: Unit = Unit::named(Dimension::from_exponents([2, 1, -2, 0, 0, 0, 0]), 1.0, "J");

/// The kilojoule, `1e3 J`.
pub const KILOJOULE: Unit = Unit::named(JOULE.dimension, 1.0e3, "kJ");

/// The thermochemical kilocalorie, exactly `4.184 kJ`.
pub const KILOCALORIE: Unit = Unit::named(JOULE.dimension, 4.184e3, "kcal");

/// The electronvolt, exactly `1.602 176 634e-19 J`: a molecular energy, not a
/// molar one. A mole of them is this times [`constants::AVOGADRO`].
pub const ELECTRONVOLT: Unit = Unit::named(JOULE.dimension, ELEMENTARY_CHARGE.scale, "eV");

/// The hartree, the atomic unit of energy (CODATA 2018): a molecular energy,
/// not a molar one. A mole of them is this times [`constants::AVOGADRO`].
pub const HARTREE: Unit = Unit::named(JOULE.dimension, 4.359_744_722_207_1e-18, "hartree");

/// Molar energy in kJ/mol.
pub const KILOJOULE_PER_MOLE: Unit = Unit::named(
    Dimension::from_exponents([2, 1, -2, 0, -1, 0, 0]),
    1.0e3,
    "kJ/mol",
);

/// Molar energy in thermochemical kcal/mol.
pub const KILOCALORIE_PER_MOLE: Unit =
    Unit::named(KILOJOULE_PER_MOLE.dimension, 4.184e3, "kcal/mol");

/// Molar force or energy gradient in kJ/(mol Å).
pub const KILOJOULE_PER_MOLE_PER_ANGSTROM: Unit = Unit::named(
    Dimension::from_exponents([1, 1, -2, 0, -1, 0, 0]),
    1.0e13,
    "kJ/mol/A",
);

/// Molar force or energy gradient in kJ/(mol nm).
pub const KILOJOULE_PER_MOLE_PER_NANOMETER: Unit = Unit::named(
    Dimension::from_exponents([1, 1, -2, 0, -1, 0, 0]),
    1.0e12,
    "kJ/mol/nm",
);

/// Molar force constant in kJ/(mol Å²).
pub const KILOJOULE_PER_MOLE_PER_SQUARE_ANGSTROM: Unit = Unit::named(
    Dimension::from_exponents([0, 1, -2, 0, -1, 0, 0]),
    1.0e23,
    "kJ/mol/A^2",
);

/// Molar force constant in kJ/(mol nm²).
pub const KILOJOULE_PER_MOLE_PER_SQUARE_NANOMETER: Unit = Unit::named(
    Dimension::from_exponents([0, 1, -2, 0, -1, 0, 0]),
    1.0e21,
    "kJ/mol/nm^2",
);

/// The bar, `1e5 Pa`; Kekule's canonical pressure unit.
pub const BAR: Unit = Unit::named(
    Dimension::from_exponents([-1, 1, -2, 0, 0, 0, 0]),
    1.0e5,
    "bar",
);

/// Velocity in nm/ps.
pub const NANOMETER_PER_PICOSECOND: Unit = Unit::named(
    Dimension::from_exponents([1, 0, -1, 0, 0, 0, 0]),
    1.0e3,
    "nm/ps",
);

/// Canonical length: nm.
///
/// The `CANONICAL_*` units are the library-wide units of normalized internal
/// numerical storage, and of the quantities Kekule returns.
pub const CANONICAL_LENGTH_UNIT: Unit = NANOMETER;

/// Canonical molar mass; atomic masses are molar masses in daltons.
pub const CANONICAL_MOLAR_MASS_UNIT: Unit = DALTON;

/// Canonical area: nm².
pub const CANONICAL_AREA_UNIT: Unit = SQUARE_NANOMETER;

/// Canonical time: ps.
pub const CANONICAL_TIME_UNIT: Unit = PICOSECOND;

/// Canonical energy: molar energy in kJ/mol.
pub const CANONICAL_ENERGY_UNIT: Unit = KILOJOULE_PER_MOLE;

/// Canonical pressure: bar.
pub const CANONICAL_PRESSURE_UNIT: Unit = BAR;

/// Canonical charge: the elementary charge `e`.
pub const CANONICAL_CHARGE_UNIT: Unit = ELEMENTARY_CHARGE;

/// Canonical temperature: K.
pub const CANONICAL_TEMPERATURE_UNIT: Unit = KELVIN;

/// Canonical angle: rad.
pub const CANONICAL_ANGLE_UNIT: Unit = RADIAN;

/// Canonical velocity: nm/ps.
pub const CANONICAL_VELOCITY_UNIT: Unit = NANOMETER_PER_PICOSECOND;

/// Canonical force: kJ/(mol nm).
pub const CANONICAL_FORCE_UNIT: Unit = KILOJOULE_PER_MOLE_PER_NANOMETER;

/// Canonical energy gradient: kJ/(mol nm), the negative of a force.
pub const CANONICAL_GRADIENT_UNIT: Unit = KILOJOULE_PER_MOLE_PER_NANOMETER;

/// Canonical force constant: kJ/(mol nm²).
pub const CANONICAL_FORCE_CONSTANT_UNIT: Unit = KILOJOULE_PER_MOLE_PER_SQUARE_NANOMETER;

// Every named unit constant, for restoring a unit or a symbol that was
// stored as text.
pub(super) const NAMED_UNITS: [Unit; 36] = [
    DIMENSIONLESS,
    METER,
    NANOMETER,
    ANGSTROM,
    BOHR,
    CUBIC_BOHR,
    PER_NANOMETER,
    SQUARE_ANGSTROM,
    CUBIC_NANOMETER,
    SQUARE_NANOMETER,
    KILOGRAM,
    DALTON,
    SECOND,
    PICOSECOND,
    FEMTOSECOND,
    KELVIN,
    MOLAR,
    MOLE,
    COULOMB,
    ELEMENTARY_CHARGE,
    DEBYE,
    RADIAN,
    DEGREE,
    JOULE,
    KILOJOULE,
    KILOCALORIE,
    ELECTRONVOLT,
    HARTREE,
    KILOJOULE_PER_MOLE,
    KILOCALORIE_PER_MOLE,
    KILOJOULE_PER_MOLE_PER_ANGSTROM,
    KILOJOULE_PER_MOLE_PER_NANOMETER,
    KILOJOULE_PER_MOLE_PER_SQUARE_ANGSTROM,
    KILOJOULE_PER_MOLE_PER_SQUARE_NANOMETER,
    BAR,
    NANOMETER_PER_PICOSECOND,
];

/// The unit constant whose symbol is `symbol`, `1` naming the dimensionless
/// unit.
pub(crate) fn named_unit(symbol: &str) -> Option<Unit> {
    NAMED_UNITS
        .into_iter()
        .find(|unit| unit.symbol == Some(symbol))
}

/// The unit with `dimension` and `scale`, carrying `symbol` when it names a
/// unit constant of that dimension and scale and no symbol otherwise.
pub(crate) fn unit_with_symbol(
    dimension: Dimension,
    scale: f64,
    symbol: Option<&str>,
) -> Result<Unit, UnitError> {
    let unit = Unit::new(dimension, scale, None)?;
    Ok(symbol
        .and_then(|symbol| named_constant(unit, symbol))
        .unwrap_or(unit))
}

/// The symbol of the first unit constant equal to `unit`, which
/// [`unit_with_symbol`] restores. Equal units have the same canonical symbol.
pub(crate) fn canonical_symbol(unit: Unit) -> Option<&'static str> {
    NAMED_UNITS
        .iter()
        .find(|named| **named == unit)
        .and_then(|named| named.symbol)
}

/// The unit constant named `symbol` that equals `unit`.
pub(super) fn named_constant(unit: Unit, symbol: &str) -> Option<Unit> {
    NAMED_UNITS
        .iter()
        .find(|named| named.symbol == Some(symbol) && **named == unit)
        .copied()
}
