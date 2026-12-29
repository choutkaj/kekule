//! Typed scalars, each one `f64` in Kekule's fixed unit for its kind.

use std::fmt;
use std::iter::Sum;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

// SI scales of the units the scalars convert from and to. A factor between
// two units is the ratio of their scales, computed as below: the arithmetic
// of the property-unit factors, so both convert a value to the same bits.
pub(super) const METER: f64 = 1.0;
pub(super) const NANOMETER: f64 = 1.0e-9;
pub(super) const ANGSTROM: f64 = 1.0e-10;
pub(super) const PICOMETER: f64 = 1.0e-12;
pub(super) const BOHR: f64 = 5.291_772_109_03e-11;
const SQUARE_NANOMETER: f64 = 1.0e-18;
const SQUARE_ANGSTROM: f64 = 1.0e-20;
const RADIAN: f64 = 1.0;
const DEGREE: f64 = std::f64::consts::PI / 180.0;
const SECOND: f64 = 1.0;
const PICOSECOND: f64 = 1.0e-12;
const FEMTOSECOND: f64 = 1.0e-15;
const KILOJOULE_PER_MOLE: f64 = 1.0e3;
const KILOCALORIE_PER_MOLE: f64 = 4.184e3;
const HARTREE: f64 = 4.359_744_722_207_1e-18;
const ELECTRONVOLT: f64 = 1.602_176_634e-19;
const AVOGADRO: f64 = 6.022_140_76e23;

macro_rules! scalar {
    (
        $(#[$meta:meta])*
        $name:ident, $canonical:ident, $symbol:literal,
        $( $from:ident / $as:ident = $scale:ident, $unit:literal; )*
    ) => {
        $(#[$meta])*
        #[derive(Debug, Clone, Copy, Default, PartialEq, PartialOrd)]
        pub struct $name(f64);

        impl $name {
            /// Zero.
            pub const ZERO: Self = Self(0.0);

            $(
                #[doc = concat!("The ", stringify!($name), " of `value` ", $unit, ".")]
                #[must_use]
                pub const fn $from(value: f64) -> Self {
                    Self(value * ($scale / $canonical))
                }

                #[doc = concat!("The value ", $unit, ".")]
                #[must_use]
                pub const fn $as(self) -> f64 {
                    self.0 * ($canonical / $scale)
                }
            )*

            /// Whether the value is finite.
            #[must_use]
            pub const fn is_finite(self) -> bool {
                self.0.is_finite()
            }

            /// The absolute value.
            #[must_use]
            pub const fn abs(self) -> Self {
                Self(self.0.abs())
            }

            /// The smaller of `self` and `other`, as [`f64::min`].
            #[must_use]
            pub const fn min(self, other: Self) -> Self {
                Self(self.0.min(other.0))
            }

            /// The larger of `self` and `other`, as [`f64::max`].
            #[must_use]
            pub const fn max(self, other: Self) -> Self {
                Self(self.0.max(other.0))
            }
        }

        impl fmt::Display for $name {
            /// The value in the fixed unit, then its symbol; a precision
            /// applies to the value.
            fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
                fmt::Display::fmt(&self.0, formatter)?;
                formatter.write_str(concat!(" ", $symbol))
            }
        }

        impl Add for $name {
            type Output = Self;
            fn add(self, other: Self) -> Self {
                Self(self.0 + other.0)
            }
        }

        impl Sub for $name {
            type Output = Self;
            fn sub(self, other: Self) -> Self {
                Self(self.0 - other.0)
            }
        }

        impl AddAssign for $name {
            fn add_assign(&mut self, other: Self) {
                self.0 += other.0;
            }
        }

        impl SubAssign for $name {
            fn sub_assign(&mut self, other: Self) {
                self.0 -= other.0;
            }
        }

        impl Neg for $name {
            type Output = Self;
            fn neg(self) -> Self {
                Self(-self.0)
            }
        }

        impl Mul<f64> for $name {
            type Output = Self;
            fn mul(self, factor: f64) -> Self {
                Self(self.0 * factor)
            }
        }

        impl Mul<$name> for f64 {
            type Output = $name;
            fn mul(self, value: $name) -> $name {
                $name(self * value.0)
            }
        }

        impl Div<f64> for $name {
            type Output = Self;
            fn div(self, divisor: f64) -> Self {
                Self(self.0 / divisor)
            }
        }

        impl Div for $name {
            type Output = f64;
            fn div(self, divisor: Self) -> f64 {
                self.0 / divisor.0
            }
        }

        impl Sum for $name {
            fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
                Self(iter.map(|value| value.0).sum())
            }
        }

        impl<'a> Sum<&'a $name> for $name {
            fn sum<I: Iterator<Item = &'a Self>>(iter: I) -> Self {
                iter.copied().sum()
            }
        }
    };
}

scalar! {
    /// A length, held in nm.
    Length, NANOMETER, "nm",
    from_nm / as_nm = NANOMETER, "in nm";
    from_angstrom / as_angstrom = ANGSTROM, "in Å";
    from_bohr / as_bohr = BOHR, "in bohr";
    from_pm / as_pm = PICOMETER, "in pm";
    from_meters / as_meters = METER, "in m";
}

scalar! {
    /// An area, held in nm².
    Area, SQUARE_NANOMETER, "nm^2",
    from_nm2 / as_nm2 = SQUARE_NANOMETER, "in nm²";
    from_angstrom2 / as_angstrom2 = SQUARE_ANGSTROM, "in Å²";
}

scalar! {
    /// A plane angle, held in radians.
    Angle, RADIAN, "rad",
    from_radians / as_radians = RADIAN, "in radians";
    from_degrees / as_degrees = DEGREE, "in degrees";
}

scalar! {
    /// A time, held in ps.
    Time, PICOSECOND, "ps",
    from_ps / as_ps = PICOSECOND, "in ps";
    from_fs / as_fs = FEMTOSECOND, "in fs";
    from_seconds / as_seconds = SECOND, "in s";
}

scalar! {
    /// A molar energy, held in kJ/mol.
    ///
    /// The energy of one molecule, as quantum chemistry gives it, is not a
    /// molar energy: [`Self::from_hartree_per_molecule`] and
    /// [`Self::from_electronvolts_per_molecule`] multiply it by the Avogadro
    /// constant.
    MolarEnergy, KILOJOULE_PER_MOLE, "kJ/mol",
    from_kj_per_mol / as_kj_per_mol = KILOJOULE_PER_MOLE, "in kJ/mol";
    from_kcal_per_mol / as_kcal_per_mol = KILOCALORIE_PER_MOLE, "in kcal/mol";
}

impl MolarEnergy {
    /// The molar energy of `value` hartree per molecule.
    #[must_use]
    pub const fn from_hartree_per_molecule(value: f64) -> Self {
        Self(value * AVOGADRO * (HARTREE / KILOJOULE_PER_MOLE))
    }

    /// The molar energy of `value` eV per molecule.
    #[must_use]
    pub const fn from_electronvolts_per_molecule(value: f64) -> Self {
        Self(value * AVOGADRO * (ELECTRONVOLT / KILOJOULE_PER_MOLE))
    }
}

scalar! {
    /// An electric charge, held in units of the elementary charge `e`.
    Charge, ELEMENTARY_CHARGE, "e",
    from_e / as_e = ELEMENTARY_CHARGE, "in e";
}

scalar! {
    /// A thermodynamic temperature, held in K.
    Temperature, KELVIN, "K",
    from_kelvin / as_kelvin = KELVIN, "in K";
}

const ELEMENTARY_CHARGE: f64 = 1.0;
const KELVIN: f64 = 1.0;

/// Ångström in one nm, for converting coordinates written in ångström.
pub(crate) const ANGSTROM_PER_NM: f64 = Length::from_nm(1.0).as_angstrom();
/// nm in one ångström, for converting coordinates read in ångström.
pub(crate) const NM_PER_ANGSTROM: f64 = Length::from_angstrom(1.0).as_nm();
