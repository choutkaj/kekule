//! The units of real property values: [`PropertyUnit`] and its
//! [`PropertyUnitKind`].

use std::fmt;

/// What a [`PropertyUnit`] measures. Values convert only between units of
/// one kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum PropertyUnitKind {
    /// A pure number.
    Dimensionless,
    /// A length.
    Length,
    /// An area.
    Area,
    /// A volume, a polarizability volume included.
    Volume,
    /// An inverse length, such as the XTC coordinate precision.
    InverseLength,
    /// A mass.
    Mass,
    /// A molar mass, such as an atomic mass in daltons.
    MolarMass,
    /// A time.
    Time,
    /// A thermodynamic temperature.
    Temperature,
    /// An amount concentration.
    Concentration,
    /// An amount of substance.
    Amount,
    /// An electric charge.
    Charge,
    /// An electric dipole moment.
    Dipole,
    /// A plane angle.
    Angle,
    /// The energy of one molecule, which does not convert to a molar energy.
    Energy,
    /// The energy of a mole of molecules.
    MolarEnergy,
    /// A molar force, or the gradient of a molar energy.
    MolarForce,
    /// A molar force constant.
    MolarForceConstant,
    /// A pressure.
    Pressure,
    /// A velocity.
    Velocity,
}

macro_rules! property_units {
    ($(
        $(#[$meta:meta])*
        $variant:ident = $symbol:literal, $kind:ident, $scale:expr;
    )*) => {
        /// The unit of a real property value or column.
        ///
        /// Each unit has a symbol, which SDF unit fields and native files
        /// store, and a kind. A value converts to another unit of the same
        /// kind by one factor, the ratio of the two units' SI scales.
        ///
        /// ```
        /// use kekule::properties::{PropertyUnit, PropertyUnitKind};
        ///
        /// let unit = PropertyUnit::from_symbol("kcal/mol").expect("a unit symbol");
        /// assert_eq!(unit, PropertyUnit::KilocaloriePerMole);
        /// assert_eq!(unit.kind(), PropertyUnitKind::MolarEnergy);
        /// assert_eq!(unit.conversion_factor_to(PropertyUnit::KilojoulePerMole), Some(4.184));
        /// assert_eq!(unit.conversion_factor_to(PropertyUnit::Hartree), None);
        /// ```
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
        #[non_exhaustive]
        pub enum PropertyUnit {
            $(
                $(#[$meta])*
                #[doc = concat!("Symbol `", $symbol, "`.")]
                $variant,
            )*
        }

        impl PropertyUnit {
            /// Every unit.
            pub const ALL: &'static [Self] = &[$(Self::$variant),*];

            /// The symbol of the unit, such as `nm`, `kJ/mol` or `1` for a
            /// pure number.
            #[must_use]
            pub const fn symbol(self) -> &'static str {
                match self {
                    $(Self::$variant => $symbol,)*
                }
            }

            /// The unit whose symbol is `symbol`.
            #[must_use]
            pub fn from_symbol(symbol: &str) -> Option<Self> {
                match symbol {
                    $($symbol => Some(Self::$variant),)*
                    _ => None,
                }
            }

            /// What the unit measures.
            #[must_use]
            pub const fn kind(self) -> PropertyUnitKind {
                match self {
                    $(Self::$variant => PropertyUnitKind::$kind,)*
                }
            }

            /// The unit in the SI unit of its kind.
            const fn scale(self) -> f64 {
                match self {
                    $(Self::$variant => $scale,)*
                }
            }
        }
    };
}

const BOHR: f64 = 5.291_772_109_03e-11;
const ELEMENTARY_CHARGE: f64 = 1.602_176_634e-19;

property_units! {
    /// A pure number.
    Dimensionless = "1", Dimensionless, 1.0;
    /// The metre.
    Meter = "m", Length, 1.0;
    /// The nanometre, `1e-9 m`, Kekule's length unit.
    Nanometer = "nm", Length, 1.0e-9;
    /// The ångström, `1e-10 m`.
    Angstrom = "A", Length, 1.0e-10;
    /// The picometre, `1e-12 m`.
    Picometer = "pm", Length, 1.0e-12;
    /// The bohr, the atomic unit of length (CODATA 2018).
    Bohr = "bohr", Length, BOHR;
    /// The atomic unit of polarizability volume.
    CubicBohr = "bohr^3", Volume, BOHR * BOHR * BOHR;
    /// The inverse nanometre.
    PerNanometer = "1/nm", InverseLength, 1.0e9;
    /// The square ångström, `1e-20 m^2`.
    SquareAngstrom = "A^2", Area, 1.0e-20;
    /// The cubic nanometre, `1e-27 m^3`.
    CubicNanometer = "nm^3", Volume, 1.0e-27;
    /// The square nanometre, `1e-18 m^2`, Kekule's area unit.
    SquareNanometer = "nm^2", Area, 1.0e-18;
    /// The kilogram.
    Kilogram = "kg", Mass, 1.0;
    /// The dalton as a molar mass, `1 g/mol`.
    Dalton = "Da", MolarMass, 1.0e-3;
    /// The second.
    Second = "s", Time, 1.0;
    /// The picosecond, `1e-12 s`, Kekule's time unit.
    Picosecond = "ps", Time, 1.0e-12;
    /// The femtosecond, `1e-15 s`.
    Femtosecond = "fs", Time, 1.0e-15;
    /// The kelvin.
    Kelvin = "K", Temperature, 1.0;
    /// One mole per litre.
    Molar = "M", Concentration, 1000.0;
    /// The mole.
    Mole = "mol", Amount, 1.0;
    /// The coulomb.
    Coulomb = "C", Charge, 1.0;
    /// The elementary charge, exactly `1.602 176 634e-19 C`, Kekule's charge
    /// unit.
    ElementaryCharge = "e", Charge, ELEMENTARY_CHARGE;
    /// The debye, `1e-21 / 299 792 458 C m`.
    Debye = "D", Dipole, 1.0e-21 / 299_792_458.0;
    /// The radian, Kekule's angle unit.
    Radian = "rad", Angle, 1.0;
    /// The degree, `pi/180 rad`.
    Degree = "deg", Angle, std::f64::consts::PI / 180.0;
    /// The joule.
    Joule = "J", Energy, 1.0;
    /// The kilojoule.
    Kilojoule = "kJ", Energy, 1.0e3;
    /// The thermochemical kilocalorie, exactly `4.184 kJ`.
    Kilocalorie = "kcal", Energy, 4.184e3;
    /// The electronvolt, exactly `1.602 176 634e-19 J`.
    Electronvolt = "eV", Energy, ELEMENTARY_CHARGE;
    /// The hartree, the atomic unit of energy (CODATA 2018).
    Hartree = "hartree", Energy, 4.359_744_722_207_1e-18;
    /// The kilojoule per mole, Kekule's energy unit.
    KilojoulePerMole = "kJ/mol", MolarEnergy, 1.0e3;
    /// The thermochemical kilocalorie per mole.
    KilocaloriePerMole = "kcal/mol", MolarEnergy, 4.184e3;
    /// The kilojoule per mole and ångström.
    KilojoulePerMolePerAngstrom = "kJ/mol/A", MolarForce, 1.0e13;
    /// The kilojoule per mole and nm, Kekule's force unit.
    KilojoulePerMolePerNanometer = "kJ/mol/nm", MolarForce, 1.0e12;
    /// The kilojoule per mole and square ångström.
    KilojoulePerMolePerSquareAngstrom = "kJ/mol/A^2", MolarForceConstant, 1.0e23;
    /// The kilojoule per mole and square nm, Kekule's force-constant unit.
    KilojoulePerMolePerSquareNanometer = "kJ/mol/nm^2", MolarForceConstant, 1.0e21;
    /// The bar, `1e5 Pa`, Kekule's pressure unit.
    Bar = "bar", Pressure, 1.0e5;
    /// The nm per ps, Kekule's velocity unit.
    NanometerPerPicosecond = "nm/ps", Velocity, 1.0e3;
}

impl PropertyUnit {
    /// The factor that converts a value in this unit to `other`, which a
    /// value is multiplied by; `None` when `other` measures another kind.
    #[must_use]
    pub fn conversion_factor_to(self, other: Self) -> Option<f64> {
        (self.kind() == other.kind()).then(|| self.scale() / other.scale())
    }
}

impl fmt::Display for PropertyUnit {
    /// The symbol.
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.symbol())
    }
}
