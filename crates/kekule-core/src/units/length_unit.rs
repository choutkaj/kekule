//! The length unit of a coordinate file: [`LengthUnit`].

use std::fmt;

use super::scalar::{Length, ANGSTROM, BOHR, METER, NANOMETER};

/// The length unit a coordinate file writes its coordinates in, such as the
/// ångström of XYZ files. Kekule converts them to and from nm.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum LengthUnit {
    /// The ångström, `1e-10 m`.
    Angstrom,
    /// The nanometre, `1e-9 m`.
    Nanometer,
    /// The bohr, the atomic unit of length (CODATA 2018).
    Bohr,
    /// The metre.
    Meter,
}

impl LengthUnit {
    /// The symbol of the unit: `A`, `nm`, `bohr` or `m`.
    #[must_use]
    pub const fn symbol(self) -> &'static str {
        match self {
            Self::Angstrom => "A",
            Self::Nanometer => "nm",
            Self::Bohr => "bohr",
            Self::Meter => "m",
        }
    }

    /// The unit in metres.
    const fn scale(self) -> f64 {
        match self {
            Self::Angstrom => ANGSTROM,
            Self::Nanometer => NANOMETER,
            Self::Bohr => BOHR,
            Self::Meter => METER,
        }
    }

    /// nm in one unit, the factor [`Length`] converts with.
    #[doc(hidden)]
    pub const fn nm_per_unit(self) -> f64 {
        self.scale() / NANOMETER
    }

    /// Units in one nm, the factor [`Length`] converts with.
    #[doc(hidden)]
    pub const fn unit_per_nm(self) -> f64 {
        NANOMETER / self.scale()
    }

    /// Ångström in one unit, for the distances that bond inference measures
    /// in ångström.
    #[doc(hidden)]
    pub const fn angstrom_per_unit(self) -> f64 {
        self.scale() / ANGSTROM
    }
}

impl Length {
    /// A length of `value` in `unit`, for a unit chosen at run time; the
    /// named constructors, such as [`Length::from_angstrom`], give the same
    /// value bit for bit.
    ///
    /// ```
    /// use kekule::units::{Length, LengthUnit};
    ///
    /// let length = Length::from_unit(1.5, LengthUnit::Angstrom);
    /// assert_eq!(length, Length::from_angstrom(1.5));
    /// assert_eq!(length.in_unit(LengthUnit::Angstrom), 1.5);
    /// ```
    #[must_use]
    pub const fn from_unit(value: f64, unit: LengthUnit) -> Self {
        Self::from_nm(value * unit.nm_per_unit())
    }

    /// The length in `unit`, for a unit chosen at run time; the named
    /// readers, such as [`Length::as_angstrom`], give the same value bit for
    /// bit.
    #[must_use]
    pub const fn in_unit(self, unit: LengthUnit) -> f64 {
        self.as_nm() * unit.unit_per_nm()
    }
}

impl fmt::Display for LengthUnit {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.symbol())
    }
}
