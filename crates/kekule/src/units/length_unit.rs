//! The length unit of a coordinate file: [`LengthUnit`].

use std::fmt;

use super::scalar::{ANGSTROM, BOHR, METER, NANOMETER};

/// The length unit a coordinate file writes its coordinates in, such as the
/// ångström of XYZ files. Kekule converts them to and from nm.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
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

    /// nm in one unit: the factor that converts a coordinate read in this
    /// unit to nm, as [`Length`](super::Length) converts it.
    pub(crate) const fn nm_per_unit(self) -> f64 {
        self.scale() / NANOMETER
    }

    /// Units in one nm: the factor that converts a coordinate in nm to this
    /// unit for writing, as [`Length`](super::Length) converts it.
    pub(crate) const fn unit_per_nm(self) -> f64 {
        NANOMETER / self.scale()
    }

    /// Ångström in one unit, for the distances that bond inference measures
    /// in ångström.
    pub(crate) const fn angstrom_per_unit(self) -> f64 {
        self.scale() / ANGSTROM
    }
}

impl fmt::Display for LengthUnit {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.symbol())
    }
}
