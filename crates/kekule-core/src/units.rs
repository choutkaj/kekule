//! Physical values in fixed units.
//!
//! A single value is a typed scalar: [`Length`], [`Area`], [`Angle`],
//! [`Time`], [`MolarEnergy`], [`Charge`] or [`Temperature`]. Each holds one
//! `f64` in the fixed unit of its kind (nm, nm², rad, ps, kJ/mol, e, K) and
//! converts only through named constructors and readers, such as
//! [`Length::from_angstrom`] and [`Angle::as_degrees`], so a value of the
//! wrong kind does not compile.
//!
//! Bulk values are raw `f64` arrays in documented fixed units: positions in
//! nm, velocities in nm/ps, forces in kJ/(mol nm), times in ps, charges in e,
//! B-factors in nm². A coordinate file in another length unit names it with a
//! [`LengthUnit`], and real property values and columns carry a
//! [`PropertyUnit`](crate::properties::PropertyUnit).
//!
//! # Example
//!
//! ```
//! use kekule::units::{Angle, Length, MolarEnergy};
//!
//! let bond = Length::from_angstrom(1.5);
//! assert_eq!(bond.as_nm(), 0.15);
//! assert_eq!(Angle::from_degrees(180.0).as_radians(), std::f64::consts::PI);
//!
//! let barrier = MolarEnergy::from_hartree_per_molecule(0.01);
//! assert!((barrier.as_kj_per_mol() - 26.255).abs() < 1.0e-3);
//! ```

mod length_unit;
mod scalar;

pub use length_unit::LengthUnit;
pub use scalar::{Angle, Area, Charge, Length, MolarEnergy, Temperature, Time};
#[doc(hidden)]
pub use scalar::{ANGSTROM_PER_NM, NM_PER_ANGSTROM};

#[cfg(test)]
mod tests;
