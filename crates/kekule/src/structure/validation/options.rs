//! The thresholds of structure validation and its error.

use std::fmt;

use crate::diagnostics::TopologyMismatch;
use crate::units::{Quantity, CANONICAL_ANGLE_UNIT};

/// The thresholds [`validate`](super::validate) holds a structure to.
///
/// Defaults: atoms clash closer than 60 % of the sum of their van der Waals
/// radii, or 75 % of the sum of their covalent radii where one is a metal; a
/// bond is reported beyond 25 % of its ideal length either way, and an
/// angle beyond 25° of its ideal. Good crystal structures stay within them:
/// localized aromatic and peptide bonds, carboxylates, riding hydrogens,
/// short hydrogen bonds, and metal coordination included. The van der
/// Waals fraction lies below the shortest contacts of a hydrogen bond, and
/// the covalent one below metal–ligand distances, which are near the sum of
/// the covalent radii.
///
/// ```
/// use kekule::structure::validation::ValidationOptions;
/// use kekule::units::{Quantity, DEGREE};
///
/// let strict = ValidationOptions::default()
///     .with_bond_tolerance(0.1)?
///     .with_angle_tolerance(Quantity::new(15.0, DEGREE))?;
/// assert_eq!(strict.bond_tolerance(), 0.1);
/// assert_eq!(strict.clash_fraction(), 0.6);
/// # Ok::<(), kekule::structure::validation::ValidationError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct ValidationOptions {
    clash_fraction: f64,
    metal_clash_fraction: f64,
    bond_tolerance: f64,
    /// In the canonical angle unit.
    angle_tolerance: f64,
}

impl Default for ValidationOptions {
    fn default() -> Self {
        Self {
            clash_fraction: 0.6,
            metal_clash_fraction: 0.75,
            bond_tolerance: 0.25,
            angle_tolerance: 25.0_f64.to_radians(),
        }
    }
}

impl ValidationOptions {
    /// Two atoms, neither a metal, clash closer than this fraction of the
    /// sum of their van der Waals radii; default 0.6.
    pub const fn clash_fraction(&self) -> f64 {
        self.clash_fraction
    }

    /// Sets [`Self::clash_fraction`].
    ///
    /// # Errors
    ///
    /// [`ValidationError::InvalidOption`] for a fraction that is negative or
    /// not finite.
    pub fn with_clash_fraction(mut self, fraction: f64) -> Result<Self, ValidationError> {
        self.clash_fraction = nonnegative(fraction, ValidationOption::ClashFraction)?;
        Ok(self)
    }

    /// Two atoms, one a metal, clash closer than this fraction of the sum of
    /// their covalent radii; default 0.75.
    pub const fn metal_clash_fraction(&self) -> f64 {
        self.metal_clash_fraction
    }

    /// Sets [`Self::metal_clash_fraction`].
    ///
    /// # Errors
    ///
    /// [`ValidationError::InvalidOption`] for a fraction that is negative or
    /// not finite.
    pub fn with_metal_clash_fraction(mut self, fraction: f64) -> Result<Self, ValidationError> {
        self.metal_clash_fraction = nonnegative(fraction, ValidationOption::MetalClashFraction)?;
        Ok(self)
    }

    /// A bond is reported when its length differs from its ideal length by
    /// more than this fraction of the ideal; default 0.25.
    pub const fn bond_tolerance(&self) -> f64 {
        self.bond_tolerance
    }

    /// Sets [`Self::bond_tolerance`].
    ///
    /// # Errors
    ///
    /// [`ValidationError::InvalidOption`] for a fraction that is negative or
    /// not finite.
    pub fn with_bond_tolerance(mut self, tolerance: f64) -> Result<Self, ValidationError> {
        self.bond_tolerance = nonnegative(tolerance, ValidationOption::BondTolerance)?;
        Ok(self)
    }

    /// An angle is reported when it differs from the nearest ideal angle of
    /// its centre's shape by more than this, in the canonical angle unit;
    /// default 25°.
    pub fn angle_tolerance(&self) -> Quantity<f64> {
        Quantity::new(self.angle_tolerance, CANONICAL_ANGLE_UNIT)
    }

    /// Sets [`Self::angle_tolerance`]; any angle unit.
    ///
    /// # Errors
    ///
    /// [`ValidationError::InvalidOption`] for a tolerance that is not an
    /// angle from 0° to 180°.
    pub fn with_angle_tolerance(
        mut self,
        tolerance: Quantity<f64>,
    ) -> Result<Self, ValidationError> {
        self.angle_tolerance = match tolerance.value_in(CANONICAL_ANGLE_UNIT) {
            Ok(value) if (0.0..=std::f64::consts::PI).contains(&value) => value,
            _ => {
                return Err(ValidationError::InvalidOption(
                    ValidationOption::AngleTolerance,
                ))
            }
        };
        Ok(self)
    }

    pub(super) const fn angle_tolerance_radians(&self) -> f64 {
        self.angle_tolerance
    }
}

fn nonnegative(value: f64, option: ValidationOption) -> Result<f64, ValidationError> {
    if value.is_finite() && value >= 0.0 {
        Ok(value)
    } else {
        Err(ValidationError::InvalidOption(option))
    }
}

/// One threshold of [`ValidationOptions`], named by
/// [`ValidationError::InvalidOption`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum ValidationOption {
    /// [`ValidationOptions::clash_fraction`].
    ClashFraction,
    /// [`ValidationOptions::metal_clash_fraction`].
    MetalClashFraction,
    /// [`ValidationOptions::bond_tolerance`].
    BondTolerance,
    /// [`ValidationOptions::angle_tolerance`].
    AngleTolerance,
}

/// Why structure validation could not run.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum ValidationError {
    /// The atoms to validate are a selection of another topology layout than
    /// the structure's.
    TopologyMismatch(TopologyMismatch),
    /// A threshold is outside its range: a fraction is negative or not
    /// finite, or the angle tolerance is not an angle from 0° to 180°.
    InvalidOption(ValidationOption),
}

impl fmt::Display for ValidationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TopologyMismatch(mismatch) => mismatch.fmt(f),
            Self::InvalidOption(option) => f.write_str(match option {
                ValidationOption::ClashFraction => "The clash fraction is negative or not finite.",
                ValidationOption::MetalClashFraction => {
                    "The metal clash fraction is negative or not finite."
                }
                ValidationOption::BondTolerance => {
                    "The bond length tolerance is negative or not finite."
                }
                ValidationOption::AngleTolerance => {
                    "The angle tolerance is not an angle from 0 to 180 degrees."
                }
            }),
        }
    }
}

impl std::error::Error for ValidationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::TopologyMismatch(mismatch) => mismatch.source(),
            Self::InvalidOption(_) => None,
        }
    }
}
