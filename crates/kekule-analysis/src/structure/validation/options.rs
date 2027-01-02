//! The thresholds of structure validation and their check.

use crate::diagnostics::{AnalysisError, AnalysisErrorKind};
use kekule_core::units::{Angle, Length};

/// The thresholds [`validate`](super::validate) holds a structure to.
///
/// Defaults: atoms clash closer than 60 % of the sum of their van der Waals
/// radii, or 75 % of the sum of their covalent radii where one is a metal; a
/// bond is reported beyond 25 % of its ideal length either way, and an
/// angle beyond 25° of its ideal. Good crystal structures stay within them,
/// except that a hydrogen bond brings a polar hydrogen within 1.5–1.6 Å of
/// its acceptor, about 0.57 of the sum of their van der Waals radii: short
/// hydrogen bonds are clashes unless [`Self::hydrogen_bond_allowance`] sets
/// an allowance. [`validate`](super::validate) checks the thresholds when it
/// runs.
///
/// ```
/// use kekule::structure::validation::ValidationOptions;
/// use kekule::units::Angle;
///
/// let strict = ValidationOptions {
///     bond_tolerance: 0.1,
///     angle_tolerance: Angle::from_degrees(15.0),
///     ..ValidationOptions::default()
/// };
/// assert_eq!(strict.bond_tolerance, 0.1);
/// assert_eq!(strict.clash_fraction, 0.6);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct ValidationOptions {
    /// Two atoms, neither a metal, clash closer than this fraction of the sum
    /// of their van der Waals radii; default 0.6. A fraction that is negative
    /// or not finite fails with [`AnalysisErrorKind::InvalidValidationOption`].
    pub clash_fraction: f64,
    /// Two atoms, one a metal, clash closer than this fraction of the sum of
    /// their covalent radii; default 0.75. A fraction that is negative or
    /// not finite fails with [`AnalysisErrorKind::InvalidValidationOption`].
    pub metal_clash_fraction: f64,
    /// A bond is reported when its length differs from its ideal length by
    /// more than this fraction of the ideal; default 0.25. A fraction that
    /// is negative or not finite fails with
    /// [`AnalysisErrorKind::InvalidValidationOption`].
    pub bond_tolerance: f64,
    /// An angle is reported when it differs from the nearest ideal angle of its
    /// center's shape by more than this; default 25°. A tolerance that is not
    /// from 0° to 180° fails with
    /// [`AnalysisErrorKind::InvalidValidationOption`].
    pub angle_tolerance: Angle,
    /// Whether an atom of a polymer (a protein, a nucleic acid, a
    /// carbohydrate) is reported at any valence its element and charge do
    /// not take, as every other atom is, and not only above them all;
    /// default `false`.
    ///
    /// Report them in a structure meant to be complete, such as the output
    /// of a preparation, where an atom short of valence is a chain end left
    /// open; a deposited structure has such atoms beside every residue or
    /// atom its model lacks. An implicit hydrogen counts toward a valence,
    /// and readers count a hydrogen a residue's model lacks on its atom.
    ///
    /// ```
    /// use kekule::structure::validation::ValidationOptions;
    ///
    /// let options = ValidationOptions::default();
    /// assert!(!options.open_polymer_valences_reported);
    /// let complete = ValidationOptions {
    ///     open_polymer_valences_reported: true,
    ///     ..options
    /// };
    /// assert!(complete.open_polymer_valences_reported);
    /// ```
    pub open_polymer_valences_reported: bool,
    /// How much closer than its least distance a hydrogen-bond donor and
    /// acceptor may come before they clash; default `None`, no allowance.
    ///
    /// With an allowance, a pair of atoms that a hydrogen bond may join
    /// clashes only closer than its least distance less the allowance (and
    /// never below zero): a donor (a hydrogen bonded to nitrogen, oxygen,
    /// or sulfur, or such an atom bearing a hydrogen) and an acceptor (an
    /// oxygen, or a nitrogen without hydrogens, of no positive charge with
    /// a lone pair that takes a site of its shape,
    /// [`atom_domains`](crate::build::placement::atom_domains)). The
    /// nitrogens of amides, pyrroles, and anilines, whose lone pair the
    /// builder places in their π system, and ammonium nitrogens do not
    /// accept. Roles are read from the structure as it is represented, so
    /// a protonated carboxylic acid's hydrogen donates; a hydrogen that is
    /// not an atom of the structure has no position and makes its atom a
    /// donor heavy atom only. The [`ValidationIssue::Clash`] of such a pair
    /// reports the reduced least distance as its minimum.
    ///
    /// MolProbity's Probe counts an overlap of a donor hydrogen and an
    /// acceptor as a hydrogen bond, and as a clash only beyond 0.6 Å, its
    /// default (Word et al., *J. Mol. Biol.* 285, 1711–1733 (1999),
    /// "Visualizing and quantifying molecular goodness-of-fit: small-probe
    /// contact dots with explicit hydrogen atoms"). An allowance of 0.6 Å
    /// lets a polar hydrogen and an oxygen come to 0.97 Å at the default
    /// clash fraction, so hydrogen bonds pass and true clashes remain.
    ///
    /// An allowance that is not a finite length of zero or more fails with
    /// [`AnalysisErrorKind::InvalidValidationOption`].
    ///
    /// [`ValidationIssue::Clash`]: super::ValidationIssue::Clash
    ///
    /// ```
    /// use kekule::structure::validation::ValidationOptions;
    /// use kekule::units::Length;
    ///
    /// let options = ValidationOptions {
    ///     hydrogen_bond_allowance: Some(Length::from_angstrom(0.6)),
    ///     ..ValidationOptions::default()
    /// };
    /// let allowance = options.hydrogen_bond_allowance.unwrap();
    /// assert!((allowance.as_angstrom() - 0.6).abs() < 1e-12);
    /// assert_eq!(ValidationOptions::default().hydrogen_bond_allowance, None);
    /// ```
    pub hydrogen_bond_allowance: Option<Length>,
}

impl Default for ValidationOptions {
    fn default() -> Self {
        Self {
            clash_fraction: 0.6,
            metal_clash_fraction: 0.75,
            bond_tolerance: 0.25,
            angle_tolerance: Angle::from_degrees(25.0),
            open_polymer_valences_reported: false,
            hydrogen_bond_allowance: None,
        }
    }
}

impl ValidationOptions {
    /// Checks every threshold against its range, in field order.
    pub(super) fn check(&self) -> Result<(), AnalysisError> {
        nonnegative(self.clash_fraction, ValidationOption::ClashFraction)?;
        nonnegative(
            self.metal_clash_fraction,
            ValidationOption::MetalClashFraction,
        )?;
        nonnegative(self.bond_tolerance, ValidationOption::BondTolerance)?;
        if !(0.0..=std::f64::consts::PI).contains(&self.angle_tolerance.as_radians()) {
            return Err(invalid_option(ValidationOption::AngleTolerance));
        }
        if self
            .hydrogen_bond_allowance
            .is_some_and(|allowance| !(allowance.is_finite() && allowance.as_nm() >= 0.0))
        {
            return Err(invalid_option(ValidationOption::HydrogenBondAllowance));
        }
        Ok(())
    }
}

fn nonnegative(value: f64, option: ValidationOption) -> Result<(), AnalysisError> {
    if value.is_finite() && value >= 0.0 {
        Ok(())
    } else {
        Err(invalid_option(option))
    }
}

/// The error of a threshold `option` outside its range.
fn invalid_option(option: ValidationOption) -> AnalysisError {
    let message = match option {
        ValidationOption::ClashFraction => "The clash fraction is negative or not finite.",
        ValidationOption::MetalClashFraction => {
            "The metal clash fraction is negative or not finite."
        }
        ValidationOption::BondTolerance => "The bond length tolerance is negative or not finite.",
        ValidationOption::AngleTolerance => {
            "The angle tolerance is not an angle from 0 to 180 degrees."
        }
        ValidationOption::HydrogenBondAllowance => {
            "The hydrogen-bond allowance is not a length of zero or more."
        }
    };
    AnalysisError::new(AnalysisErrorKind::InvalidValidationOption(option), message)
}

/// One threshold of [`ValidationOptions`], named by
/// [`AnalysisErrorKind::InvalidValidationOption`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ValidationOption {
    /// [`ValidationOptions::clash_fraction`].
    ClashFraction,
    /// [`ValidationOptions::metal_clash_fraction`].
    MetalClashFraction,
    /// [`ValidationOptions::bond_tolerance`].
    BondTolerance,
    /// [`ValidationOptions::angle_tolerance`].
    AngleTolerance,
    /// [`ValidationOptions::hydrogen_bond_allowance`].
    HydrogenBondAllowance,
}
