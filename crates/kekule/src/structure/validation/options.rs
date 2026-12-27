//! The thresholds of structure validation and its error.

use std::fmt;

use crate::diagnostics::TopologyMismatch;
use crate::units::{Quantity, CANONICAL_ANGLE_UNIT, CANONICAL_LENGTH_UNIT};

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
/// An atom of a polymer is reported only above every valence of its element
/// and charge, since a deposited structure leaves atoms short of valence
/// beside the residues it lacks.
/// [`Self::with_open_polymer_valences_reported`] reports those too, for a
/// structure that is meant to be complete.
///
/// A hydrogen bond brings a polar hydrogen within 1.5–1.6 Å of its
/// acceptor, about 0.57 of the sum of their van der Waals radii, so short
/// hydrogen bonds such as a water's to a carboxylate are clashes by default.
/// [`Self::with_hydrogen_bond_allowance`] lets a donor and an acceptor
/// overlap further, as MolProbity's Probe does.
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
    open_polymer_valences_reported: bool,
    /// In the canonical length unit.
    hydrogen_bond_allowance: Option<f64>,
}

impl Default for ValidationOptions {
    fn default() -> Self {
        Self {
            clash_fraction: 0.6,
            metal_clash_fraction: 0.75,
            bond_tolerance: 0.25,
            angle_tolerance: 25.0_f64.to_radians(),
            open_polymer_valences_reported: false,
            hydrogen_bond_allowance: None,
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

    /// Whether an atom of a polymer (a protein, a nucleic acid, a
    /// carbohydrate) is reported at any valence its element and charge do
    /// not take, as every other atom is, and not only above them all;
    /// default `false`.
    pub const fn open_polymer_valences_reported(&self) -> bool {
        self.open_polymer_valences_reported
    }

    /// Sets [`Self::open_polymer_valences_reported`].
    ///
    /// Report them in a structure that is meant to be complete, such as the
    /// output of a preparation or a file a modelling program wrote: there
    /// an atom short of valence is a chain end left open, as at a break
    /// that no cap closes. A deposited structure has such atoms beside the
    /// residues its model lacks, on both sides of a chain break and at the
    /// first and last residue of a chain modelled short of its sequence,
    /// and at a chain end that lacks an atom, as the terminal oxygen of a
    /// last residue.
    ///
    /// An implicit hydrogen counts toward a valence like any other, so an
    /// atom is not reported for a hydrogen that is not an atom of the
    /// structure: Kekule's readers count a hydrogen that a residue's model
    /// lacks on its atom.
    ///
    /// ```
    /// use kekule::structure::validation::ValidationOptions;
    ///
    /// let options = ValidationOptions::default();
    /// assert!(!options.open_polymer_valences_reported());
    /// assert!(options
    ///     .with_open_polymer_valences_reported(true)
    ///     .open_polymer_valences_reported());
    /// ```
    #[must_use]
    pub const fn with_open_polymer_valences_reported(mut self, reported: bool) -> Self {
        self.open_polymer_valences_reported = reported;
        self
    }

    /// How much closer than its least distance a hydrogen-bond donor and
    /// acceptor may come before they clash, in the canonical length unit;
    /// default `None`, no allowance.
    pub fn hydrogen_bond_allowance(&self) -> Option<Quantity<f64>> {
        self.hydrogen_bond_allowance
            .map(|allowance| Quantity::new(allowance, CANONICAL_LENGTH_UNIT))
    }

    pub(super) const fn hydrogen_bond_allowance_nanometers(&self) -> Option<f64> {
        self.hydrogen_bond_allowance
    }

    /// Sets [`Self::hydrogen_bond_allowance`]; any length unit, or `None`
    /// for no allowance.
    ///
    /// With an allowance, a pair of atoms that a hydrogen bond may join
    /// clashes only closer than its least distance less the allowance (and
    /// never below zero): a donor (a hydrogen bonded to nitrogen, oxygen,
    /// or sulfur, or such an atom bearing a hydrogen) and an acceptor (an
    /// oxygen, or a nitrogen without hydrogens, of no positive charge with
    /// a lone pair that takes a site of its shape,
    /// [`atom_domains`](crate::structure::placement::atom_domains)). The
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
    /// [`ValidationIssue::Clash`]: super::ValidationIssue::Clash
    ///
    /// # Errors
    ///
    /// [`ValidationError::InvalidOption`] for an allowance that is not a
    /// finite length of zero or more.
    ///
    /// ```
    /// use kekule::structure::validation::ValidationOptions;
    /// use kekule::units::{Quantity, ANGSTROM};
    ///
    /// let options = ValidationOptions::default()
    ///     .with_hydrogen_bond_allowance(Some(Quantity::new(0.6, ANGSTROM)))?;
    /// let allowance = options.hydrogen_bond_allowance().unwrap();
    /// assert!((allowance.value_in(ANGSTROM)? - 0.6).abs() < 1e-12);
    /// assert_eq!(ValidationOptions::default().hydrogen_bond_allowance(), None);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_hydrogen_bond_allowance(
        mut self,
        allowance: Option<Quantity<f64>>,
    ) -> Result<Self, ValidationError> {
        self.hydrogen_bond_allowance = match allowance {
            None => None,
            Some(allowance) => match allowance.value_in(CANONICAL_LENGTH_UNIT) {
                Ok(value) if value.is_finite() && value >= 0.0 => Some(value),
                _ => {
                    return Err(ValidationError::InvalidOption(
                        ValidationOption::HydrogenBondAllowance,
                    ))
                }
            },
        };
        Ok(self)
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
    /// [`ValidationOptions::hydrogen_bond_allowance`].
    HydrogenBondAllowance,
}

/// Why structure validation could not run.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum ValidationError {
    /// The atoms to validate are a selection of another topology layout than
    /// the structure's.
    TopologyMismatch(TopologyMismatch),
    /// A threshold is outside its range: a fraction is negative or not
    /// finite, the angle tolerance is not an angle from 0° to 180°, or the
    /// hydrogen-bond allowance is not a finite length of zero or more.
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
                ValidationOption::HydrogenBondAllowance => {
                    "The hydrogen-bond allowance is not a length of zero or more."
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
