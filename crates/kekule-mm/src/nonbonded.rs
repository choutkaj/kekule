//! Nonbonded settings and pairs of a molecular-mechanics system.

use kekule::topology::TopologyAtomIndex;
use kekule::units::{Quantity, CANONICAL_LENGTH_UNIT, PER_NANOMETER};

use crate::error::{finite, positive, MmParameter, MmSystemError};
use crate::kernels::{CoulombRange, VdwRange};

/// How a pair's Lennard-Jones sigma combines the two atoms' values; epsilon
/// always combines geometrically.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SigmaMixing {
    /// The arithmetic mean (Lorentz-Berthelot), as SMIRNOFF force fields
    /// combine sigma.
    Arithmetic,
    /// The geometric mean, as UFF combines its nonbonded distances.
    Geometric,
}

/// Which Lennard-Jones pairs are evaluated, and how their energy ends.
///
/// A system whose Lennard-Jones and Coulomb interactions both end within
/// some distance is evaluated with a neighbor list, in time that grows with
/// the number of atoms; see [`MmPotential`](crate::MmPotential#cost).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub enum VdwCutoff {
    /// Every pair that is not excluded.
    #[default]
    None,
    /// Pairs within this positive multiple of their mixed sigma. A pair
    /// farther apart contributes no Lennard-Jones energy, so the energy steps
    /// at that distance; nothing switches or shifts it.
    SigmaMultiple(f64),
    /// Pairs closer than `end`, which must be greater than `start`. Up to
    /// `start` a pair has its full energy; between the two it is multiplied
    /// by `1 - 10 t^3 + 15 t^4 - 6 t^5` with
    /// `t = (r - start) / (end - start)`, the switch OpenMM uses. The energy,
    /// its gradient and its second derivative are continuous.
    Switched {
        /// The distance up to which the energy is unchanged.
        start: Quantity<f64>,
        /// The distance from which on it is zero.
        end: Quantity<f64>,
    },
}

/// Which Coulomb pairs are evaluated, and how their energy ends.
///
/// Both cutoffs leave out the interactions beyond them, which for charged
/// molecules are large: they suit a local relaxation, not a comparison of
/// energies of different structures. [`Dielectric`] applies within the
/// cutoff.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub enum CoulombCutoff {
    /// Every pair that is not excluded.
    #[default]
    None,
    /// Pairs closer than this distance `c`, with the energy
    /// `V(r) - V(c) - (r - c) V'(c)`, where `V` is the pair's energy without
    /// a cutoff. The force is that of `V` less its value at `c`, so the
    /// energy and its gradient are continuous and the force is close to that
    /// of `V` at short distances. Steinbach and Brooks
    /// ([10.1002/jcc.540150702](https://doi.org/10.1002/jcc.540150702))
    /// found a hydrated protein's simulation without a cutoff well
    /// approximated from 1.2 nm on, where the distance mattered more than
    /// the way the force ends.
    ShiftedForce(Quantity<f64>),
    /// Pairs closer than `end`, switched off from `start` on as in
    /// [`VdwCutoff::Switched`]. Between the two distances the force of a
    /// charged pair is much larger than without the switch, the more so the
    /// closer they are; a pair up to `start` is unchanged.
    Switched {
        /// The distance up to which the energy is unchanged.
        start: Quantity<f64>,
        /// The distance from which on it is zero.
        end: Quantity<f64>,
    },
}

/// The relative permittivity that divides every Coulomb energy.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Dielectric {
    /// The same positive number at every distance; 1, the default, is
    /// vacuum.
    Constant(f64),
    /// This positive number per length times the distance, so that a Coulomb
    /// energy falls with the square of the distance: a common stand-in for a
    /// solvent's screening. What the literature writes as `4r`, with `r` in
    /// angstroms, is `40` in [`PER_NANOMETER`].
    ProportionalToDistance(Quantity<f64>),
}

impl Default for Dielectric {
    /// Vacuum.
    fn default() -> Self {
        Self::Constant(1.0)
    }
}

impl VdwCutoff {
    /// The checked cutoff with its distances in nm.
    pub(crate) fn range(self) -> Result<VdwRange, MmSystemError> {
        Ok(match self {
            Self::None => VdwRange::All,
            Self::SigmaMultiple(multiple) => {
                VdwRange::SigmaMultiple(positive(MmParameter::VdwCutoffMultiple, multiple)?)
            }
            Self::Switched { start, end } => {
                let (start, end) = switched(start, end)?;
                VdwRange::Switched { start, end }
            }
        })
    }
}

impl CoulombCutoff {
    /// The checked cutoff with its distances in nm.
    pub(crate) fn range(self) -> Result<CoulombRange, MmSystemError> {
        Ok(match self {
            Self::None => CoulombRange::All,
            Self::ShiftedForce(end) => CoulombRange::ShiftedForce(positive(
                MmParameter::CutoffDistance,
                end.value_in(CANONICAL_LENGTH_UNIT)?,
            )?),
            Self::Switched { start, end } => {
                let (start, end) = switched(start, end)?;
                CoulombRange::Switched { start, end }
            }
        })
    }
}

impl Dielectric {
    /// The checked value, in 1/nm for one proportional to the distance.
    pub(crate) fn value(self) -> Result<f64, MmSystemError> {
        match self {
            Self::Constant(value) => positive(MmParameter::Dielectric, value),
            Self::ProportionalToDistance(value) => positive(
                MmParameter::DielectricPerDistance,
                value.value_in(PER_NANOMETER)?,
            ),
        }
    }
}

/// The checked distances of a switch in nm.
fn switched(start: Quantity<f64>, end: Quantity<f64>) -> Result<(f64, f64), MmSystemError> {
    let start = positive(
        MmParameter::SwitchDistance,
        start.value_in(CANONICAL_LENGTH_UNIT)?,
    )?;
    let end = positive(
        MmParameter::CutoffDistance,
        end.value_in(CANONICAL_LENGTH_UNIT)?,
    )?;
    if start < end {
        Ok((start, end))
    } else {
        Err(MmSystemError::SwitchBeyondCutoff { start, end })
    }
}

/// An atom pair whose nonbonded interactions are scaled, such as a 1-4 pair.
///
/// The scales multiply the pair's Lennard-Jones and Coulomb energies. A pair
/// listed nowhere interacts at full strength; an excluded pair not at all.
#[derive(Debug, Clone, PartialEq)]
pub struct ScaledPair {
    atoms: [TopologyAtomIndex; 2],
    vdw_scale: f64,
    electrostatics_scale: f64,
}

impl ScaledPair {
    /// Scales the van der Waals energy of `atoms` by `vdw_scale` and their
    /// Coulomb energy by `electrostatics_scale`.
    ///
    /// A pair whose two scales are both zero is equivalent to an exclusion
    /// ([`MmSystemBuilder::with_exclusions`]); the force-field lowerings emit
    /// such a pair as an exclusion.
    ///
    /// [`MmSystemBuilder::with_exclusions`]: crate::MmSystemBuilder::with_exclusions
    ///
    /// # Errors
    ///
    /// [`MmSystemError::InvalidParameter`] for a scale that is not finite.
    pub fn new(
        atoms: [TopologyAtomIndex; 2],
        vdw_scale: f64,
        electrostatics_scale: f64,
    ) -> Result<Self, MmSystemError> {
        Ok(Self {
            atoms,
            vdw_scale: finite(MmParameter::VdwExceptionScale, vdw_scale)?,
            electrostatics_scale: finite(
                MmParameter::ElectrostaticsExceptionScale,
                electrostatics_scale,
            )?,
        })
    }

    /// The two atoms.
    pub const fn atoms(&self) -> [TopologyAtomIndex; 2] {
        self.atoms
    }

    /// The factor applied to the pair's Lennard-Jones energy.
    pub const fn vdw_scale(&self) -> f64 {
        self.vdw_scale
    }

    /// The factor applied to the pair's Coulomb energy.
    pub const fn electrostatics_scale(&self) -> f64 {
        self.electrostatics_scale
    }
}
