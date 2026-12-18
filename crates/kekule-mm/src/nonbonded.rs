//! Nonbonded settings and pairs of a molecular-mechanics system.

use kekule::topology::TopologyAtomIndex;

use crate::error::{finite, MmParameter, MmSystemError};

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

/// Which Lennard-Jones pairs are evaluated.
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
