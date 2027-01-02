//! Derived valence, rings, aromaticity, conjugation, resonance, and
//! hybridization.
//!
//! A [`Perception`] is a value beside the topology it was computed for: it
//! records that topology's layout and is read only with a topology of that
//! layout. [`Perception::perceive`](crate::perception::Perception::perceive) computes
//! the default profile once per unique molecule, and
//! [`Perception::perceive_with`] the profile of explicit [`PerceptionOptions`];
//! the submodules run single steps. A [`Perception`] holds one optional
//! section per step. Hybridization is no section:
//! [`hybridization::atom_hybridizations`] reads perceived sections and
//! returns its own result.
//!
//! ```
//! use kekule::{perception::Perception, smiles};
//!
//! let phenol = smiles::read("Oc1ccccc1")?;
//! assert!(Perception::empty(&phenol).aromaticity().is_none());
//!
//! let perception = Perception::perceive(&phenol)?;
//! let rings = perception.ring_set();
//! assert_eq!(rings.map(|rings| rings.len()), Some(1));
//! let aromaticity = perception.aromaticity().expect("perceived");
//! assert_eq!(aromaticity.atoms().len(), 6);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [`prepare`] returns the perceived copy of one molecule, every hydrogen
//! explicit, that atom typing and charge models read, under one
//! [`PreparationPolicy`].
use std::fmt;

use kekule_core::topology::LayoutId;
pub(crate) mod error;
mod install;
mod merge;
pub use error::PerceptionStep;
pub use install::Perceived;
pub(crate) use merge::PerceptionPart;

pub mod aromaticity;
mod compute;
pub mod conjugation;
pub mod hybridization;
mod molecules;
mod preparation;
pub mod resonance;
pub mod rings;
pub mod valence;

pub(crate) use crate::stereo::cip::CipPerception;
pub(crate) use aromaticity::{AromaticityModel, AromaticityPerception};
#[doc(hidden)]
pub use compute::complete_ring_set;
#[doc(hidden)]
pub use compute::perceive_molecule;
pub(crate) use compute::perceive_molecule_under;
pub use compute::PerceptionOptions;
pub(crate) use conjugation::ConjugationPerception;
pub(crate) use preparation::{atom_list, implicit_hydrogens_message, radicals_message};
pub use preparation::{prepare, PreparationPolicy};
pub(crate) use resonance::{ResonanceGroup, ResonancePerception};
pub(crate) use rings::{
    Ring, RingBasisModel, RingBasisState, RingMembership, RingPerception, RingSet,
};
pub(crate) use valence::{ValenceModel, ValencePerception, ValenceValidation};

/// Reconstructible chemistry derived from a molecule's represented graph.
///
/// A perception is computed from a topology ([`Self::perceive`]) and kept
/// beside it. It records the layout of that topology
/// ([`Topology::shares_layout`](kekule_core::topology::Topology::shares_layout))
/// and is read only with a topology of that layout ([`Self::fits`]); it records
/// no model, because whoever holds it chose the [`PerceptionOptions`] it was
/// computed under. Each perception step installs one section, and each section
/// owns its queries: [`Self::valence`], [`Self::rings`], [`Self::aromaticity`],
/// [`Self::conjugation`], [`Self::resonance`], and the CIP state [`Self::cip`].
/// An absent section has not been perceived.
///
/// ```
/// use kekule::{perception::Perception, smiles};
/// let benzene = smiles::read("c1ccccc1")?;
/// let perception = Perception::perceive(&benzene)?;
/// let aromaticity = perception.aromaticity().expect("perceived");
/// assert_eq!(aromaticity.atoms().len(), 6);
/// assert_eq!(perception.ring_set().map(|set| set.len()), Some(1));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// Equality compares the sections and the atom and bond counts, not the
/// layout, as topology equality compares content.
#[derive(Debug, Clone)]
pub struct Perception {
    /// The layout of the topology this perception describes.
    pub(crate) layout: LayoutId,
    /// That topology's atom and bond counts, checked in debug builds.
    pub(crate) atom_count: usize,
    pub(crate) bond_count: usize,
    /// The hydrogens that topology states; follows from the layout, so
    /// equality leaves it out.
    pub(crate) stated_hydrogens: install::StatedHydrogens,
    pub(crate) valence: Option<ValencePerception>,
    pub(crate) rings: Option<RingPerception>,
    pub(crate) aromaticity: Option<AromaticityPerception>,
    pub(crate) conjugation: Option<ConjugationPerception>,
    pub(crate) resonance: Option<ResonancePerception>,
    pub(crate) cip: Option<CipPerception>,
    /// That the valence, ring, aromaticity, conjugation and resonance
    /// sections are those [`Self::perceive`] computes for the topology: set by
    /// [`Self::perceive`] and cleared by every change to those sections. Stereo
    /// cleanup reads that profile, so it may read this perception rather
    /// than perceive again. Equality leaves it out.
    pub(crate) default_profile: bool,
}

impl PartialEq for Perception {
    fn eq(&self, other: &Self) -> bool {
        self.atom_count == other.atom_count
            && self.bond_count == other.bond_count
            && self.valence == other.valence
            && self.rings == other.rings
            && self.aromaticity == other.aromaticity
            && self.conjugation == other.conjugation
            && self.resonance == other.resonance
            && self.cip == other.cip
    }
}

impl Eq for Perception {}

impl Perception {
    /// Installed valence, or `None` before valence perception.
    pub const fn valence(&self) -> Option<&ValencePerception> {
        self.valence.as_ref()
    }

    /// Installed ring membership and basis, or `None` before ring perception.
    pub const fn rings(&self) -> Option<&RingPerception> {
        self.rings.as_ref()
    }

    /// The perceived rings, or `None` before ring perception or when only
    /// ring membership was perceived: the
    /// [`ring_set`](RingPerception::ring_set) of [`Self::rings`] in one call.
    ///
    /// ```
    /// use kekule::perception::Perception;
    ///
    /// let naphthalene = kekule::smiles::read("c1ccc2ccccc2c1")?;
    /// let perception = Perception::perceive(&naphthalene)?;
    /// let rings = perception.ring_set().expect("the default profile perceives rings");
    /// assert_eq!(rings.len(), 2);
    /// assert!(rings.rings().iter().all(|ring| ring.atoms().len() == 6));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn ring_set(&self) -> Option<&RingSet> {
        self.rings.as_ref()?.ring_set()
    }

    /// Installed aromaticity, or `None` before aromaticity perception.
    pub const fn aromaticity(&self) -> Option<&AromaticityPerception> {
        self.aromaticity.as_ref()
    }

    /// Installed conjugation, including a successfully computed empty set.
    pub const fn conjugation(&self) -> Option<&ConjugationPerception> {
        self.conjugation.as_ref()
    }

    /// Installed resonance delocalization, or `None` before resonance
    /// perception: the bonds whose order differs between contributors, in
    /// connected groups. Default perception installs it.
    pub const fn resonance(&self) -> Option<&ResonancePerception> {
        self.resonance.as_ref()
    }

    /// Installed CIP state, including a successful derivation that assigned
    /// no descriptors.
    pub const fn cip(&self) -> Option<&CipPerception> {
        self.cip.as_ref()
    }

    /// The limits of the installed sections: perception that succeeded but
    /// is less complete than its model intends. Empty for complete
    /// perception. Applications show these beside the perceived results.
    pub fn warnings(&self) -> Vec<PerceptionWarning> {
        let mut warnings = Vec::new();
        if self
            .rings
            .as_ref()
            .and_then(RingPerception::basis)
            .is_some_and(RingBasisState::used_depth_first_fallback)
        {
            warnings.push(PerceptionWarning::RingBasisFallback);
        }
        warnings
    }
}

/// A limit of perception that leaves it valid but incomplete, as
/// [`Perception::warnings`] reports.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PerceptionWarning {
    /// The smallest-ring search was incomplete, as in some cage compounds,
    /// and the ring set is depth-first cycles
    /// ([`RingBasisState::used_depth_first_fallback`]). RDKit-like
    /// aromaticity, canonical ranking, and stereo perception read that set,
    /// so a ring outside it is not perceived aromatic. MDL aromaticity and
    /// SMARTS ring counts refuse the set.
    RingBasisFallback,
}

impl fmt::Display for PerceptionWarning {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::RingBasisFallback => formatter.write_str(
                "The smallest-ring search did not finish. The ring set is depth-first cycles.",
            ),
        }
    }
}

#[cfg(test)]
mod tests;

/// Fails unless `perception`, when a writer's source names one, was computed
/// for the layout of `topology`: an
/// [`DiagnosticKind::Inconsistent`](kekule_core::diagnostics::DiagnosticKind::Inconsistent)
/// write error with the
/// [`TopologyMismatch::Perception`](kekule_core::diagnostics::TopologyMismatch::Perception)
/// as its source.
#[doc(hidden)]
pub fn check_perception(
    format: kekule_core::diagnostics::Format,
    topology: &kekule_core::topology::Topology,
    perception: Option<&Perception>,
) -> Result<(), kekule_core::diagnostics::FormatError> {
    match perception {
        Some(perception) => Perceived::new(topology, perception)
            .map(|_| ())
            .map_err(|mismatch| {
                kekule_core::diagnostics::FormatError::write(
                    format,
                    kekule_core::diagnostics::DiagnosticKind::Inconsistent,
                    "",
                )
                .with_source(mismatch)
            }),
        None => Ok(()),
    }
}
