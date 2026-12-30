//! Derived valence, rings, aromaticity, conjugation, resonance, and
//! hybridization.
//!
//! A [`Perception`] is a value beside the topology it was computed for: it
//! records that topology's layout and is read only with a topology of that
//! layout. [`Perception::of`](crate::perception::Perception::of) computes
//! the default profile once per unique molecule, and
//! [`Perception::of_with`] the profile of explicit [`PerceptionOptions`];
//! the submodules run single steps. A [`Perception`] holds one optional
//! section per step. Hybridization is no section:
//! [`hybridization::atom_hybridizations`] reads perceived sections and
//! returns its own result.
//!
//! ```
//! use kekule::{perception::Perception, smiles};
//!
//! let phenol = smiles::to_topology("Oc1ccccc1")?;
//! assert!(Perception::empty(&phenol).aromaticity().is_none());
//!
//! let perception = Perception::of(&phenol)?;
//! let rings = perception.rings().and_then(|rings| rings.ring_set());
//! assert_eq!(rings.map(|rings| rings.len()), Some(1));
//! let aromaticity = perception.aromaticity().expect("perceived");
//! assert_eq!(aromaticity.atoms().len(), 6);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [`prepare`] returns the perceived copy of one molecule, every hydrogen
//! explicit, that atom typing and charge models read, under one
//! [`PreparationPolicy`].

/// Resonance delocalization perception, a section of default perception,
/// and explicit RDKit-like contributor enumeration.
pub mod resonance {
    pub use crate::algorithms::{
        enumerate_resonance, perceive_resonance, ResonanceContributor, ResonanceFlags,
        ResonanceOptions, ResonanceStructures,
    };
    pub use crate::molecule::delocalization::{ResonanceGroup, ResonancePerception};
}
/// Bond conjugation, including aromatic bonds, without contributor enumeration.
pub mod conjugation {
    pub use crate::algorithms::perceive_conjugation;
    pub use crate::molecule::delocalization::ConjugationPerception;
}
/// RDKit-like atom hybridization, read from installed conjugation and
/// implicit hydrogens.
///
/// Hybridization is computed on request and never installed, so a chemical
/// edit leaves an earlier result stale rather than invalidating it.
pub mod hybridization {
    pub use crate::algorithms::{atom_hybridizations, AtomHybridizations, Hybridization};
}
pub use crate::algorithms::{prepare, PerceptionOptions, PreparationError, PreparationPolicy};
pub use crate::molecule::perception::{
    Perceived, Perception, PerceptionError, PerceptionErrorKind, PerceptionStep, PerceptionWarning,
};

/// Expert valence perception for canonical represented chemistry.
///
/// The RDKit-like model derives the inferred contribution to implicit H
/// from ordinary localized bond orders and represented atom state. It does
/// not require installed ring or aromaticity perception. Source aromatic
/// bonds are localized during format interpretation before this layer is
/// reached.
pub mod valence {
    pub use crate::algorithms::{open_valences, perceive_valence, OpenValence, ValenceOptions};
    pub use crate::molecule::perception::{ValenceModel, ValencePerception, ValenceValidation};
    pub use crate::molecule::valence_model::ValenceViolation;
}

/// Ring membership and deterministic ring-basis perception.
///
/// Ring perception installs derived state and never changes represented
/// bond orders.
pub mod rings {
    pub use crate::algorithms::{perceive_rings, RingPerceptionOptions, RingPerceptionScope};
    pub use crate::molecule::perception::{
        Ring, RingBasisModel, RingBasisState, RingMembership, RingPerception, RingSet,
    };
}

/// Aromaticity perception over canonical localized bond orders.
///
/// Aromatic membership is derived state; Kekule does not store an aromatic
/// bond order in represented graph chemistry.
pub mod aromaticity {
    pub use crate::algorithms::{
        localize_aromatic_bonds, perceive_aromaticity, AromaticLocalizationError,
        AromaticityOptions,
    };
    pub use crate::molecule::perception::{AromaticityModel, AromaticityPerception};
}
