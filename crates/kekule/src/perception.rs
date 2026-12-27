//! Derived valence, rings, aromaticity, conjugation, resonance, explicit
//! resonance enumeration, and hybridization.
//!
//! [`crate::molecule::Molecule::perceive`] installs Kekule's default transactional perception
//! profile. The nested modules expose the individual expert algorithms.
//! Perception does not alter represented graph chemistry and is invalidated by
//! relevant graph edits.
//!
//! A [`Perception`] holds one optional section per
//! step (valence, rings, aromaticity, conjugation, resonance and CIP). Each
//! section records the model or policy that produced it, and an absent
//! section has not been perceived. Hybridization is not a section:
//! [`hybridization::atom_hybridizations`] reads installed sections and
//! returns its own result.
//!
//! ```
//! use kekule::smiles;
//!
//! let mut phenol = smiles::to_molecules("Oc1ccccc1")?.remove(0);
//! assert!(phenol.perception().aromaticity().is_none());
//! phenol.perceive()?;
//!
//! let perception = phenol.perception();
//! let rings = perception.rings().and_then(|rings| rings.ring_set());
//! assert_eq!(rings.map(|rings| rings.len()), Some(1));
//! let aromaticity = perception.aromaticity().expect("perceived");
//! assert_eq!(aromaticity.atoms().len(), 6);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [`prepare`] returns the perceived private copy of an explicit-hydrogen
//! molecule that atom typing and charge models read, by one
//! [`PreparationPolicy`] that every such model in Kekule's companion crates
//! shares: charge separation of pentavalent nitrogen and phosphorus,
//! perception, and the rejection of implicit hydrogens and, optionally,
//! radicals.

/// Resonance delocalization perception, installed by default perception,
/// and explicit RDKit-like contributor enumeration.
pub mod resonance {
    pub use crate::algorithms::{
        enumerate_resonance, perceive_resonance, ResonanceContributor, ResonanceError,
        ResonanceFlags, ResonanceOptions, ResonancePerceptionError, ResonanceStructures,
    };
    pub use crate::molecule::delocalization::{
        ResonanceGroup, ResonanceModel, ResonancePerception,
    };
}
/// Bond conjugation, including aromatic bonds, without contributor enumeration.
pub mod conjugation {
    pub use crate::algorithms::{perceive_conjugation, ConjugationError};
    pub use crate::molecule::delocalization::{ConjugationModel, ConjugationPerception};
}
/// RDKit-like atom hybridization, read from installed conjugation and
/// implicit hydrogens.
///
/// Hybridization is computed on request and never installed, so a chemical
/// edit leaves an earlier result stale rather than invalidating it.
pub mod hybridization {
    pub use crate::algorithms::{
        atom_hybridizations, AtomHybridizations, Hybridization, HybridizationError,
        HybridizationModel,
    };
}
pub use crate::algorithms::{prepare, PerceptionError, PreparationError, PreparationPolicy};
pub use crate::molecule::perception::{
    DelocalizationViolation, Perception, PerceptionBuildError, PerceptionBuilder,
    PerceptionComponent, PerceptionInstallError, PerceptionWarning,
};

/// Expert valence perception for canonical represented chemistry.
///
/// The RDKit-like model derives the inferred contribution to implicit H
/// from ordinary localized bond orders and represented atom state. It does
/// not require installed ring or aromaticity perception. Source aromatic
/// bonds are localized during format interpretation before this layer is
/// reached.
pub mod valence {
    pub use crate::algorithms::{
        open_valences, perceive_valence, OpenValence, ValenceError, ValenceOptions,
    };
    pub use crate::molecule::perception::{ValenceModel, ValencePerception, ValenceValidation};
    pub use crate::molecule::valence_model::ValenceViolation;
}

/// Ring membership and deterministic ring-basis perception.
///
/// Ring perception installs derived state and never changes represented
/// bond orders.
pub mod rings {
    pub use crate::algorithms::{
        perceive_rings, RingPerceptionError, RingPerceptionOptions, RingPerceptionScope,
    };
    pub use crate::molecule::perception::{
        MalformedRingReason, Ring, RingBasisModel, RingBasisState, RingMembership, RingPerception,
        RingSet,
    };
}

/// Aromaticity perception over canonical localized bond orders.
///
/// Aromatic membership is derived state; Kekule does not store an aromatic
/// bond order in represented graph chemistry.
pub mod aromaticity {
    pub use crate::algorithms::{perceive_aromaticity, AromaticityError, AromaticityOptions};
    pub use crate::molecule::perception::{AromaticityModel, AromaticityPerception};
}
