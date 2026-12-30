//! Converting implicit hydrogens to explicit atoms and back.
//!
//! Explicit hydrogens are atoms; an atom's implicit hydrogens are a fixed
//! count or inferred by valence perception. Adding needs current inference
//! for inferred counts, unless [`AddHydrogensScope::FixedOnly`] is chosen.
//! Removing keeps a parent's count inferred only when inference reproduces
//! it, and fixes it otherwise. Neither changes protonation, and both drop
//! perception.
//!
//! ```
//! use kekule::smiles;
//!
//! let mut ethanol = smiles::to_topology("CCO")?;
//! ethanol.perceive()?;
//! let added = ethanol.add_hydrogens(Default::default())?;
//! assert_eq!(added.added().len(), 6);
//! assert_eq!(ethanol.atom_count(), 9);
//!
//! ethanol.perceive()?;
//! let removed = ethanol.remove_hydrogens()?;
//! assert_eq!(removed.removed().len(), 6);
//! assert_eq!(ethanol.atom_count(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub use crate::algorithms::{
    AddHydrogensOptions, AddHydrogensReport, AddHydrogensScope, AddedHydrogen, AddedHydrogenOrigin,
    HydrogenCountAdjustment, HydrogenTransformError, RemoveHydrogensReport, RemovedHydrogen,
    RetainedHydrogen, RetainedHydrogenReason,
};
