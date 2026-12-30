//! Converting implicit hydrogens to explicit atoms and back.
//!
//! Explicit hydrogens are atoms; an atom's implicit hydrogens are a fixed
//! count or inferred by valence perception. Adding needs current inference
//! for inferred counts, unless [`AddHydrogensScope::FixedOnly`] is chosen.
//! Removing keeps a parent's count inferred only when inference reproduces
//! it, and fixes it otherwise. Neither changes protonation. Both read
//! inferred counts from a perception of the topology before the edit, which
//! the edit leaves stale.
//!
//! ```
//! use kekule::{perception::Perception, smiles};
//!
//! let mut ethanol = smiles::to_topology("CCO")?;
//! let added = ethanol.add_hydrogens(&Perception::of(&ethanol)?, Default::default())?;
//! assert_eq!(added.added().len(), 6);
//! assert_eq!(ethanol.atom_count(), 9);
//!
//! let removed = ethanol.remove_hydrogens(&Perception::of(&ethanol)?)?;
//! assert_eq!(removed.removed().len(), 6);
//! assert_eq!(ethanol.atom_count(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub use crate::algorithms::{
    AddHydrogensOptions, AddHydrogensReport, AddHydrogensScope, AddedHydrogen, AddedHydrogenOrigin,
    HydrogenCountAdjustment, HydrogenTransformError, RemoveHydrogensReport, RemovedHydrogen,
    RetainedHydrogen, RetainedHydrogenReason,
};
