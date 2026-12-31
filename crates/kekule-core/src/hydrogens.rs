//! Which explicit hydrogens collapse into their parents' implicit counts,
//! and what adding and removing hydrogens reports. The operations are
//! `kekule-chem`'s.

pub(crate) mod collapse;
#[doc(hidden)]
pub use collapse::{removable_hydrogen, stereo_hydrogen_is_collapsible, stereo_hydrogen_parents};
pub use collapse::{
    AddedHydrogenOrigin, HydrogenCountAdjustment, RemoveHydrogensReport, RemovedHydrogen,
    RetainedHydrogen, RetainedHydrogenReason,
};
