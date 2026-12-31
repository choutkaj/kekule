use std::collections::BTreeSet;

use super::transforms::TautomerTransform;
use kekule_core::diagnostics::{Cancellation, ProgressCallback};
use kekule_core::topology::AtomIndex;

/// Options of [`enumerate_tautomers`](super::enumerate_tautomers) and
/// [`canonical_tautomer`](super::canonical_tautomer).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TautomerOptions {
    /// Enumeration stops once it holds this many tautomers, the input
    /// included. The input is always in the result, so zero counts as one.
    pub max_tautomers: usize,
    /// Enumeration stops at this many transform applications. A transform
    /// that applies at several places of one tautomer counts once for it.
    pub max_transforms: usize,
    /// The transforms that are not applied; none by default. Most equilibria
    /// are two transforms, one for each direction; exclude both to leave a
    /// group alone.
    pub excluded_transforms: BTreeSet<TautomerTransform>,
    /// The atoms no transform may touch, such as an atom bound covalently to
    /// a protein; none by default. Such an atom keeps its hydrogens, its
    /// charge, the orders of its bonds and its stereo in every tautomer, up
    /// to the choice of Kekulé form of an aromatic ring. A hydrogen atom
    /// fixes the atom it is bonded to.
    pub fixed_atoms: BTreeSet<AtomIndex>,
    /// The only atoms transforms may touch, or `None` for every atom, the
    /// default. A transform applies when its whole path, from the atom that
    /// loses the hydrogen to the atom that gains it, is listed.
    /// [`Self::fixed_atoms`] are fixed even when listed here.
    pub mobile_atoms: Option<BTreeSet<AtomIndex>>,
    /// Whether every transform is also undone, unless that makes cumulated
    /// double bonds. Some transforms have no
    /// reverse among the others, so without this a tautomer may not lead back
    /// to the molecule it came from, and the two may have different canonical
    /// tautomers. RDKit only applies transforms forward.
    pub reversible: bool,
    /// Stops the work, polled once per tautomer found and once per tautomer
    /// published; `None` by default.
    pub cancellation: Option<Cancellation>,
    /// Follows the tautomer forms found, of [`Self::max_tautomers`], a bound
    /// the work may end below; `None` by default.
    pub progress: Option<ProgressCallback>,
}

impl Default for TautomerOptions {
    fn default() -> Self {
        Self {
            max_tautomers: Self::DEFAULT_MAX_TAUTOMERS,
            max_transforms: Self::DEFAULT_MAX_TRANSFORMS,
            excluded_transforms: BTreeSet::new(),
            fixed_atoms: BTreeSet::new(),
            mobile_atoms: None,
            reversible: true,
            cancellation: None,
            progress: None,
        }
    }
}

impl TautomerOptions {
    /// The [`Default`] of [`Self::max_tautomers`], as in RDKit.
    pub const DEFAULT_MAX_TAUTOMERS: usize = 1_000;
    /// The [`Default`] of [`Self::max_transforms`], as in RDKit.
    pub const DEFAULT_MAX_TRANSFORMS: usize = 1_000;
}
