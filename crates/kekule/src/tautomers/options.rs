use std::collections::BTreeSet;

use super::transforms::TautomerTransform;
use crate::topology::AtomIndex;

/// Options of [`enumerate_tautomers`](super::enumerate_tautomers) and
/// [`canonical_tautomer`](super::canonical_tautomer).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TautomerOptions {
    max_tautomers: usize,
    max_transforms: usize,
    excluded_transforms: BTreeSet<TautomerTransform>,
    fixed_atoms: BTreeSet<AtomIndex>,
    mobile_atoms: Option<BTreeSet<AtomIndex>>,
    reversible: bool,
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
        }
    }
}

impl TautomerOptions {
    /// The [`Default`] of [`Self::max_tautomers`], as in RDKit.
    pub const DEFAULT_MAX_TAUTOMERS: usize = 1_000;
    /// The [`Default`] of [`Self::max_transforms`], as in RDKit.
    pub const DEFAULT_MAX_TRANSFORMS: usize = 1_000;

    /// Whether every transform is also undone, unless that makes cumulated
    /// double bonds. Some transforms have no
    /// reverse among the others, so without this a tautomer may not lead back
    /// to the molecule it came from, and the two may have different canonical
    /// tautomers. RDKit only applies transforms forward.
    pub const fn reversible(&self) -> bool {
        self.reversible
    }

    /// Sets [`Self::reversible`].
    #[must_use]
    pub const fn with_reversible(mut self, reversible: bool) -> Self {
        self.reversible = reversible;
        self
    }

    /// Enumeration stops once it holds this many tautomers, the input
    /// included.
    pub const fn max_tautomers(&self) -> usize {
        self.max_tautomers
    }

    /// Sets [`Self::max_tautomers`]. The input is always in the result, so
    /// zero counts as one.
    #[must_use]
    pub const fn with_max_tautomers(mut self, max_tautomers: usize) -> Self {
        self.max_tautomers = max_tautomers;
        self
    }

    /// Enumeration stops at this many transform applications. A transform
    /// that applies at several places of one tautomer counts once for it.
    pub const fn max_transforms(&self) -> usize {
        self.max_transforms
    }

    /// Sets [`Self::max_transforms`].
    #[must_use]
    pub const fn with_max_transforms(mut self, max_transforms: usize) -> Self {
        self.max_transforms = max_transforms;
        self
    }

    /// The transforms that are not applied; none by default.
    pub const fn excluded_transforms(&self) -> &BTreeSet<TautomerTransform> {
        &self.excluded_transforms
    }

    /// Sets [`Self::excluded_transforms`]. Most equilibria are two
    /// transforms, one for each direction; exclude both to leave a group
    /// alone.
    #[must_use]
    pub fn with_excluded_transforms(
        mut self,
        transforms: impl IntoIterator<Item = TautomerTransform>,
    ) -> Self {
        self.excluded_transforms = transforms.into_iter().collect();
        self
    }

    /// The atoms no transform may touch; none by default. Such an atom keeps
    /// its hydrogens, its charge, the orders of its bonds and its stereo in
    /// every tautomer, up to the choice of Kekulé form of an aromatic ring.
    pub const fn fixed_atoms(&self) -> &BTreeSet<AtomIndex> {
        &self.fixed_atoms
    }

    /// Sets [`Self::fixed_atoms`], such as an atom bound covalently to a
    /// protein. A hydrogen atom fixes the atom it is bonded to.
    #[must_use]
    pub fn with_fixed_atoms(mut self, atoms: impl IntoIterator<Item = AtomIndex>) -> Self {
        self.fixed_atoms = atoms.into_iter().collect();
        self
    }

    /// The only atoms transforms may touch, or `None` for every atom, the
    /// default. [`Self::fixed_atoms`] are fixed even when listed here.
    pub const fn mobile_atoms(&self) -> Option<&BTreeSet<AtomIndex>> {
        self.mobile_atoms.as_ref()
    }

    /// Sets [`Self::mobile_atoms`]. A transform applies when its whole path,
    /// from the atom that loses the hydrogen to the atom that gains it, is
    /// listed.
    #[must_use]
    pub fn with_mobile_atoms(mut self, atoms: impl IntoIterator<Item = AtomIndex>) -> Self {
        self.mobile_atoms = Some(atoms.into_iter().collect());
        self
    }
}
