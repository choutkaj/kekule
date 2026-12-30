//! Reconstructible conjugation flags and resonance delocalization.
use std::collections::{BTreeMap, BTreeSet};

use super::{AtomIndex, BondIndex};

/// Installed bond conjugation, by RDKit 2026.03.3 bond-conjugation rules.
/// Aromatic bonds are also conjugated.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConjugationPerception {
    pub(crate) atoms: BTreeSet<AtomIndex>,
    pub(crate) bonds: BTreeSet<BondIndex>,
}

impl ConjugationPerception {
    /// Whether one atom is an endpoint of a conjugated bond.
    pub fn atom_is_conjugated(&self, atom: AtomIndex) -> bool {
        self.atoms.contains(&atom)
    }
    /// Whether one bond is conjugated; aromatic bonds are.
    pub fn bond_is_conjugated(&self, bond: BondIndex) -> bool {
        self.bonds.contains(&bond)
    }
    /// Iterates the endpoints of conjugated bonds in stable ID order.
    pub fn atoms(&self) -> impl ExactSizeIterator<Item = AtomIndex> + DoubleEndedIterator + '_ {
        self.atoms.iter().copied()
    }
    /// Iterates conjugated bonds in stable ID order.
    pub fn bonds(&self) -> impl ExactSizeIterator<Item = BondIndex> + DoubleEndedIterator + '_ {
        self.bonds.iter().copied()
    }
}

/// Connected atoms and bonds: one delocalized group of installed resonance
/// perception, or one connected component of conjugated bonds that
/// contributor enumeration varies.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResonanceGroup {
    pub(crate) atoms: Vec<AtomIndex>,
    pub(crate) bonds: Vec<BondIndex>,
}

impl ResonanceGroup {
    /// A group of `bonds` and their endpoints `atoms`, both in ascending ID
    /// order, checked when its perception is installed on a molecule.
    pub const fn new(atoms: Vec<AtomIndex>, bonds: Vec<BondIndex>) -> Self {
        Self { atoms, bonds }
    }

    /// The endpoints of the group's bonds, in ascending ID order.
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.atoms
    }

    /// The group's bonds, in ascending ID order.
    pub fn bonds(&self) -> &[BondIndex] {
        &self.bonds
    }
}

/// Installed resonance delocalization: the bonds whose order differs between
/// the contributors of their group, partitioned into connected groups.
/// Contributors move one formal charge along an alternating path of
/// non-aromatic bonds, keep every octet as it is, and add no charge; see
/// [`perceive_resonance`](crate::perception::resonance::perceive_resonance).
///
/// Contributors are never enumerated or stored. Aromatic bonds are left to
/// aromaticity and never belong to a group.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResonancePerception {
    pub(crate) groups: Vec<ResonanceGroup>,
    pub(crate) atom_groups: BTreeMap<AtomIndex, usize>,
    pub(crate) bond_groups: BTreeMap<BondIndex, usize>,
}

impl ResonancePerception {
    /// Orders `groups` by smallest bond ID and indexes their members.
    pub(crate) fn new(mut groups: Vec<ResonanceGroup>) -> Self {
        groups.sort_by_key(|group| group.bonds.first().copied());
        let mut atom_groups = BTreeMap::new();
        let mut bond_groups = BTreeMap::new();
        for (index, group) in groups.iter().enumerate() {
            atom_groups.extend(group.atoms.iter().map(|&atom| (atom, index)));
            bond_groups.extend(group.bonds.iter().map(|&bond| (bond, index)));
        }
        Self {
            groups,
            atom_groups,
            bond_groups,
        }
    }
    /// Returns the delocalized groups, ordered by their smallest bond ID.
    pub fn groups(&self) -> &[ResonanceGroup] {
        &self.groups
    }
    /// Whether resonance delocalizes one bond.
    pub fn bond_is_delocalized(&self, bond: BondIndex) -> bool {
        self.bond_groups.contains_key(&bond)
    }
    /// Iterates the delocalized bonds in ascending ID order.
    pub fn bonds(&self) -> impl ExactSizeIterator<Item = BondIndex> + DoubleEndedIterator + '_ {
        self.bond_groups.keys().copied()
    }
    /// Returns the index of the group containing an atom, or `None` when no
    /// delocalized bond ends at it.
    pub fn atom_group(&self, atom: AtomIndex) -> Option<usize> {
        self.atom_groups.get(&atom).copied()
    }
    /// Returns the index of the group containing a bond, or `None` when the
    /// bond is not delocalized.
    pub fn bond_group(&self, bond: BondIndex) -> Option<usize> {
        self.bond_groups.get(&bond).copied()
    }
}
