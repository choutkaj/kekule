//! Identifiers of molecule definitions, instances, their atoms and bonds, and dense
//! positions in a topology.

#[cfg(doc)]
use super::{edit, MoleculeDefinition, Topology};
use crate::molecule::{AtomIndex, BondIndex};
use std::fmt;

fixed_u32_id!(
    /// Semantic identifier of one reusable [`MoleculeDefinition`] in a
    /// [`Topology`].
    ///
    /// Not a dense atom or bond index. Published definition IDs are contiguous
    /// from zero in definition order.
    MoleculeDefinitionId,
    "definition"
);

fixed_u32_id!(
    /// Semantic identifier of one molecule instance in a
    /// [`Topology`].
    ///
    /// Not a dense atom or bond index. Published instance IDs are contiguous
    /// from zero in authoritative instance order, and qualify local IDs as
    /// [`AtomIndex`] and [`BondIndex`].
    MoleculeInstanceId,
    "instance"
);

fixed_u32_id!(
    /// Dense position of one atom in a [`Topology`]'s authoritative atom order.
    ///
    /// The coordinate and property row index shared with structures, not a
    /// semantic ID; translate with [`Topology::atom_id`] and
    /// [`Topology::atom_index`]. Meaningful only for topologies sharing one
    /// layout ([`Topology::shares_layout`]).
    AtomIndex,
    "atom index"
);

fixed_u32_id!(
    /// Dense position of one bond in a [`Topology`]'s authoritative bond order.
    ///
    /// The property row index shared with structures, not a semantic ID;
    /// translate with [`Topology::bond_id`] and [`Topology::bond_index`].
    /// Meaningful only for topologies sharing one layout
    /// ([`Topology::shares_layout`]).
    BondIndex,
    "bond index"
);

/// The local atom of one explicit molecule instance.
///
/// A semantic system atom ID: a definition-local [`AtomIndex`] qualified by the
/// [`MoleculeInstanceId`] containing it. Not a dense index; see
/// [`Topology::atom_index`].
///
/// Every ID of a topology is a position in it. Native decoding and encoding
/// keep it. An edit may change it. The edit's
/// [`EditCorrespondence`](edit::EditCorrespondence) maps atoms, bonds,
/// residues, and chains to the published ones; other IDs have no map.
/// Interpreting a source again may give other IDs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct AtomIndex {
    pub(super) molecule: MoleculeInstanceId,
    pub(super) atom: AtomIndex,
}

impl AtomIndex {
    /// Qualifies local `atom` with instance `molecule`. Nothing is validated.
    pub const fn new(molecule: MoleculeInstanceId, atom: AtomIndex) -> Self {
        Self { molecule, atom }
    }

    /// The molecule instance containing the atom.
    pub const fn instance(self) -> MoleculeInstanceId {
        self.molecule
    }

    /// The definition-local atom ID.
    pub const fn atom(self) -> AtomIndex {
        self.atom
    }
    /// The encoding of this ID for persistence: the instance's raw value in
    /// the high 32 bits and the local atom's raw value in the low 32 bits.
    /// [`Self::from_bits`] restores it. The encoding is frozen.
    ///
    /// ```
    /// use kekule::molecule::AtomIndex;
    /// use kekule::topology::{AtomIndex, MoleculeInstanceId};
    ///
    /// let id = AtomIndex::new(MoleculeInstanceId::new(2), AtomIndex::new(7));
    /// assert_eq!(id.to_bits(), (2 << 32) | 7);
    /// assert_eq!(AtomIndex::from_bits(id.to_bits()), id);
    /// ```
    pub const fn to_bits(self) -> u64 {
        ((self.molecule.raw() as u64) << 32) | self.atom.raw() as u64
    }

    /// Restores an ID from [`Self::to_bits`]. Nothing is validated.
    pub const fn from_bits(bits: u64) -> Self {
        Self::new(
            MoleculeInstanceId::new((bits >> 32) as u32),
            AtomIndex::new(bits as u32),
        )
    }
}

impl fmt::Display for AtomIndex {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{} of {}", self.atom, self.molecule)
    }
}

/// The local bond of one explicit molecule instance.
///
/// A semantic system bond ID: a definition-local [`BondIndex`] qualified by the
/// [`MoleculeInstanceId`] containing it. Not a dense index; see
/// [`Topology::bond_index`]. It is a position, as [`AtomIndex`] is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct BondIndex {
    pub(super) molecule: MoleculeInstanceId,
    pub(super) bond: BondIndex,
}

impl BondIndex {
    /// Qualifies local `bond` with instance `molecule`. Nothing is validated.
    pub const fn new(molecule: MoleculeInstanceId, bond: BondIndex) -> Self {
        Self { molecule, bond }
    }

    /// The molecule instance containing the bond.
    pub const fn instance(self) -> MoleculeInstanceId {
        self.molecule
    }

    /// The definition-local bond ID.
    pub const fn bond(self) -> BondIndex {
        self.bond
    }
    /// The encoding of this ID for persistence: the instance's raw value in
    /// the high 32 bits and the local bond's raw value in the low 32 bits.
    /// [`Self::from_bits`] restores it. The encoding is frozen.
    ///
    /// ```
    /// use kekule::molecule::BondIndex;
    /// use kekule::topology::{BondIndex, MoleculeInstanceId};
    ///
    /// let id = BondIndex::new(MoleculeInstanceId::new(2), BondIndex::new(7));
    /// assert_eq!(id.to_bits(), (2 << 32) | 7);
    /// assert_eq!(BondIndex::from_bits(id.to_bits()), id);
    /// ```
    pub const fn to_bits(self) -> u64 {
        ((self.molecule.raw() as u64) << 32) | self.bond.raw() as u64
    }

    /// Restores an ID from [`Self::to_bits`]. Nothing is validated.
    pub const fn from_bits(bits: u64) -> Self {
        Self::new(
            MoleculeInstanceId::new((bits >> 32) as u32),
            BondIndex::new(bits as u32),
        )
    }
}

impl fmt::Display for BondIndex {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{} of {}", self.bond, self.molecule)
    }
}
