//! Read views of chains and residues, and the hierarchy reads of a topology.

use super::hierarchy::ResidueLabels;
use super::{AtomIndex, ChainIndex, ResidueClass, ResidueIndex, Topology};
use crate::fixed_u32_id::FixedId;
use crate::properties::{PropertyKey, PropertyValue, PropertyValueRef};
use std::fmt;

impl Topology {
    /// The number of chains.
    pub fn chain_count(&self) -> usize {
        self.hierarchy.chain_count()
    }

    /// The number of residues.
    pub fn residue_count(&self) -> usize {
        self.hierarchy.residue_count()
    }

    /// Every chain in order.
    pub fn chains(&self) -> impl ExactSizeIterator<Item = ChainView<'_>> + DoubleEndedIterator {
        (0..self.chain_count())
            .map(move |chain| ChainView::new(self, ChainIndex::from_index(chain)))
    }

    /// Every residue in order: by chain, and in chain order within one.
    pub fn residues(&self) -> impl ExactSizeIterator<Item = ResidueView<'_>> + DoubleEndedIterator {
        (0..self.residue_count())
            .map(move |residue| ResidueView::new(self, ResidueIndex::from_index(residue)))
    }

    /// One chain, or `None` when `chain` names none.
    pub fn chain(&self, chain: ChainIndex) -> Option<ChainView<'_>> {
        (chain.index() < self.chain_count()).then(|| ChainView::new(self, chain))
    }

    /// One residue, or `None` when `residue` names none.
    pub fn residue(&self, residue: ResidueIndex) -> Option<ResidueView<'_>> {
        (residue.index() < self.residue_count()).then(|| ResidueView::new(self, residue))
    }

    /// The residue holding `atom`, or `None` when it is in none or `atom`
    /// names no atom.
    pub fn residue_of(&self, atom: AtomIndex) -> Option<ResidueView<'_>> {
        self.hierarchy
            .atom_residue(atom)
            .map(|residue| ResidueView::new(self, residue))
    }

    /// The chain holding `atom`'s residue, or `None`.
    pub fn chain_of(&self, atom: AtomIndex) -> Option<ChainView<'_>> {
        self.residue_of(atom).map(ResidueView::chain)
    }

    /// The label name of `atom` (mmCIF `label_atom_id`), such as `CA`, or
    /// `None` when it has none or `atom` names no atom.
    pub fn label_atom_name(&self, atom: AtomIndex) -> Option<&str> {
        self.hierarchy.label_atom_name(atom)
    }

    /// The author name of `atom` (mmCIF `auth_atom_id`), in its own
    /// namespace without label fallback, or `None` when it has none or `atom`
    /// names no atom.
    pub fn author_atom_name(&self, atom: AtomIndex) -> Option<&str> {
        self.hierarchy.author_atom_name(atom)
    }
}

/// One chain of a [`Topology`].
#[derive(Clone, Copy)]
pub struct ChainView<'a> {
    topology: &'a Topology,
    index: ChainIndex,
}

impl fmt::Debug for ChainView<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("ChainView")
            .field("index", &self.index)
            .field("label_id", &self.label_id())
            .finish()
    }
}

impl<'a> ChainView<'a> {
    pub(super) const fn new(topology: &'a Topology, index: ChainIndex) -> Self {
        Self { topology, index }
    }

    /// This chain's index.
    pub const fn index(self) -> ChainIndex {
        self.index
    }

    /// The topology holding this chain.
    pub const fn topology(self) -> &'a Topology {
        self.topology
    }

    /// The label chain identifier (mmCIF `label_asym_id`).
    pub fn label_id(self) -> &'a str {
        &self.labels().label_id
    }

    /// The author chain identifier, or `None` when the source gave none.
    pub fn author_id(self) -> Option<&'a str> {
        self.labels().author_id.as_deref()
    }

    /// This chain's residues in order.
    pub fn residues(self) -> impl ExactSizeIterator<Item = ResidueView<'a>> + DoubleEndedIterator {
        let topology = self.topology;
        topology
            .hierarchy
            .chain_residues(self.index)
            .map(move |residue| ResidueView::new(topology, ResidueIndex::from_index(residue)))
    }

    /// One annotation of this chain.
    pub fn property(self, key: &PropertyKey) -> Option<PropertyValue> {
        self.property_ref(key).map(PropertyValueRef::to_value)
    }

    /// Borrows one annotation without copying string storage.
    pub fn property_ref(self, key: &PropertyKey) -> Option<PropertyValueRef<'a>> {
        self.topology
            .properties
            .chains()
            .value_ref(key, self.index)
            .expect("chain rows cover every chain")
    }

    fn labels(self) -> &'a super::hierarchy::ChainLabels {
        self.topology
            .hierarchy
            .chain(self.index)
            .expect("a view names a chain")
    }
}

/// One residue of a [`Topology`].
#[derive(Clone, Copy)]
pub struct ResidueView<'a> {
    topology: &'a Topology,
    index: ResidueIndex,
}

impl fmt::Debug for ResidueView<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("ResidueView")
            .field("index", &self.index)
            .field("name", &self.name())
            .finish()
    }
}

impl<'a> ResidueView<'a> {
    pub(super) const fn new(topology: &'a Topology, index: ResidueIndex) -> Self {
        Self { topology, index }
    }

    /// This residue's index.
    pub const fn index(self) -> ResidueIndex {
        self.index
    }

    /// The topology holding this residue.
    pub const fn topology(self) -> &'a Topology {
        self.topology
    }

    /// The chain holding this residue.
    pub fn chain(self) -> ChainView<'a> {
        ChainView::new(self.topology, self.record().chain)
    }

    /// The residue (component) name, such as `ALA` or `HOH`.
    pub fn name(self) -> &'a str {
        &self.labels().name
    }

    /// The class of this residue, derived from its component identifier and
    /// atoms.
    pub fn class(self) -> ResidueClass {
        super::classification::residue_class(self)
    }

    /// The label component identifier, or `None` when absent.
    pub fn label_comp_id(self) -> Option<&'a str> {
        self.labels().label_comp_id.as_deref()
    }

    /// The author component identifier, or `None` when absent.
    pub fn author_comp_id(self) -> Option<&'a str> {
        self.labels().author_comp_id.as_deref()
    }

    /// The label sequence number, or `None` when absent.
    pub fn label_seq_id(self) -> Option<i32> {
        self.labels().label_seq_id
    }

    /// The author sequence identifier as written by the source, or `None`.
    pub fn author_seq_id(self) -> Option<&'a str> {
        self.labels().author_seq_id.as_deref()
    }

    /// The insertion code, or `None` when the residue has none.
    pub fn insertion_code(self) -> Option<&'a str> {
        self.labels().insertion_code.as_deref()
    }

    /// This residue's atoms in atom order.
    pub fn atoms(self) -> &'a [AtomIndex] {
        self.topology.hierarchy.residue_atoms(self.index)
    }

    /// One annotation of this residue.
    pub fn property(self, key: &PropertyKey) -> Option<PropertyValue> {
        self.property_ref(key).map(PropertyValueRef::to_value)
    }

    /// Borrows one annotation without copying string storage.
    pub fn property_ref(self, key: &PropertyKey) -> Option<PropertyValueRef<'a>> {
        self.topology
            .properties
            .residues()
            .value_ref(key, self.index)
            .expect("residue rows cover every residue")
    }

    pub(crate) fn labels(self) -> &'a ResidueLabels {
        &self.record().labels
    }

    fn record(self) -> &'a super::hierarchy::ResidueRecord {
        self.topology
            .hierarchy
            .residue(self.index)
            .expect("a view names a residue")
    }
}
