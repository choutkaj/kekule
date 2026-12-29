//! Read views of chains, residues, and atom sites.

use super::entity_views::AtomView;
use super::hierarchy::ResidueLabels;
use super::hierarchy::{AtomSiteId, AtomSiteMetadata, ChainIndex, ResidueIndex};
use super::{ClassAssignment, ResidueClass, Topology, AtomIndex};
use crate::properties::{PropertyKey, PropertyValue, PropertyValueRef};
use std::fmt;

/// A topology-global hierarchy chain borrowed from a [`Topology`].
#[derive(Clone, Copy)]
pub struct ChainView<'a> {
    pub(super) topology: &'a Topology,
    pub(super) id: ChainIndex,
}

impl fmt::Debug for ChainView<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("ChainView")
            .field("id", &self.id)
            .finish()
    }
}

impl<'a> ChainView<'a> {
    pub(super) const fn new(topology: &'a Topology, id: ChainIndex) -> Self {
        Self { topology, id }
    }

    /// This chain's identifier.
    pub const fn id(self) -> ChainIndex {
        self.id
    }

    /// The label chain identifier (mmCIF `label_asym_id`).
    pub fn label_id(self) -> &'a str {
        self.topology.hierarchy.chain_label_id(self.id)
    }

    /// The author chain identifier, or `None` when the source gave none.
    pub fn author_id(self) -> Option<&'a str> {
        self.topology.hierarchy.chain_author_id(self.id)
    }

    /// This chain's residues in chain order.
    pub fn residues(self) -> impl ExactSizeIterator<Item = ResidueView<'a>> + 'a {
        let topology = self.topology;
        topology
            .hierarchy
            .chain_residues(self.id)
            .iter()
            .map(move |&residue| ResidueView::new(topology, residue))
    }

    /// One static topology annotation of this node.
    pub fn property(self, key: &PropertyKey) -> Option<PropertyValue> {
        self.property_ref(key).map(PropertyValueRef::to_value)
    }

    /// Borrows one static annotation without copying string storage.
    pub fn property_ref(self, key: &PropertyKey) -> Option<PropertyValueRef<'a>> {
        self.topology
            .properties
            .chains()
            .value_ref(key, self.id)
            .expect("dense hierarchy rows cover every node")
    }
}

/// A topology-global hierarchy residue borrowed from a [`Topology`].
#[derive(Clone, Copy)]
pub struct ResidueView<'a> {
    pub(super) topology: &'a Topology,
    pub(super) id: ResidueIndex,
}

impl fmt::Debug for ResidueView<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("ResidueView")
            .field("id", &self.id)
            .finish()
    }
}

impl<'a> ResidueView<'a> {
    pub(super) const fn new(topology: &'a Topology, id: ResidueIndex) -> Self {
        Self { topology, id }
    }

    /// This residue's identifier.
    pub const fn id(self) -> ResidueIndex {
        self.id
    }

    /// The chain containing this residue.
    pub fn chain(self) -> ChainView<'a> {
        ChainView::new(
            self.topology,
            self.topology.hierarchy.residue_chain(self.id),
        )
    }

    /// The residue (component) name, such as `ALA` or `HOH`.
    pub fn name(self) -> &'a str {
        self.labels().name()
    }

    /// Returns this topology-owned residue's canonical class.
    pub fn class(self) -> ResidueClass {
        self.topology.hierarchy.residue_class(self.id)
    }

    /// This residue's class and whether it was assigned explicitly.
    pub fn class_assignment(self) -> ClassAssignment<ResidueClass> {
        let hierarchy = &self.topology.hierarchy;
        ClassAssignment::new(
            hierarchy.residue_class(self.id),
            hierarchy.explicit_residue_class(self.id).is_some(),
        )
    }

    /// The label component identifier, or `None` when absent.
    pub fn label_comp_id(self) -> Option<&'a str> {
        self.labels().label_comp_id()
    }

    /// The author component identifier, or `None` when absent.
    pub fn author_comp_id(self) -> Option<&'a str> {
        self.labels().author_comp_id()
    }

    /// The label sequence number, or `None` when absent.
    pub fn label_seq_id(self) -> Option<i32> {
        self.labels().label_seq_id()
    }

    /// The author sequence identifier as written by the source, or `None`.
    pub fn author_seq_id(self) -> Option<&'a str> {
        self.labels().author_seq_id()
    }

    /// The insertion code, or `None` when the residue has none.
    pub fn insertion_code(self) -> Option<&'a str> {
        self.labels().insertion_code()
    }

    /// This residue's atom sites in residue order.
    pub fn atom_sites(self) -> impl ExactSizeIterator<Item = AtomSiteView<'a>> + 'a {
        let topology = self.topology;
        topology
            .hierarchy
            .residue_sites(self.id)
            .iter()
            .map(move |&site| AtomSiteView::new(topology, site))
    }

    /// One static topology annotation of this node.
    pub fn property(self, key: &PropertyKey) -> Option<PropertyValue> {
        self.property_ref(key).map(PropertyValueRef::to_value)
    }

    /// Borrows one static annotation without copying string storage.
    pub fn property_ref(self, key: &PropertyKey) -> Option<PropertyValueRef<'a>> {
        self.topology
            .properties
            .residues()
            .value_ref(key, self.id)
            .expect("dense hierarchy rows cover every node")
    }

    pub(super) fn labels(self) -> &'a ResidueLabels {
        self.topology.hierarchy.residue_labels(self.id)
    }
}

/// A topology-global hierarchy atom site borrowed from a [`Topology`].
#[derive(Clone, Copy)]
pub struct AtomSiteView<'a> {
    pub(super) topology: &'a Topology,
    pub(super) id: AtomSiteId,
}

impl fmt::Debug for AtomSiteView<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("AtomSiteView")
            .field("id", &self.id)
            .finish()
    }
}

impl<'a> AtomSiteView<'a> {
    pub(super) const fn new(topology: &'a Topology, id: AtomSiteId) -> Self {
        Self { topology, id }
    }

    /// This atom site's identifier.
    pub const fn id(self) -> AtomSiteId {
        self.id
    }

    /// The dense index of this site's atom. Constant time, and cheaper than
    /// [`Self::atom`] because it reads no atom.
    pub fn atom_index(self) -> AtomIndex {
        self.topology.hierarchy_index.site_atom(self.id)
    }

    /// The topology atom this site describes.
    pub fn atom(self) -> AtomView<'a> {
        AtomView::new(self.topology, self.atom_index())
    }

    /// The residue containing this site.
    pub fn residue(self) -> ResidueView<'a> {
        ResidueView::new(self.topology, self.topology.hierarchy.site_residue(self.id))
    }

    /// Source atom-site labels.
    pub fn metadata(self) -> &'a AtomSiteMetadata {
        self.topology.hierarchy.site_metadata(self.id)
    }

    /// One static topology annotation of this node.
    pub fn property(self, key: &PropertyKey) -> Option<PropertyValue> {
        self.property_ref(key).map(PropertyValueRef::to_value)
    }

    /// Borrows one static annotation without copying string storage.
    pub fn property_ref(self, key: &PropertyKey) -> Option<PropertyValueRef<'a>> {
        self.topology
            .properties
            .atom_sites()
            .value_ref(key, self.id)
            .expect("dense hierarchy rows cover every node")
    }
}
