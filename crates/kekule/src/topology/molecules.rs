//! Molecule definitions, their instances, and instance views.

use super::entity_views::{AtomView, BondView};
use super::{
    AtomSiteView, ChainView, ClassAssignment, InstanceAtomId, InstanceBondId, MoleculeClass,
    MoleculeDefinitionId, MoleculeInstanceId, ResidueView, Topology,
};
use crate::molecule::{AtomId, BondId, Molecule};
use crate::properties::{PropertyKey, PropertyValue, PropertyValueRef};
use std::fmt;
use std::sync::Arc;

/// One reusable coordinate-free molecule definition.
///
/// Snapshots share an unchanged definition's molecule instead of copying it:
/// publishing an edit copies only the definitions it changes, and perception
/// shares the definitions it does not perceive again.
#[derive(Debug, Clone)]
pub struct MoleculeDefinition {
    pub(super) id: MoleculeDefinitionId,
    pub(super) molecule: Arc<Molecule>,
    pub(super) class: MoleculeClass,
    // Whether the installed perception is exactly what `Topology::perceived`
    // installs on this graph, so perceiving again would change nothing.
    // Published molecules never change, so the flag cannot go stale.
    pub(super) default_perception: bool,
}

impl PartialEq for MoleculeDefinition {
    fn eq(&self, other: &Self) -> bool {
        self.id == other.id && self.class == other.class && self.molecule == other.molecule
    }
}

impl MoleculeDefinition {
    /// This definition's identifier.
    pub const fn id(&self) -> MoleculeDefinitionId {
        self.id
    }

    /// The definition's molecule, with definition-local atom and bond IDs.
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    /// Returns the canonical class shared by every instance of this definition.
    pub const fn class(&self) -> MoleculeClass {
        self.class
    }
}

/// One explicit instance of a reusable molecule definition.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct MoleculeInstance {
    pub(super) id: MoleculeInstanceId,
    pub(super) definition: MoleculeDefinitionId,
}

impl MoleculeInstance {
    pub(crate) const fn id(&self) -> MoleculeInstanceId {
        self.id
    }

    pub(crate) const fn definition(&self) -> MoleculeDefinitionId {
        self.definition
    }

    pub(crate) const fn qualify_atom(&self, atom: AtomId) -> InstanceAtomId {
        InstanceAtomId::new(self.id, atom)
    }
}

/// One explicit molecule instance borrowed from a [`Topology`].
///
/// This is the instance-first system view. The underlying [`Molecule`] retains
/// definition-local identities, while atoms and bonds reached through this
/// view are qualified by this instance's [`MoleculeInstanceId`]. Hierarchy
/// methods are projections over the one topology-owned hierarchy.
#[derive(Clone, Copy)]
pub struct InstanceView<'a> {
    pub(super) topology: &'a Topology,
    pub(super) id: MoleculeInstanceId,
}

impl fmt::Debug for InstanceView<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("InstanceView")
            .field("id", &self.id)
            .field("definition", &self.definition_id())
            .finish()
    }
}

impl<'a> InstanceView<'a> {
    pub(super) const fn new(topology: &'a Topology, id: MoleculeInstanceId) -> Self {
        Self { topology, id }
    }

    /// Returns this instance's topology-wide molecule identity.
    pub const fn id(self) -> MoleculeInstanceId {
        self.id
    }

    /// Returns the reusable definition referenced by this instance.
    pub fn definition_id(self) -> MoleculeDefinitionId {
        self.topology.instances[self.id.index()].definition()
    }

    /// Returns the reusable definition referenced by this instance.
    pub fn definition(self) -> &'a MoleculeDefinition {
        &self.topology.definitions[self.definition_id().index()]
    }

    /// Returns the definition-owned molecular state for this instance.
    pub fn molecule(self) -> &'a Molecule {
        self.definition().molecule()
    }

    /// Returns the canonical class of this instance's reusable definition.
    pub fn class(self) -> MoleculeClass {
        self.definition().class()
    }

    /// The class of this instance's definition and whether it was assigned
    /// explicitly.
    pub fn class_assignment(self) -> ClassAssignment<MoleculeClass> {
        let explicit = self
            .topology
            .molecule_class_overrides
            .contains_key(&self.definition_id());
        ClassAssignment::new(self.class(), explicit)
    }

    /// One static topology annotation of this instance.
    pub fn property(self, key: &PropertyKey) -> Option<PropertyValue> {
        self.property_ref(key).map(PropertyValueRef::to_value)
    }

    /// Borrows one static annotation without copying string storage.
    pub fn property_ref(self, key: &PropertyKey) -> Option<PropertyValueRef<'a>> {
        self.topology
            .properties
            .molecule_instances()
            .value_ref(key, self.id)
            .expect("dense instance rows cover every instance")
    }

    /// This instance's atoms in local atom-ID order.
    pub fn atoms(self) -> impl Iterator<Item = AtomView<'a>> + 'a {
        let topology = self.topology;
        let instance = self.id;
        self.molecule().atom_ids().map(move |atom| {
            topology
                .atom(InstanceAtomId::new(instance, atom))
                .expect("instance atoms are topology atoms")
        })
    }

    /// This instance's bonds in local bond-ID order.
    pub fn bonds(self) -> impl Iterator<Item = BondView<'a>> + 'a {
        let topology = self.topology;
        let instance = self.id;
        self.molecule().bond_ids().map(move |bond| {
            topology
                .bond(InstanceBondId::new(instance, bond))
                .expect("instance bonds are topology bonds")
        })
    }

    /// Complete chains that contain at least one atom of this instance, in
    /// hierarchy order. A chain is not clipped and may contain other atoms.
    ///
    /// Costs what it returns: the chains of every instance are indexed on
    /// first use, once per layout.
    pub fn chains(self) -> impl ExactSizeIterator<Item = ChainView<'a>> + 'a {
        let topology = self.topology;
        topology
            .hierarchy_index
            .instance_chains(&topology.hierarchy, self.id.index())
            .iter()
            .map(move |&chain| ChainView::new(topology, chain))
    }

    /// Complete residues that contain at least one atom of this instance, in
    /// hierarchy order. A residue is not clipped and may contain other atoms.
    ///
    /// Costs what it returns: the residues of every instance are indexed on
    /// first use, once per layout.
    pub fn residues(self) -> impl ExactSizeIterator<Item = ResidueView<'a>> + 'a {
        let topology = self.topology;
        topology
            .hierarchy_index
            .instance_residues(&topology.hierarchy, self.id.index())
            .iter()
            .map(move |&residue| ResidueView::new(topology, residue))
    }

    /// Atom sites of this instance's atoms, in hierarchy order.
    ///
    /// Costs what it returns: the sites of every instance are indexed on
    /// first use, once per layout.
    pub fn atom_sites(self) -> impl ExactSizeIterator<Item = AtomSiteView<'a>> + 'a {
        let topology = self.topology;
        topology
            .hierarchy_index
            .instance_sites(&topology.hierarchy, self.id.index())
            .iter()
            .map(move |&site| AtomSiteView::new(topology, site))
    }

    /// Qualifies a local atom ID with this instance. Nothing is validated.
    pub const fn qualify_atom(self, atom: AtomId) -> InstanceAtomId {
        InstanceAtomId::new(self.id, atom)
    }

    /// Qualifies a local bond ID with this instance. Nothing is validated.
    pub const fn qualify_bond(self, bond: BondId) -> InstanceBondId {
        InstanceBondId::new(self.id, bond)
    }
}
