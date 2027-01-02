//! The editor's storage: a dense [`Graph`] and the [`Removals`] its edits
//! recorded, the reads that skip removed rows, and the one renumbering that
//! applies the removals at `finish`.
use crate::diagnostics::EditError;
use crate::fixed_u32_id::FixedId;
use crate::stereo::{StereoGroup, StereoGroupId};
use crate::{
    molecule::{Atom, Bond},
    stereo::{CumulatedChain, StereoElement, StereoElementId},
};

use super::super::graph::{Graph, Kept};
use super::super::system::LayoutId;
use super::{AtomIndex, BondIndex, EditMap, Topology, TopologyEditor};

/// An internal graph-storage invariant violation. The public API cannot
/// produce one, so publication checks it only in debug builds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum GraphValidationError {
    AdjacencySlotCount,
    AtomPropertySlotCount { expected: usize, actual: usize },
    BondPropertySlotCount { expected: usize, actual: usize },
    RemovedAtomHasAdjacency { atom: AtomIndex },
    InvalidBondEndpoint { bond: BondIndex },
    InvalidAdjacencyBond { atom: AtomIndex, bond: BondIndex },
    AdjacencyEndpointMismatch { atom: AtomIndex, bond: BondIndex },
    DuplicateAdjacencyEntry { atom: AtomIndex, bond: BondIndex },
    MissingAdjacencyEntry { atom: AtomIndex, bond: BondIndex },
}

/// Reads of what the editor holds: every read skips the atoms, bonds, and
/// stereo its edits removed.
impl TopologyEditor {
    /// Number of atoms.
    pub fn atom_count(&self) -> usize {
        self.graph.atom_count() - self.removed.atoms.count()
    }

    /// Number of bonds.
    pub fn bond_count(&self) -> usize {
        self.graph.bond_count() - self.removed.bonds.count()
    }

    /// The sum of the asserted formal charges; it needs no perception.
    pub fn formal_charge(&self) -> i64 {
        self.atoms()
            .map(|(_, atom)| i64::from(atom.formal_charge))
            .sum()
    }

    /// One atom, or `None` when `id` names no atom.
    pub fn atom(&self, id: AtomIndex) -> Option<&Atom> {
        if self.removed.atoms.contains(id.index()) {
            return None;
        }
        self.graph.atom(id)
    }

    /// Atoms with their indices, in ascending index order.
    pub fn atoms(
        &self,
    ) -> impl ExactSizeIterator<Item = (AtomIndex, &Atom)> + DoubleEndedIterator + '_ {
        let removed = &self.removed.atoms;
        Kept::new(
            self.graph
                .atoms()
                .filter(move |(id, _)| !removed.contains(id.index())),
            self.atom_count(),
        )
    }

    /// Atom indices in ascending order.
    pub fn atom_indices(
        &self,
    ) -> impl ExactSizeIterator<Item = AtomIndex> + DoubleEndedIterator + '_ {
        self.atoms().map(|(id, _)| id)
    }

    /// One bond, or `None` when `id` names no bond.
    pub fn bond(&self, id: BondIndex) -> Option<&Bond> {
        if self.removed.bonds.contains(id.index()) {
            return None;
        }
        self.graph.bond(id)
    }

    /// Bonds with their indices, in ascending index order.
    pub fn bonds(
        &self,
    ) -> impl ExactSizeIterator<Item = (BondIndex, &Bond)> + DoubleEndedIterator + '_ {
        let removed = &self.removed.bonds;
        Kept::new(
            self.graph
                .bonds()
                .filter(move |(id, _)| !removed.contains(id.index())),
            self.bond_count(),
        )
    }

    /// Bond indices in ascending order.
    pub fn bond_indices(
        &self,
    ) -> impl ExactSizeIterator<Item = BondIndex> + DoubleEndedIterator + '_ {
        self.bonds().map(|(id, _)| id)
    }

    /// Neighbors of one atom in adjacency order, or `None` when `id` names
    /// no atom.
    pub fn neighbors(
        &self,
        id: AtomIndex,
    ) -> Option<impl ExactSizeIterator<Item = AtomIndex> + '_> {
        self.atom(id)?;
        self.graph.neighbors(id)
    }

    /// Bonds incident to one atom in adjacency order, or `None` when `id`
    /// names no atom.
    pub fn incident_bonds(
        &self,
        id: AtomIndex,
    ) -> Option<impl ExactSizeIterator<Item = (BondIndex, &Bond)> + '_> {
        self.atom(id)?;
        self.graph.incident_bonds(id)
    }

    /// The bond joining two atoms, or `None` when they are not bonded or
    /// either names no atom.
    pub fn bond_between(&self, a: AtomIndex, b: AtomIndex) -> Option<BondIndex> {
        self.atom(a)?;
        self.atom(b)?;
        self.graph.bond_between(a, b)
    }

    /// One represented stereo element, or `None` when `id` names no element.
    pub fn stereo_element(&self, id: StereoElementId) -> Option<&StereoElement> {
        if self.removed.stereo_elements.contains(id.index()) {
            return None;
        }
        self.graph.stereo_element(id)
    }

    /// Represented stereo elements with their indices, in ascending index
    /// order.
    pub fn stereo_elements(
        &self,
    ) -> impl ExactSizeIterator<Item = (StereoElementId, &StereoElement)> + DoubleEndedIterator + '_
    {
        let removed = &self.removed.stereo_elements;
        Kept::new(
            self.graph
                .stereo_elements()
                .filter(move |(id, _)| !removed.contains(id.index())),
            self.graph.stereo_elements.len() - removed.count(),
        )
    }

    /// Represented stereo element IDs in ascending order.
    pub fn stereo_element_ids(
        &self,
    ) -> impl ExactSizeIterator<Item = StereoElementId> + DoubleEndedIterator + '_ {
        self.stereo_elements().map(|(id, _)| id)
    }

    /// One enhanced stereo group, or `None` when `id` names no group.
    pub fn stereo_group(&self, id: StereoGroupId) -> Option<&StereoGroup> {
        if self.removed.stereo_groups.contains(id.index()) {
            return None;
        }
        self.graph.stereo_group(id)
    }

    /// Enhanced stereo groups with their indices, in ascending index order.
    pub fn stereo_groups(
        &self,
    ) -> impl ExactSizeIterator<Item = (StereoGroupId, &StereoGroup)> + DoubleEndedIterator + '_
    {
        let removed = &self.removed.stereo_groups;
        Kept::new(
            self.graph
                .stereo_groups()
                .filter(move |(id, _)| !removed.contains(id.index())),
            self.graph.stereo_groups.len() - removed.count(),
        )
    }

    /// The maximal chain of cumulated double bonds through `bond`; see
    /// [`Topology::cumulated_chain`].
    pub fn cumulated_chain(&self, bond: BondIndex) -> Option<CumulatedChain> {
        self.bond(bond)?;
        self.graph.cumulated_chain(bond)
    }

    #[doc(hidden)]
    pub fn require_atom(&self, id: AtomIndex) -> Result<&Atom, EditError> {
        self.atom(id).ok_or_else(|| EditError::missing_atom(id))
    }

    #[doc(hidden)]
    pub fn require_bond(&self, id: BondIndex) -> Result<&Bond, EditError> {
        self.bond(id).ok_or_else(|| EditError::missing_bond(id))
    }

    #[doc(hidden)]
    pub fn require_neighbors(
        &self,
        id: AtomIndex,
    ) -> Result<impl ExactSizeIterator<Item = AtomIndex> + '_, EditError> {
        self.neighbors(id)
            .ok_or_else(|| EditError::missing_atom(id))
    }

    #[doc(hidden)]
    pub fn require_incident_bonds(
        &self,
        id: AtomIndex,
    ) -> Result<impl ExactSizeIterator<Item = (BondIndex, &Bond)> + '_, EditError> {
        self.incident_bonds(id)
            .ok_or_else(|| EditError::missing_atom(id))
    }

    #[doc(hidden)]
    pub fn require_bond_between(
        &self,
        a: AtomIndex,
        b: AtomIndex,
    ) -> Result<Option<BondIndex>, EditError> {
        self.require_atom(a)?;
        self.require_atom(b)?;
        Ok(self.graph.bond_between(a, b))
    }

    pub(crate) fn require_stereo_element(
        &self,
        id: StereoElementId,
    ) -> Result<&StereoElement, EditError> {
        self.stereo_element(id)
            .ok_or_else(|| EditError::missing_stereo_element(id))
    }

    pub(crate) fn require_stereo_group(
        &self,
        id: StereoGroupId,
    ) -> Result<&StereoGroup, EditError> {
        self.stereo_group(id)
            .ok_or_else(|| EditError::missing_stereo_group(id))
    }

    /// Rows the editor's graph holds, removed ones included; per-atom
    /// scratch arrays indexed by editor index have this length.
    #[doc(hidden)]
    pub fn atom_rows(&self) -> usize {
        self.graph.atom_count()
    }

    /// Bond rows, removed ones included.
    pub(crate) fn bond_rows(&self) -> usize {
        self.graph.bond_count()
    }

    /// The ID the next stereo element receives, which issues name.
    pub(crate) fn next_stereo_element_id(&self) -> StereoElementId {
        StereoElementId::new(u32::try_from(self.graph.stereo_elements.len()).unwrap_or(u32::MAX))
    }

    /// The ID the next stereo group receives, which issues name.
    pub(crate) fn next_stereo_group_id(&self) -> StereoGroupId {
        StereoGroupId::new(u32::try_from(self.graph.stereo_groups.len()).unwrap_or(u32::MAX))
    }
}

/// Removal: what an edit removes stays in the graph, marked, until
/// finishing the draft drops it.
impl TopologyEditor {
    /// Marks an atom whose bonds are already removed.
    pub(super) fn remove_atom_row(&mut self, id: AtomIndex) -> Option<Atom> {
        let atom = self.atom(id)?.clone();
        debug_assert!(self.graph.adjacency[id.index()].is_empty());
        self.removed.atoms.insert(id.index());
        Some(atom)
    }

    /// Takes a bond out of the adjacency and marks it.
    pub(super) fn remove_bond_row(&mut self, id: BondIndex) -> Option<Bond> {
        let bond = self.bond(id)?.clone();
        self.graph.detach_bond(id);
        self.removed.bonds.insert(id.index());
        Some(bond)
    }

    /// Marks a stereo element and drops it from every group listing it,
    /// marking a group it leaves empty.
    pub(crate) fn remove_stereo_element_row(
        &mut self,
        id: StereoElementId,
    ) -> Option<StereoElement> {
        let element = self.stereo_element(id)?.clone();
        self.removed.stereo_elements.insert(id.index());
        for index in 0..self.graph.stereo_groups.len() {
            if self.removed.stereo_groups.contains(index) {
                continue;
            }
            let group = &mut self.graph.stereo_groups[index];
            group.members.retain(|member| *member != id);
            if group.members.is_empty() {
                self.removed.stereo_groups.insert(index);
            }
        }
        Some(element)
    }

    /// Marks a stereo group.
    pub(super) fn remove_stereo_group_row(&mut self, id: StereoGroupId) -> Option<StereoGroup> {
        let group = self.stereo_group(id)?.clone();
        self.removed.stereo_groups.insert(id.index());
        Some(group)
    }

    /// Removes every stereo element and group, restarting their IDs.
    pub fn clear_stereo(&mut self) {
        self.chemistry_changed();
        self.graph.clear_stereo();
        self.removed.stereo_elements.clear();
        self.removed.stereo_groups.clear();
    }
}

impl TopologyEditor {
    /// Asserts, in debug builds, that the draft's storage is consistent.
    pub(crate) fn debug_assert_storage(&self) {
        debug_assert_eq!(
            validate_graph(self),
            Ok(()),
            "editors keep graph storage consistent"
        );
    }

    test_support_fn! {
        /// A dense copy of the draft without publication's checks or
        /// canonicalization, for internal algorithms that read a draft as a
        /// topology. Indices are renumbered as at publication; a draft without
        /// removals keeps them. Not part of the API: tests of the workspace
        /// crates read drafts with it.
        fn snapshot(&self) -> (Topology, EditMap) {
            self.clone().into_dense()
        }
    }

    /// Publishes without checks or canonicalization, for tests that perceive
    /// or inject what publication would reject. Not part of the API.
    #[cfg(any(test, feature = "test-support"))]
    #[doc(hidden)]
    pub fn into_unchecked(self) -> Topology {
        self.into_dense().0
    }

    /// Applies the removals and renumbers once.
    pub(crate) fn into_dense(self) -> (Topology, EditMap) {
        let (graph, compaction) = self.graph.into_graph().compact(&self.removed);
        let atoms = compaction.kept_atoms();
        let bonds = compaction.kept_bonds();
        let (hierarchy, chains, residues, hierarchy_map) = self.hierarchy.publish(&atoms);
        let properties = self
            .properties
            .select(&atoms, &bonds, &chains, &residues)
            .expect("draft properties have one row per slot");
        let layout = match self.source {
            Some(source) if !self.changed => source.layout,
            _ => LayoutId::mint(),
        };
        let topology = Topology {
            graph: std::sync::Arc::new(graph),
            hierarchy: std::sync::Arc::new(hierarchy),
            properties: std::sync::Arc::new(properties),
            layout,
            components: std::sync::Arc::new(std::sync::OnceLock::new()),
        };
        let atom_count = topology.atom_count();
        let mut map = EditMap::new(
            compaction.atoms,
            compaction.bonds,
            self.source.map_or(0, |source| source.atoms),
            atom_count,
        );
        map.set_hierarchy(hierarchy_map);
        let [bonds, chains, residues] = self.source.map_or([0; 3], |source| {
            [source.bonds, source.chains, source.residues]
        });
        map.set_source_counts(bonds, chains, residues);
        (topology, map)
    }
}

pub(super) fn validate_graph(editor: &TopologyEditor) -> Result<(), GraphValidationError> {
    let graph: &Graph = &editor.graph;
    if editor.properties.atoms().len() != graph.atom_count() {
        return Err(GraphValidationError::AtomPropertySlotCount {
            expected: graph.atom_count(),
            actual: editor.properties.atoms().len(),
        });
    }
    if editor.properties.bonds().len() != graph.bond_count() {
        return Err(GraphValidationError::BondPropertySlotCount {
            expected: graph.bond_count(),
            actual: editor.properties.bonds().len(),
        });
    }
    if graph.adjacency.len() != graph.atom_count() {
        return Err(GraphValidationError::AdjacencySlotCount);
    }
    for (index, adjacency) in graph.adjacency.iter().enumerate() {
        let atom_id = AtomIndex::from_index(index);
        if editor.atom(atom_id).is_none() && !adjacency.is_empty() {
            return Err(GraphValidationError::RemovedAtomHasAdjacency { atom: atom_id });
        }
        let mut seen = std::collections::BTreeSet::new();
        for &bond_id in adjacency {
            if !seen.insert(bond_id) {
                return Err(GraphValidationError::DuplicateAdjacencyEntry {
                    atom: atom_id,
                    bond: bond_id,
                });
            }
            let Some(bond) = editor.bond(bond_id) else {
                return Err(GraphValidationError::InvalidAdjacencyBond {
                    atom: atom_id,
                    bond: bond_id,
                });
            };
            if ![bond.a(), bond.b()].contains(&atom_id) {
                return Err(GraphValidationError::AdjacencyEndpointMismatch {
                    atom: atom_id,
                    bond: bond_id,
                });
            }
        }
    }
    for (bond_id, bond) in editor.bonds() {
        for atom in [bond.a(), bond.b()] {
            if editor.atom(atom).is_none() {
                return Err(GraphValidationError::InvalidBondEndpoint { bond: bond_id });
            }
            if !graph.adjacency[atom.index()].contains(&bond_id) {
                return Err(GraphValidationError::MissingAdjacencyEntry {
                    atom,
                    bond: bond_id,
                });
            }
        }
    }
    Ok(())
}
