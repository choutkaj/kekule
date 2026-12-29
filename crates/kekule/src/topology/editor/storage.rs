//! The dense copy of a draft, and the invariants of draft storage.
use crate::fixed_u32_id::FixedId;

use super::super::system::LayoutId;
use super::{AtomIndex, BondIndex, EditMap, Topology, TopologyEditor};

/// An internal graph-storage invariant violation. The public API cannot
/// produce one, so publication checks it only in debug builds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum GraphValidationError {
    AdjacencySlotCount,
    AtomPropertySlotCount { expected: usize, actual: usize },
    BondPropertySlotCount { expected: usize, actual: usize },
    TombstonedAtomHasAdjacency { atom: AtomIndex },
    InvalidBondEndpoint { bond: BondIndex },
    InvalidAdjacencyBond { atom: AtomIndex, bond: BondIndex },
    AdjacencyEndpointMismatch { atom: AtomIndex, bond: BondIndex },
    DuplicateAdjacencyEntry { atom: AtomIndex, bond: BondIndex },
    MissingAdjacencyEntry { atom: AtomIndex, bond: BondIndex },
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

    /// A dense copy of the draft without publication's checks or
    /// canonicalization, for internal algorithms that read a draft as a
    /// topology. Indices are renumbered as at publication; a draft without
    /// deleted slots keeps them.
    pub(crate) fn snapshot(&self) -> (Topology, EditMap) {
        self.clone().into_dense()
    }

    /// Publishes without checks or canonicalization, for tests that perceive
    /// or inject what publication would reject.
    #[cfg(test)]
    pub(crate) fn into_unchecked(self) -> Topology {
        self.into_dense().0
    }

    /// [`Self::snapshot`] of a draft that has deleted no atoms or bonds, so
    /// the copy keeps their indices.
    pub(crate) fn snapshot_keeping_ids(&self) -> Topology {
        debug_assert!(!self.graph.atoms.has_deleted() && !self.graph.bonds.has_deleted());
        self.snapshot().0
    }

    /// Renumbers the draft densely. Renumbered stereo elements clear CIP
    /// state; deleted atoms and bonds already dropped perception.
    pub(crate) fn into_dense(self) -> (Topology, EditMap) {
        let elements_changed = self.graph.stereo_elements.has_deleted();
        let mut perception = self.perception;
        if elements_changed {
            perception.cip = None;
        }
        let (graph, compaction) = self.graph.into_dense();
        let atoms = compaction.live_atom_slots();
        let bonds = compaction.live_bond_slots();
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
            graph,
            hierarchy,
            perception,
            properties,
            layout,
            components: std::sync::OnceLock::new(),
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
    let graph = &editor.graph;
    if editor.properties.atoms().len() != graph.atom_slot_count() {
        return Err(GraphValidationError::AtomPropertySlotCount {
            expected: graph.atom_slot_count(),
            actual: editor.properties.atoms().len(),
        });
    }
    if editor.properties.bonds().len() != graph.bond_slot_count() {
        return Err(GraphValidationError::BondPropertySlotCount {
            expected: graph.bond_slot_count(),
            actual: editor.properties.bonds().len(),
        });
    }
    if graph.adjacency.len() != graph.atom_slot_count() {
        return Err(GraphValidationError::AdjacencySlotCount);
    }
    for (index, adjacency) in graph.adjacency.iter().enumerate() {
        let atom_id = AtomIndex::from_index(index);
        if graph.atom(atom_id).is_none() && !adjacency.is_empty() {
            return Err(GraphValidationError::TombstonedAtomHasAdjacency { atom: atom_id });
        }
        let mut seen = std::collections::BTreeSet::new();
        for &bond_id in adjacency {
            if !seen.insert(bond_id) {
                return Err(GraphValidationError::DuplicateAdjacencyEntry {
                    atom: atom_id,
                    bond: bond_id,
                });
            }
            let Some(bond) = graph.bond(bond_id) else {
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
    for (bond_id, bond) in graph.bonds() {
        for atom in [bond.a(), bond.b()] {
            if graph.atom(atom).is_none() {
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
