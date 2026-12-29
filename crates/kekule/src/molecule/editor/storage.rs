//! The dense copy of a draft, and the invariants of draft storage.
use crate::fixed_u32_id::FixedId;

use super::super::*;
use super::MoleculeEditor;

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

impl MoleculeEditor {
    /// Asserts, in debug builds, that the draft's storage is consistent.
    pub(crate) fn debug_assert_storage(&self) {
        debug_assert_eq!(
            validate_graph(self),
            Ok(()),
            "editors keep graph storage consistent"
        );
    }

    /// A dense copy of the draft without publication's checks or
    /// canonicalization, for internal algorithms that need a [`Molecule`]
    /// reading a draft. It may be empty or disconnected and must not escape
    /// the crate. IDs are renumbered as at publication; a draft without
    /// deleted slots keeps them.
    pub(crate) fn snapshot(&self) -> (Molecule, SlotCompaction) {
        self.clone().into_dense()
    }

    /// Publishes without checks or canonicalization, for tests that perceive
    /// or inject what publication would reject.
    #[cfg(test)]
    pub(crate) fn into_unchecked(self) -> Molecule {
        self.into_dense().0
    }

    /// [`Self::snapshot`] of a draft that has deleted no atoms or bonds, so
    /// the copy keeps their IDs.
    pub(crate) fn snapshot_keeping_ids(&self) -> Molecule {
        debug_assert!(!self.graph.atoms.has_deleted() && !self.graph.bonds.has_deleted());
        self.snapshot().0
    }

    /// Renumbers the draft densely. Renumbered atoms or bonds clear
    /// perception, which their deletion already invalidated; renumbered stereo
    /// elements clear only CIP state.
    pub(crate) fn into_dense(self) -> (Molecule, SlotCompaction) {
        let atoms_changed = self.graph.atoms.has_deleted();
        let bonds_changed = self.graph.bonds.has_deleted();
        let elements_changed = self.graph.stereo_elements.has_deleted();
        let mut perception = self.perception;
        let mut properties = self.properties;
        let (graph, compaction) = self.graph.into_dense();
        if atoms_changed {
            *properties.atoms_mut() = properties
                .atoms()
                .raw()
                .select_indices(&compaction.live_atom_slots())
                .expect("draft atom properties match atom slots");
        }
        if bonds_changed {
            *properties.bonds_mut() = properties
                .bonds()
                .raw()
                .select_indices(&compaction.live_bond_slots())
                .expect("draft bond properties match bond slots");
        }
        if atoms_changed || bonds_changed {
            perception = Perception::default();
        } else if elements_changed {
            perception.cip = None;
        }
        let molecule = Molecule {
            graph,
            perception,
            properties,
        };
        (molecule, compaction)
    }
}

pub(super) fn validate_graph(editor: &MoleculeEditor) -> Result<(), GraphValidationError> {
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
