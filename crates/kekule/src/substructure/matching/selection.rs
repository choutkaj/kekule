//! Atom selections from substructure matches.
use std::sync::Arc;

use super::{QueryMatch, TopologyQueryMatch};
use crate::failure::TopologyMismatch;
use crate::topology::{AtomSelection, SelectionError, Topology};

impl AtomSelection {
    /// Unions the atoms of matches found in one molecule of `topology`,
    /// with [`PreparedTarget`](super::PreparedTarget) on its
    /// [`to_topology`](crate::topology::Molecule::to_topology) copy, whose
    /// atom `k` is the molecule's atom `k`.
    ///
    /// # Errors
    ///
    /// [`SelectionError::InvalidMolecule`] when `molecule` is not in
    /// `topology`, or [`SelectionError::InvalidAtom`] when a matched atom
    /// is not in that molecule.
    pub fn from_query_matches(
        topology: impl Into<Arc<Topology>>,
        molecule: usize,
        matches: &[QueryMatch],
    ) -> Result<Self, SelectionError> {
        let topology = topology.into();
        let atoms = {
            let held = topology
                .molecule(molecule)
                .ok_or(SelectionError::InvalidMolecule(molecule))?;
            let local = held.atoms();
            matches
                .iter()
                .flat_map(|query_match| query_match.atoms().iter().copied())
                .map(|atom| {
                    local
                        .get(atom.index())
                        .copied()
                        .ok_or(SelectionError::InvalidAtom(atom))
                })
                .collect::<Result<Vec<_>, _>>()?
        };
        Self::from_atoms(topology, atoms)
    }

    /// Unions all atoms in topology query matches after validating every
    /// match's exact snapshot. An empty match list produces a bound empty set.
    /// Query ordering, tags, and individual match boundaries are intentionally
    /// discarded; retain the original matches when those associations matter.
    ///
    /// # Errors
    ///
    /// [`SelectionError::TopologyMismatch`] when a match was made against a
    /// topology that does not share this layout.
    pub fn from_topology_query_matches(
        topology: impl Into<Arc<Topology>>,
        matches: &[TopologyQueryMatch],
    ) -> Result<Self, SelectionError> {
        let topology = &topology.into();
        for matched in matches {
            if !topology.shares_layout(matched.topology()) {
                return Err(SelectionError::TopologyMismatch(
                    TopologyMismatch::Selection,
                ));
            }
        }
        Self::from_atoms(
            Arc::clone(topology),
            matches
                .iter()
                .flat_map(|matched| matched.atoms().iter().copied()),
        )
    }
}
