//! Atom selections from substructure matches.
use std::sync::Arc;

use super::{QueryMatch, TopologyQueryMatch};
use crate::failure::TopologyMismatch;
use crate::topology::{
    AtomSelection, InstanceAtomId, MoleculeInstanceId, SelectionError, Topology,
};

impl AtomSelection {
    /// Unions molecule-local matches qualified with the supplied instance.
    /// The caller must match against that instance's molecule: `QueryMatch`
    /// carries local IDs, so target provenance cannot be checked here.
    /// Use [`Self::from_topology_query_matches`] for snapshot-checked matches.
    ///
    /// # Errors
    ///
    /// [`SelectionError::InvalidMoleculeInstanceId`] when `instance` is not in
    /// `topology`, or [`SelectionError::InvalidAtomId`] when a matched atom is not
    /// in that instance.
    pub fn from_query_matches(
        topology: impl Into<Arc<Topology>>,
        instance: MoleculeInstanceId,
        matches: &[QueryMatch],
    ) -> Result<Self, SelectionError> {
        let topology = &topology.into();
        topology
            .instance(instance)
            .ok_or(SelectionError::InvalidMoleculeInstanceId(instance))?;
        Self::from_atoms(
            Arc::clone(topology),
            matches.iter().flat_map(|query_match| {
                query_match
                    .atoms()
                    .iter()
                    .copied()
                    .map(move |atom| InstanceAtomId::new(instance, atom))
            }),
        )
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
