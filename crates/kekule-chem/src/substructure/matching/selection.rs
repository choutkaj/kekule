//! Atom selections from substructure matches.
use std::sync::Arc;

use super::QueryMatch;
use kekule_core::diagnostics::{EditError, TopologyMismatch};
use kekule_core::topology::{AtomSelection, Topology};

/// The atoms of all `matches`, which were found in `topology`. No matches
/// give an empty selection. Keep the matches when their order, tags
/// or boundaries matter.
///
/// # Errors
///
/// [`EditErrorKind::TopologyMismatch`](kekule_core::diagnostics::EditErrorKind::TopologyMismatch)
/// when a match was found in a topology that does not share this layout.
pub fn selection_of_matches(
    topology: impl Into<Arc<Topology>>,
    matches: &[QueryMatch],
) -> Result<AtomSelection, EditError> {
    let topology = topology.into();
    if (matches.iter()).any(|matched| matched.layout != topology.layout_id()) {
        return Err(EditError::topology_mismatch(TopologyMismatch::Selection));
    }
    let atoms = matches
        .iter()
        .flat_map(|matched| matched.atoms().iter().copied());
    AtomSelection::from_atoms(topology, atoms)
}
