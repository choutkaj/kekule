//! SMIRNOFF force-field loading, parameter assignment, charges, and the
//! lowered molecular-mechanics system.

mod charges;
mod composition;
mod contracts;
mod failures;
mod mm;
mod models;
mod offxml_loading;
mod solvent;

use kekule::topology::{Topology, TopologyEditor};

/// The molecules of `parts`, one after another, in one topology.
fn combined(parts: &[&Topology]) -> Topology {
    let mut editor = TopologyEditor::new();
    for part in parts {
        editor.append(part).unwrap();
    }
    editor.finish().unwrap().0
}

/// Every topology of `parts`, one after another, in one topology.
fn combined_all(parts: impl IntoIterator<Item = impl std::borrow::Borrow<Topology>>) -> Topology {
    let mut editor = TopologyEditor::new();
    for part in parts {
        editor.append(part.borrow()).unwrap();
    }
    editor.finish().unwrap().0
}
