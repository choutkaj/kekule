//! Universal Force Field typing, parameters, and the lowered
//! molecular-mechanics system.

mod mm;
mod parameters;
mod typing;

use kekule::topology::{Topology, TopologyEditor};

/// Every topology of `parts`, one after another, in one topology.
fn combined_all(parts: impl IntoIterator<Item = impl std::borrow::Borrow<Topology>>) -> Topology {
    let mut editor = TopologyEditor::new();
    for part in parts {
        editor.append(part.borrow()).unwrap();
    }
    editor.finish().unwrap().0
}
