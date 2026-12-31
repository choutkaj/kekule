//! Frames and sets for the streaming accumulator tests.

use std::sync::Arc;

use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::structure::{Geometry, StructureSet};
use kekule_core::topology::Topology;

/// A frame a test streams: a geometry, with its time and MD step.
pub(crate) type Frame = Geometry;

/// The set of `frames`, in the order given.
pub(crate) fn time_ordered(
    topology: impl Into<Arc<Topology>>,
    frames: impl IntoIterator<Item = Frame>,
) -> StructureSet {
    StructureSet::from_geometries(topology, frames).unwrap()
}

/// A chain of `atom_count` singly bonded carbons.
pub(crate) fn linear_carbon_topology(atom_count: usize) -> Arc<Topology> {
    let mut graph = kekule_core::topology::TopologyEditor::new();
    let atoms = (0..atom_count)
        .map(|_| {
            graph
                .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
                .unwrap()
        })
        .collect::<Vec<_>>();
    for pair in atoms.windows(2) {
        graph.add_bond(pair[0], pair[1], BondOrder::Single).unwrap();
    }
    let (topology, _) = graph.finish().unwrap();
    Arc::new(topology)
}
