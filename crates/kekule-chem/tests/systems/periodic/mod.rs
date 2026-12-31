//! `structure::periodic`: molecules made whole, imaged around anchors, and
//! imaged onto a reference.

mod imaging;
mod reference;
mod whole;

use std::sync::Arc;

use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::structure::{Geometry, StructureSet};
use kekule_core::topology::Topology;

fn time_ordered(
    topology: impl Into<Arc<Topology>>,
    frames: impl IntoIterator<Item = Geometry>,
) -> StructureSet {
    StructureSet::from_geometries(topology, frames).unwrap()
}

fn topology(symbols: &[&str], bonds: &[(usize, usize)]) -> Arc<Topology> {
    let mut graph = kekule_core::topology::TopologyEditor::new();
    let atoms = symbols
        .iter()
        .map(|symbol| {
            graph
                .add_atom(Atom::new(Element::from_symbol(symbol).unwrap()))
                .unwrap()
        })
        .collect::<Vec<_>>();
    for &(source, target) in bonds {
        graph
            .add_bond(atoms[source], atoms[target], BondOrder::Single)
            .unwrap();
    }
    let (topology, _) = graph.finish().unwrap();
    Arc::new(topology)
}

fn linear_carbon_topology(atom_count: usize) -> Arc<Topology> {
    let symbols = vec!["C"; atom_count];
    let bonds = (1..atom_count)
        .map(|index| (index - 1, index))
        .collect::<Vec<_>>();
    topology(&symbols, &bonds)
}
