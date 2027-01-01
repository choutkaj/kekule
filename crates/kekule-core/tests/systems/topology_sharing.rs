use std::sync::Arc;

use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::properties::PropertyValue;
use kekule_core::structure::{Positions, Structure, StructureSet};
use kekule_core::topology::{AtomIndex, AtomSelection, Topology, TopologyEditor};

fn ethanol() -> Topology {
    let mut editor = TopologyEditor::new();
    let atoms = [Element::C, Element::C, Element::O]
        .map(|element| editor.add_atom(Atom::new(element)).unwrap());
    editor
        .add_bond(atoms[0], atoms[1], BondOrder::Single)
        .unwrap();
    editor
        .add_bond(atoms[1], atoms[2], BondOrder::Single)
        .unwrap();
    editor.finish().unwrap().0
}

#[test]
fn borrowed_topologies_are_taken_where_shared_ones_are() {
    let topology = ethanol();
    let positions = Positions::from_angstrom([Point3::new(0.0, 0.0, 0.0); 3]).unwrap();
    // `&topology` works as `Arc<Topology>` does, and keeps the layout.
    let structure = Structure::new(&topology, positions).unwrap();
    assert!(structure.topology().shares_layout(&topology));
    let all = AtomSelection::all(&topology);
    assert_eq!(all.len(), 3);
    assert!(all.topology().shares_layout(&topology));
    let set = StructureSet::new(&topology);
    assert_eq!(*set.topology(), topology);
    let shared: Arc<Topology> = (&topology).into();
    assert_eq!(*shared, topology);
}

#[test]
fn a_property_edit_of_a_clone_leaves_the_original_as_it_was() {
    let topology = ethanol();
    let mut labelled = topology.clone();
    labelled
        .properties_mut()
        .atoms_mut()
        .set_value(
            String::from("label"),
            AtomIndex::new(2),
            Some(PropertyValue::Int(7)),
        )
        .unwrap();
    assert!(topology.properties().is_empty());
    assert!(!labelled.properties().is_empty());
    // Equality ignores properties, and the clone keeps the layout.
    assert_eq!(labelled, topology);
    assert!(labelled.shares_layout(&topology));
    assert_eq!(labelled.molecule_count(), topology.molecule_count());
}
