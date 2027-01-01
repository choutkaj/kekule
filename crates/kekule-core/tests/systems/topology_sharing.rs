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

/// Ethanol and a lone oxygen: two molecules.
fn ethanol_and_oxygen() -> Topology {
    let mut editor = ethanol().edit();
    editor.add_atom(Atom::new(Element::O)).unwrap();
    editor.finish().unwrap().0
}

#[test]
fn conditions_select_atoms_and_the_entities_that_hold_them() {
    let topology = ethanol_and_oxygen();
    let oxygens = topology.select_atoms(|_, atom| atom.element() == Element::O);
    assert_eq!(
        oxygens.iter().collect::<Vec<_>>(),
        [AtomIndex::new(2), AtomIndex::new(3)]
    );
    assert!(oxygens.topology().shares_layout(&topology));
    // Iterating a selection by reference yields its atoms in order.
    let mut seen = Vec::new();
    for atom in &oxygens {
        seen.push(atom);
    }
    assert_eq!(seen, oxygens.indices());
    assert_eq!(
        oxygens
            .molecules()
            .map(|molecule| molecule.index())
            .collect::<Vec<_>>(),
        [0, 1]
    );
    let small = topology.select_molecules(|molecule| molecule.atom_count() == 1);
    assert_eq!(small.indices(), [AtomIndex::new(3)]);
    // Without a hierarchy there are no residues or chains to select.
    assert!(topology.select_residues(|_| true).is_empty());
    assert!(topology.select_chains(|_| true).is_empty());
    assert_eq!(oxygens.residues().count(), 0);
}

#[test]
fn a_selection_follows_an_edit_of_its_topology() {
    let topology = ethanol_and_oxygen();
    let selected = topology.select_atoms(|atom, _| atom.index() >= 1);
    // Remove the first carbon: the others move down by one.
    let mut editor = topology.edit();
    editor.remove_atom(AtomIndex::new(0)).unwrap();
    let (edited, map) = editor.finish().unwrap();
    let carried = selected.remap(&map, &edited).unwrap();
    assert!(carried.topology().shares_layout(&edited));
    assert_eq!(
        carried.indices(),
        [AtomIndex::new(0), AtomIndex::new(1), AtomIndex::new(2)]
    );
    // The map must start from the selection's topology.
    assert!(carried.remap(&map, &edited).is_err());
}
