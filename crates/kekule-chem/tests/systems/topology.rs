//! Topology publication: consuming editors, subset errors, and per-class
//! values.

use std::error::Error;

use kekule_core::diagnostics::{EditErrorKind, TopologyMismatch};
use kekule_core::molecule::{Atom, Element};
use kekule_core::properties::PropertyValue;
use kekule_core::topology::{AtomIndex, AtomSelection, Topology, TopologyEditor};

fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}

fn oxygen() -> Topology {
    let mut editor = TopologyEditor::new();
    editor.add_atom(atom("O")).unwrap();
    editor.finish().unwrap().0
}

#[test]
fn consuming_publication_keeps_sources_and_edits_leave_the_original_unchanged() {
    let source = oxygen();
    let oxygen_atom = AtomIndex::new(0);
    let mut editor = source.clone().into_editor();
    let carbon = editor.add_atom(atom("C")).unwrap();
    let (result, map) = editor.finish().unwrap();
    assert_eq!(map.atom(oxygen_atom), Some(oxygen_atom));
    assert_eq!(map.atom(carbon), Some(AtomIndex::new(1)));
    assert_eq!(result.atom(oxygen_atom), source.atom(oxygen_atom));

    let mut editor = result.edit();
    editor.replace_atom(oxygen_atom, atom("N")).unwrap();
    editor.validate().unwrap();
    let (edited, _) = editor.finish().unwrap();
    assert_eq!(
        edited.atom(oxygen_atom).unwrap().element(),
        Element::from_symbol("N").unwrap()
    );
    assert_eq!(
        result.atom(oxygen_atom).unwrap().element(),
        Element::from_symbol("O").unwrap()
    );
}

#[test]
fn cleared_editors_publish_added_atoms_and_preserve_owner_annotations() {
    let mut editor = oxygen().into_editor();
    editor.clear();
    let map = editor.append(&oxygen()).unwrap();
    let added = map.atom(AtomIndex::new(0)).unwrap();
    let key = String::from("label");
    editor
        .properties_mut()
        .owner_mut()
        .insert(key.clone(), PropertyValue::String("draft".into()))
        .unwrap();
    let (topology, map) = editor.finish().unwrap();
    assert_eq!(topology.atom_count(), 1);
    assert_eq!(map.atom(added), Some(AtomIndex::new(0)));
    assert_eq!(
        topology.atom(AtomIndex::new(0)).unwrap().element(),
        Element::from_symbol("O").unwrap()
    );
    assert_eq!(
        topology.properties().owner().get(&key),
        Some(&PropertyValue::String("draft".into()))
    );
}

#[test]
fn topology_subset_errors_expose_wrapped_causes() {
    // A selection of another layout is shown as the mismatch, without an
    // outer sentence.
    let topology = oxygen();
    let other = AtomSelection::all(oxygen());
    let error = topology.subset(&other).unwrap_err();
    assert_eq!(
        error.kind(),
        &EditErrorKind::TopologyMismatch(TopologyMismatch::Selection)
    );
    assert_eq!(error.to_string(), TopologyMismatch::Selection.to_string());
    assert!(error.source().is_none());

    // An empty selection is a valid, empty subset.
    let (empty, map) = topology
        .subset(&AtomSelection::empty(topology.clone()))
        .unwrap();
    assert_eq!(empty.atom_count(), 0);
    assert_eq!(map.atom(AtomIndex::new(0)), None);
}

#[test]
fn per_class_values_expand_to_every_atom_in_atom_order() {
    // Water, sodium, water again: two unique molecules, three molecules.
    let topology = kekule_chem::smiles::read("[H]O[H].[Na+].[H]O[H]").unwrap();
    let unique = topology.unique_molecules();
    assert_eq!(unique.len(), 2);
    let values = [vec![1, 2, 3], vec![4]];
    assert_eq!(
        unique.expand_atom_values(&topology, &values).unwrap(),
        [1, 2, 3, 4, 1, 2, 3]
    );

    let short = [vec![1, 2], vec![4]];
    let error = unique.expand_atom_values(&topology, &short).unwrap_err();
    assert_eq!(error.to_string(), "There are 2 values instead of 3.");
    let missing = [vec![1, 2, 3]];
    let error = unique.expand_atom_values(&topology, &missing).unwrap_err();
    assert_eq!(error.to_string(), "There is 1 molecule instead of 2.");
}

#[test]
fn water_is_classified_as_water_however_its_hydrogens_are_written() {
    use kekule_core::topology::MoleculeClass;

    for smiles in ["O", "[OH2]", "[H]O[H]", "[2H]O[2H]"] {
        let topology = kekule_chem::smiles::read(smiles).unwrap();
        assert_eq!(
            topology.molecule(0).unwrap().class(),
            MoleculeClass::Water,
            "{smiles}"
        );
    }
    // Neither a hydroxide nor an oxygen that carries something else is water.
    for smiles in ["[OH-]", "[O]", "CO", "OO"] {
        let topology = kekule_chem::smiles::read(smiles).unwrap();
        assert_ne!(
            topology.molecule(0).unwrap().class(),
            MoleculeClass::Water,
            "{smiles}"
        );
    }
    // In a mixture each component is classed on its own.
    let mixture = kekule_chem::smiles::read("CC(=O)Oc1ccccc1C(=O)O.O.[Na+]").unwrap();
    assert_eq!(
        mixture.molecules().map(|m| m.class()).collect::<Vec<_>>(),
        [
            MoleculeClass::SmallMolecule,
            MoleculeClass::Water,
            MoleculeClass::Ion
        ]
    );
}
