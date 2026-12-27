//! Topology publication: consuming builders and editors, and subset errors.

use kekule::diagnostics::TopologyMismatch;
use std::error::Error;

use kekule::molecule::{Atom, Element, Molecule, MoleculeEditor, MoleculePublicationError};
use kekule::properties::{PropertyKey, PropertyValue};
use kekule::topology::TopologySubsetError;
use kekule::topology::{SelectionError, Topology};

fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}

fn oxygen() -> Molecule {
    let mut editor = MoleculeEditor::new();
    editor.add_atom(atom("O")).unwrap();
    editor.finish().unwrap()
}

#[test]
fn consuming_publication_moves_unique_source_definitions_and_modified_drafts() {
    let molecule = oxygen();
    let local = molecule.atom_ids().next().unwrap();
    let source = Topology::from_molecule(molecule.clone()).unwrap();
    let original_pointer = source
        .instances()
        .next()
        .unwrap()
        .molecule()
        .atom(local)
        .unwrap() as *const Atom;
    let mut editor = source.into_editor();
    editor.add_atom(atom("C")).unwrap();
    let result = editor.finish().unwrap();
    assert_eq!(
        result
            .instances()
            .next()
            .unwrap()
            .molecule()
            .atom(local)
            .unwrap() as *const Atom,
        original_pointer
    );

    let mut editor = result.to_editor();
    let handle = editor.atom_ids().next().unwrap();
    editor.replace_atom(handle, atom("N")).unwrap();
    let draft_pointer = editor.atom(handle).unwrap() as *const Atom;
    editor.validate().unwrap();
    assert_eq!(editor.atom(handle).unwrap() as *const Atom, draft_pointer);
    let edited = editor.finish().unwrap();
    assert_eq!(
        edited
            .instances()
            .next()
            .unwrap()
            .molecule()
            .atom(local)
            .unwrap() as *const Atom,
        draft_pointer
    );
    assert_eq!(
        result
            .instances()
            .next()
            .unwrap()
            .molecule()
            .atom(local)
            .unwrap()
            .element(),
        Element::from_symbol("O").unwrap()
    );
}

#[test]
fn consuming_publication_moves_added_molecules_and_preserves_owner_annotations() {
    let mut editor = Topology::from_molecule(oxygen().clone())
        .unwrap()
        .into_editor();
    editor.clear();
    editor.add_molecule(oxygen().clone()).unwrap();
    let atom = editor.atom_ids().next().unwrap();
    let pointer = editor.atom(atom).unwrap() as *const Atom;
    let key = PropertyKey::new("label").unwrap();
    editor
        .properties_mut()
        .owner_mut()
        .insert(key.clone(), PropertyValue::String("draft".into()))
        .unwrap();
    let topology = editor.finish().unwrap();
    assert_eq!(
        topology.atoms().next().unwrap().atom() as *const Atom,
        pointer
    );
    assert_eq!(
        topology.properties().owner().get(&key),
        Some(&PropertyValue::String("draft".into()))
    );
}

#[test]
fn topology_subset_errors_expose_wrapped_causes() {
    // A selection error is shown as it is, without an outer sentence.
    let error = TopologySubsetError::Selection(SelectionError::TopologyMismatch(
        TopologyMismatch::Selection,
    ));
    assert_eq!(
        error.to_string(),
        SelectionError::TopologyMismatch(TopologyMismatch::Selection).to_string()
    );
    assert!(error.source().is_none());
    let error = TopologySubsetError::Publication(MoleculePublicationError::EmptyGraph);
    assert!(error.source().unwrap().is::<MoleculePublicationError>());
    assert!(TopologySubsetError::EmptySelection.source().is_none());
}

#[test]
fn per_definition_values_expand_to_every_atom_in_dense_order() {
    // Water, sodium, water again: two definitions, three instances.
    let molecule = |text| kekule::smiles::to_molecules(text).unwrap().remove(0);
    let mut builder = kekule::topology::TopologyBuilder::new();
    let water = builder
        .add_molecule_definition(molecule("[H]O[H]"))
        .unwrap();
    let sodium = builder.add_molecule_definition(molecule("[Na+]")).unwrap();
    for definition in [water, sodium, water] {
        builder.add_instance(definition).unwrap();
    }
    let topology = builder.build().unwrap();
    assert_eq!(topology.definition_count(), 2);
    let values = [vec![1, 2, 3], vec![4]];
    assert_eq!(
        topology.expand_definition_values(&values).unwrap(),
        [1, 2, 3, 4, 1, 2, 3]
    );

    let short = [vec![1, 2], vec![4]];
    let error = topology.expand_definition_values(&short).unwrap_err();
    assert_eq!(error.to_string(), "There are 2 values instead of 3.");
    let missing = [vec![1, 2, 3]];
    let error = topology.expand_definition_values(&missing).unwrap_err();
    assert_eq!(
        error.to_string(),
        "There is 1 molecule definition instead of 2."
    );
}
