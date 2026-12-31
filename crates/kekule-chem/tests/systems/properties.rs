use kekule_core::diagnostics::Countable;
use kekule_core::diagnostics::{EditErrorKind, LengthMismatch};
use std::sync::Arc;

use kekule_core::properties::{PropertyColumn, PropertyKey, PropertyValue};
use kekule_core::structure::{Geometry, Positions, Structure, StructureSet};
use kekule_core::topology::AtomIndex;
use kekule_core::topology::{AtomSelection, Topology, TopologyEditor};

fn key() -> PropertyKey {
    PropertyKey::new("tag").unwrap()
}

fn molecule(smiles: &str) -> Topology {
    kekule_chem::smiles::read(smiles, &Default::default())
        .unwrap()
        .topology
}

/// One methane in a chain and residue of its own.
fn editor() -> TopologyEditor {
    let mut editor = TopologyEditor::new();
    let atom = editor
        .append(&molecule("C"))
        .unwrap()
        .atom(AtomIndex::new(0))
        .unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor.add_residue(chain, "UNL", None, None, None).unwrap();
    editor.set_atom_residue(atom, Some(residue)).unwrap();
    editor
}

#[test]
fn owner_sized_tables_reject_wrong_columns_and_extend_with_added_atoms() {
    let mut editor = editor();
    editor
        .properties_mut()
        .atoms_mut()
        .insert(key(), PropertyColumn::Int(vec![Some(11)]))
        .unwrap();
    assert!(matches!(
        editor
            .properties_mut()
            .atoms_mut()
            .insert(key(), PropertyColumn::Int(vec![Some(22), Some(33)]))
            .unwrap_err()
            .kind(),
        EditErrorKind::LengthMismatch(payload)
            if *payload == LengthMismatch::new(Countable::Value, 1, 2)
    ));
    editor.append(&molecule("C")).unwrap();
    let (topology, _) = editor.finish().unwrap();
    assert_eq!(
        topology.properties().atoms().get(&key()),
        Some(&PropertyColumn::Int(vec![Some(11), None]))
    );
}

#[test]
fn topology_only_domains_are_typed_and_stay_out_of_structures() {
    let (mut topology, _) = editor().finish().unwrap();
    topology
        .properties_mut()
        .chains_mut()
        .insert(key(), PropertyColumn::Int(vec![Some(2)]))
        .unwrap();
    topology
        .properties_mut()
        .residues_mut()
        .insert(key(), PropertyColumn::Int(vec![Some(3)]))
        .unwrap();
    let topology = Arc::new(topology);
    let properties = topology.properties();
    let chain = topology.chains().next().unwrap().index();
    let residue = topology.residues().next().unwrap().index();
    assert_eq!(
        properties.chains().value(&key(), chain).unwrap(),
        Some(PropertyValue::Int(2))
    );
    assert_eq!(
        properties.residues().value(&key(), residue).unwrap(),
        Some(PropertyValue::Int(3))
    );
    // Structure annotations have no hierarchy domains at all.
    let structure = Structure::new(Arc::clone(&topology), Positions::zeros(1)).unwrap();
    assert!(structure.properties().is_empty());
}

#[test]
fn structures_reject_mismatched_property_rows_transactionally() {
    let methane = Arc::new(editor().finish().unwrap().0);
    let ethane = Arc::new(molecule("C=C"));
    let mut source = Structure::new(Arc::clone(&ethane), Positions::zeros(2)).unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .insert(key(), PropertyColumn::Int(vec![Some(1), Some(2)]))
        .unwrap();
    let bound = source.properties().clone();

    let mut structure = Structure::new(Arc::clone(&methane), Positions::zeros(1)).unwrap();
    let original = structure.properties().clone();
    assert_eq!(
        crate::support::edit_result(structure.geometry_mut().set_properties(bound.clone())),
        Err(crate::support::dense_array_failure(
            EditErrorKind::LengthMismatch(LengthMismatch::new(Countable::Row, 1, 2))
        ))
    );
    assert_eq!(structure.properties(), &original);

    let member = Geometry::new(Positions::zeros(2));
    let mut set = StructureSet::from_geometries(Arc::clone(&ethane), [member]).unwrap();
    let mut replacement = set.get(0).unwrap().payload().clone();
    replacement.set_properties(bound.clone()).unwrap();
    set.replace(0, replacement).unwrap();
    assert_eq!(set.get(0).unwrap().properties(), &bound);
    let mut wrong = set.get(0).unwrap().payload().clone();
    assert!(wrong.set_properties(original).is_err());
    assert_eq!(set.get(0).unwrap().properties(), &bound);
}

#[test]
fn owner_topology_property_edits_keep_layout_without_touching_other_holders() {
    let topology = Arc::new(
        kekule_chem::smiles::read("CCO", &Default::default())
            .unwrap()
            .topology,
    );
    let selection = AtomSelection::all(Arc::clone(&topology));

    let mut structure = Structure::new(Arc::clone(&topology), Positions::zeros(3)).unwrap();
    structure
        .topology_properties_mut()
        .owner_mut()
        .insert(key(), PropertyValue::Int(1))
        .unwrap();
    // A shared topology is replaced by an edited snapshot of the same layout.
    assert!(!Arc::ptr_eq(&topology, &structure.shared_topology()));
    assert!(structure.topology().shares_layout(&topology));
    assert_eq!(
        structure.topology().properties().owner().get(&key()),
        Some(&PropertyValue::Int(1))
    );
    assert_eq!(topology.properties().owner().get(&key()), None);
    selection
        .ensure_compatible(&structure.shared_topology())
        .unwrap();
    // A uniquely owned snapshot is edited in place.
    let unique = Arc::as_ptr(&structure.shared_topology());
    structure
        .topology_properties_mut()
        .owner_mut()
        .insert(key(), PropertyValue::Int(2))
        .unwrap();
    assert_eq!(Arc::as_ptr(&structure.shared_topology()), unique);
    assert_eq!(
        structure.topology().properties().owner().get(&key()),
        Some(&PropertyValue::Int(2))
    );

    let set = || {
        StructureSet::from_geometries(Arc::clone(&topology), [Geometry::new(Positions::zeros(3))])
            .unwrap()
    };
    let (mut first, mut second) = (set(), set());
    first
        .topology_properties_mut()
        .owner_mut()
        .insert(key(), PropertyValue::Int(3))
        .unwrap();
    second
        .topology_properties_mut()
        .owner_mut()
        .insert(key(), PropertyValue::Int(4))
        .unwrap();

    assert!(first.topology().shares_layout(&topology));
    assert!(second.topology().shares_layout(&topology));
    assert_eq!(
        first.topology().properties().owner().get(&key()),
        Some(&PropertyValue::Int(3))
    );
    assert_eq!(
        second.topology().properties().owner().get(&key()),
        Some(&PropertyValue::Int(4))
    );
    assert_eq!(topology.properties().owner().get(&key()), None);
}

#[test]
fn generic_properties_do_not_affect_equality() {
    let mut topology = kekule_chem::smiles::read("C", &Default::default())
        .unwrap()
        .topology;
    let represented = topology.clone();

    let mut properties = topology.properties_mut();
    properties
        .owner_mut()
        .insert(
            PropertyKey::new("source").unwrap(),
            PropertyValue::String("generated".into()),
        )
        .unwrap();
    properties
        .atoms_mut()
        .set_value(
            PropertyKey::new("selected").unwrap(),
            AtomIndex::new(0),
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();

    assert_eq!(topology, represented);
    assert!(topology.shares_layout(&represented));
}
