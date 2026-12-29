use kekule::diagnostics::Countable;
use kekule::diagnostics::LengthMismatch;
use std::sync::Arc;

use kekule::molecule::Molecule;
use kekule::topology::AtomIndex;
use kekule::properties::{PropertyColumn, PropertyError, PropertyKey, PropertyValue};
use kekule::structure::{Geometry, Positions, Structure, StructureError, StructureSet};
use kekule::topology::{
    edit::{TopologyEditError, TopologyEditor},
    AtomSelection, AtomSiteMetadata, Topology,
};

fn key() -> PropertyKey {
    PropertyKey::new("tag").unwrap()
}

fn molecule(smiles: &str) -> Molecule {
    kekule::smiles::to_molecules(smiles).unwrap().pop().unwrap()
}

/// One methane in a chain and residue of its own.
fn editor() -> TopologyEditor {
    let mut editor = TopologyEditor::new();
    let atom = editor.add_molecule(molecule("C")).unwrap().atoms()[&AtomIndex::new(0)];
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor.add_residue(chain, "UNL", None, None, None).unwrap();
    editor
        .add_atom_site(residue, atom, AtomSiteMetadata::default())
        .unwrap();
    editor
}

#[test]
fn owner_sized_tables_reject_wrong_columns_and_extend_with_instances() {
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
            .insert(key(), PropertyColumn::Int(vec![Some(22), Some(33)])),
        Err(TopologyEditError::Property(error)) if matches!(*error, PropertyError::LengthMismatch(payload) if payload == LengthMismatch::new(Countable::Value, 1, 2))
    ));
    editor.add_molecule(molecule("C")).unwrap();
    let topology = editor.finish().unwrap();
    assert_eq!(
        topology.properties().atoms().get(&key()),
        Some(&PropertyColumn::Int(vec![Some(11), None]))
    );
}

#[test]
fn topology_only_domains_are_typed_and_stay_out_of_structures() {
    let mut topology = editor().finish().unwrap();
    topology
        .properties_mut()
        .molecule_instances_mut()
        .insert(key(), PropertyColumn::Int(vec![Some(1)]))
        .unwrap();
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
    topology
        .properties_mut()
        .atom_sites_mut()
        .insert(key(), PropertyColumn::Int(vec![Some(4)]))
        .unwrap();
    let topology = Arc::new(topology);
    let properties = topology.properties();
    let instance = topology.instances().next().unwrap().id();
    let chain = topology.chains().next().unwrap().id();
    let residue = topology.residues().next().unwrap().id();
    let site = topology.atom_sites().next().unwrap().id();
    assert_eq!(
        properties
            .molecule_instances()
            .value(&key(), instance)
            .unwrap(),
        Some(PropertyValue::Int(1))
    );
    assert_eq!(
        properties.chains().value(&key(), chain).unwrap(),
        Some(PropertyValue::Int(2))
    );
    assert_eq!(
        properties.residues().value(&key(), residue).unwrap(),
        Some(PropertyValue::Int(3))
    );
    assert_eq!(
        properties.atom_sites().value(&key(), site).unwrap(),
        Some(PropertyValue::Int(4))
    );
    // Structure annotations have no hierarchy domains at all.
    let structure = Structure::new(Arc::clone(&topology), Positions::zeros(1)).unwrap();
    assert!(structure.properties().is_empty());
}

#[test]
fn structures_reject_mismatched_property_rows_transactionally() {
    let methane = Arc::new(editor().finish().unwrap());
    let ethane = Arc::new(Topology::from_molecule(molecule("C=C")).unwrap());
    let mut source = Structure::new(Arc::clone(&ethane), Positions::zeros(2)).unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .insert(key(), PropertyColumn::Int(vec![Some(1), Some(2)]))
        .unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .bonds_mut()
        .insert(key(), PropertyColumn::Int(vec![Some(3)]))
        .unwrap();
    let bound = source.properties().clone();

    let mut structure = Structure::new(Arc::clone(&methane), Positions::zeros(1)).unwrap();
    let original = structure.properties().clone();
    assert_eq!(
        structure.geometry_mut().set_properties(bound.clone()),
        Err(StructureError::Positions(Box::new(
            kekule::structure::DenseArrayError::CountMismatch(LengthMismatch::new(
                Countable::Row,
                1,
                2
            ))
        )))
    );
    assert_eq!(structure.properties(), &original);

    // A detached geometry has no bond rows yet.
    let mut member = Geometry::new(Positions::zeros(2));
    let detached = member.properties().clone();
    assert_eq!(
        member.set_properties(bound.clone()),
        Err(StructureError::BondCountMismatch(LengthMismatch::new(
            Countable::Row,
            0,
            1
        )))
    );
    assert_eq!(member.properties(), &detached);

    let mut set = StructureSet::from_geometries(Arc::clone(&ethane), [member]).unwrap();
    assert_eq!(set.get(0).unwrap().properties().bonds().len(), 1);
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
    let topology = kekule::smiles::to_topology("CCO").unwrap();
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
fn generic_properties_neither_invalidate_perception_nor_affect_equality() {
    let mut topology = kekule::smiles::to_topology("C").unwrap();
    topology.perceive().unwrap();
    let perceived = topology.perception().clone();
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

    assert_eq!(topology.perception(), &perceived);
    assert_eq!(topology, represented);
    assert!(topology.shares_layout(&represented));
    topology.clear_perception();
    assert_eq!(topology, represented);
}
