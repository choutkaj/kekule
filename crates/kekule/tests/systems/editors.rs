use crate::support::hierarchy_record;
use kekule::math::Point3;
use kekule::molecule::{Atom, BondOrder, Element, Molecule, MoleculeEditor, MoleculeError};
use kekule::properties::{PropertyColumn, PropertyKey, PropertyValue};
use kekule::stereo::{
    StereoElement, StereoElementId, StereoElementKind, StereoGroup, StereoGroupId, StereoGroupKind,
    TetrahedralOrientation,
};
use kekule::structure::{Positions, Structure, StructureEditor, StructureError};
use kekule::topology::{
    edit::{EditAtomId, EditBondId, TopologyEditError, TopologyEditor},
    AtomSiteMetadata, MoleculeClass, MoleculeInstanceId, Topology,
};
use kekule::units::{Length, ANGSTROM, NANOMETER};
use std::num::NonZeroU16;
use std::sync::Arc;

fn molecule(text: &str) -> Molecule {
    kekule::smiles::to_molecules(text).unwrap().pop().unwrap()
}
fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}
/// An atom whose hydrogen count is fixed at zero, so publication needs no
/// perception.
fn bare_atom(atomic_number: u8) -> Atom {
    Atom::new(Element::from_atomic_number(atomic_number).unwrap())
        .with_hydrogens(kekule::molecule::ImplicitHydrogens::Fixed(0))
}
fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}
fn positions(xs: &[f64]) -> Positions {
    Positions::from_angstrom(
        xs.iter()
            .map(|&x| Point3::new(x, 0.0, 0.0))
            .collect::<Vec<_>>(),
    )
    .unwrap()
}
fn structure(text: &str) -> Structure {
    let topology = Topology::from_molecules(kekule::smiles::to_molecules(text).unwrap()).unwrap();
    let xs = (0..topology.atom_count())
        .map(|i| i as f64)
        .collect::<Vec<_>>();
    Structure::new(topology, positions(&xs)).unwrap()
}

fn has_bond(structure: &Structure, a: usize, b: usize) -> bool {
    let a = structure.topology().atom_ids()[a];
    let b = structure.topology().atom_ids()[b];
    structure.topology().bonds().any(|bond| {
        let [left, right] = bond.atoms().map(|atom| atom.id());
        (left, right) == (a, b) || (left, right) == (b, a)
    })
}

#[test]
fn split_then_merge_preserves_handles_geometry_and_hierarchy() {
    let molecule = molecule("CCC");
    let mut editor = TopologyEditor::new();
    let instance = editor.add_molecule(molecule).unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor
        .add_residue(chain, "UNL", Some(1), None, None)
        .unwrap();
    for &atom in instance.atoms().values() {
        editor
            .add_atom_site(residue, atom, AtomSiteMetadata::default())
            .unwrap();
    }
    let source = Structure::new(editor.finish().unwrap(), positions(&[1.0, 2.0, 3.0])).unwrap();
    let mut editor = source.to_editor();
    let handles = source
        .topology()
        .atom_ids()
        .iter()
        .map(|&id| editor.topology().atom_handle(id).unwrap())
        .collect::<Vec<_>>();
    let removed = editor
        .topology()
        .bond_handle(source.topology().bond_ids()[0])
        .unwrap();
    editor.delete_bond(removed).unwrap();
    editor.validate().unwrap();
    let split = editor.clone().finish().unwrap();
    assert_eq!(split.topology().instance_count(), 2);
    assert_eq!(split.topology().chains().len(), 1);
    assert_eq!(split.topology().residues().len(), 1);
    assert_eq!(split.topology().atom_sites().len(), 3);
    assert_eq!(split.positions(), source.positions());
    for before in source.topology().atom_sites() {
        let after = split.topology().atom_site(before.id()).unwrap();
        assert_eq!(
            source.position(before.atom().id()).unwrap(),
            split.position(after.atom().id()).unwrap()
        );
    }
    editor
        .add_bond(handles[0], handles[2], BondOrder::Single)
        .unwrap();
    let merged = editor.finish().unwrap();
    assert_eq!(merged.topology().instance_count(), 1);
    assert!(!has_bond(&merged, 0, 1));
    assert_eq!(merged.topology().bond_count(), 2);
    assert_eq!(merged.positions(), source.positions());
    assert_eq!(source.topology().bond_count(), 2);
}

#[test]
fn merging_fragments_of_two_split_occurrences_keeps_their_annotations() {
    // Two H2 occurrences with per-atom and per-bond definition annotations.
    let tagged = |first: i64| {
        let mut h2 = molecule("[H][H]");
        let atoms = h2.atom_ids().collect::<Vec<_>>();
        for (offset, &atom) in atoms.iter().enumerate() {
            h2.properties_mut()
                .atoms_mut()
                .set_value(
                    key("tag"),
                    atom,
                    Some(PropertyValue::Int(first + offset as i64)),
                )
                .unwrap();
        }
        let bond = h2.bond_ids().next().unwrap();
        h2.properties_mut()
            .bonds_mut()
            .set_value(key("bond_tag"), bond, Some(PropertyValue::Int(first)))
            .unwrap();
        h2
    };
    let source = Arc::new(Topology::from_molecules([tagged(1), tagged(3)]).unwrap());
    let mut editor = source.to_editor();
    let handles = source
        .atom_ids()
        .iter()
        .map(|&id| editor.atom_handle(id).unwrap())
        .collect::<Vec<_>>();
    // Split both occurrences, then join one fragment of each (H-H + H-H -> H + H-H + H).
    for &bond in source.bond_ids() {
        editor
            .delete_bond(editor.bond_handle(bond).unwrap())
            .unwrap();
    }
    editor
        .add_bond(handles[1], handles[2], BondOrder::Single)
        .unwrap();
    let edited = editor.finish().unwrap();

    let mut occurrences = edited
        .instances()
        .map(|instance| {
            let molecule = instance.molecule();
            let mut tags = molecule
                .atom_ids()
                .map(|atom| {
                    molecule
                        .properties()
                        .atoms()
                        .value(&key("tag"), atom)
                        .unwrap()
                })
                .collect::<Vec<_>>();
            tags.sort_by_key(|tag| format!("{tag:?}"));
            let bond_tags = molecule
                .bond_ids()
                .map(|bond| {
                    molecule
                        .properties()
                        .bonds()
                        .value(&key("bond_tag"), bond)
                        .unwrap()
                })
                .collect::<Vec<_>>();
            (tags, bond_tags)
        })
        .collect::<Vec<_>>();
    occurrences.sort_by_key(|o| format!("{o:?}"));
    let int = |value| Some(PropertyValue::Int(value));
    assert_eq!(
        occurrences,
        vec![
            (vec![int(1)], vec![]),
            (vec![int(2), int(3)], vec![None]),
            (vec![int(4)], vec![]),
        ]
    );
    assert_eq!(edited.bond_count(), 1);
}

#[test]
fn cross_instance_bond_merges_but_preserves_distinct_chains() {
    let molecule = molecule("C");
    let mut editor = TopologyEditor::new();
    for label in ["A", "B"] {
        let instance = editor.add_molecule(molecule.clone()).unwrap();
        let chain = editor.add_chain(label, None).unwrap();
        let residue = editor.add_residue(chain, "UNL", None, None, None).unwrap();
        editor
            .add_atom_site(
                residue,
                instance.atoms()[&molecule.atom_ids().next().unwrap()],
                AtomSiteMetadata::default(),
            )
            .unwrap();
    }
    let mut topology = editor.finish().unwrap();
    topology
        .properties_mut()
        .molecule_instances_mut()
        .insert(key("instance"), PropertyColumn::Int(vec![Some(1), Some(2)]))
        .unwrap();
    let source = Structure::new(topology, positions(&[2.0, 6.0])).unwrap();
    let mut editor = source.to_editor();
    let handles = editor.topology().atom_ids().collect::<Vec<_>>();
    editor
        .add_bond(handles[0], handles[1], BondOrder::Single)
        .unwrap();
    let result = editor.finish().unwrap();
    assert_eq!(result.topology().instance_count(), 1);
    assert_eq!(result.topology().bond_count(), 1);
    assert_eq!(result.topology().chains().len(), 2);
    assert_eq!(result.topology().residues().len(), 2);
    assert!(!result
        .topology()
        .properties()
        .molecule_instances()
        .has_data());
    assert_eq!(result.positions(), source.positions());
    assert!(has_bond(&result, 0, 1));
    for before in source.topology().atom_sites() {
        let after = result.topology().atom_site(before.id()).unwrap();
        assert_eq!(
            source.position(before.atom().id()).unwrap(),
            result.position(after.atom().id()).unwrap()
        );
        assert_eq!(
            after.atom().id().instance(),
            result.topology().atom_ids()[0].instance()
        );
    }
}

#[test]
fn editing_one_reused_occurrence_preserves_others_and_their_perception() {
    let mut water = molecule("O");
    water.perceive().unwrap();
    let topology = Arc::new(
        Topology::from_molecules(std::iter::repeat_n(Arc::new(water.clone()), 3)).unwrap(),
    );
    let source_atoms = topology.atom_ids().to_vec();
    let mut editor = topology.to_editor();
    let changed = editor.atom_handle(source_atoms[1]).unwrap();
    editor.replace_atom(changed, atom("N")).unwrap();
    let result = editor.finish().unwrap();
    assert_eq!(result.definition_count(), 2);
    let untouched = [result.atom_ids()[0], result.atom_ids()[2]];
    assert_eq!(
        result
            .instance(untouched[0].instance())
            .unwrap()
            .definition_id(),
        result
            .instance(untouched[1].instance())
            .unwrap()
            .definition_id()
    );
    for atom in untouched {
        assert_eq!(result.atom(atom).unwrap().element().symbol(), "O");
        assert_eq!(
            result
                .instance(atom.instance())
                .unwrap()
                .molecule()
                .perception(),
            water.perception()
        );
    }
    let changed = result.atom_ids()[1];
    assert_eq!(result.atom(changed).unwrap().element().symbol(), "N");
    assert_ne!(
        result.instance(changed.instance()).unwrap().class(),
        MoleculeClass::Water
    );
    assert_eq!(topology.definition_count(), 1);
    assert_eq!(
        topology.atom(source_atoms[1]).unwrap().element().symbol(),
        "O"
    );
}

#[test]
fn no_op_and_geometry_only_keep_exact_source_topology() {
    let mut source = structure("CO");
    source.perceive().unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(key("label"), PropertyValue::Int(9))
        .unwrap();
    let topology = source.shared_topology();
    let no_op = source.to_editor().finish().unwrap();
    assert_eq!(no_op, source);
    assert!(Arc::ptr_eq(&no_op.shared_topology(), &topology));
    let mut editor = source.to_editor();
    let id = editor.topology().atom_ids().next().unwrap();
    editor
        .replace_atom(id, editor.topology().atom(id).unwrap().clone())
        .unwrap();
    editor.set_position(id, Point3::new(3.0, 0.0, 0.0)).unwrap();
    let result = editor.finish().unwrap();
    assert!(Arc::ptr_eq(&result.shared_topology(), &topology));
    assert_eq!(
        result.properties().owner().get(&key("label")),
        source.properties().owner().get(&key("label"))
    );
    assert_eq!(
        result.position(source.topology().atom_ids()[0]).unwrap().x,
        3.0
    );
    assert_ne!(result.positions(), source.positions());
}

#[test]
fn deletion_prunes_hierarchy_and_projects_properties_and_coordinates() {
    let mut editor = TopologyEditor::new();
    let molecule = molecule("C");
    for label in ["A", "B"] {
        let instance = editor.add_molecule(molecule.clone()).unwrap();
        let chain = editor.add_chain(label, None).unwrap();
        let residue = editor.add_residue(chain, "UNL", None, None, None).unwrap();
        editor
            .add_atom_site(
                residue,
                instance.atoms()[&molecule.atom_ids().next().unwrap()],
                AtomSiteMetadata::default(),
            )
            .unwrap();
    }
    editor
        .properties_mut()
        .atoms_mut()
        .insert(key("static"), PropertyColumn::Int(vec![Some(1), Some(2)]))
        .unwrap();
    let mut source = Structure::new(editor.finish().unwrap(), positions(&[4.0, 9.0])).unwrap();
    let source_atoms = source.topology().atom_ids().to_vec();
    let row = source.topology().atom_index(source_atoms[1]).unwrap();
    source.geometry_mut().set_occupancy(row, Some(0.7)).unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(key("energy"), PropertyValue::Int(10))
        .unwrap();
    let mut editor = source.to_editor();
    let removed = editor.topology().atom_handle(source_atoms[0]).unwrap();
    editor.delete_atom(removed).unwrap();
    assert!(editor.position(removed).is_none());
    editor
        .add_atom(
            atom("O"),
            (Point3::new(5.0, 0.0, 0.0)).scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .insert(key("live"), PropertyColumn::Int(vec![Some(7), Some(8)]))
        .unwrap();
    let column = editor.properties().atoms().get(&key("live")).unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .insert(key("live"), column)
        .unwrap();
    let result = editor.finish().unwrap();
    assert_eq!(result.topology().chains().len(), 1);
    assert_eq!(result.topology().residues().len(), 1);
    assert_eq!(result.topology().atom_sites().len(), 1);
    assert!(result.properties().owner().is_empty());
    let retained = result.topology().atom_ids()[0];
    assert_eq!(
        result.position(retained).unwrap(),
        source.position(source_atoms[1]).unwrap()
    );
    assert_eq!(
        result.occupancy(result.topology().atom_index(retained).unwrap()),
        Some(0.7)
    );
    assert_eq!(
        result
            .topology()
            .atom(retained)
            .unwrap()
            .property(&key("static")),
        Some(PropertyValue::Int(2))
    );
    let new = result.topology().atom_ids()[1];
    assert_eq!(
        result.occupancy(result.topology().atom_index(new).unwrap()),
        None
    );
    assert_eq!(
        result.atom(new).unwrap().geometry_property(&key("live")),
        Some(PropertyValue::Int(8))
    );
    assert_eq!(result.atom_count(), 2);
    assert_eq!(result.topology().atom(new).unwrap().element().symbol(), "O");
    assert_eq!(result.positions(), &positions(&[9.0, 5.0]));
    assert_eq!(
        result
            .topology()
            .atom(new)
            .unwrap()
            .property(&key("static")),
        None
    );
}

#[test]
fn finish_and_try_finish_publish_the_same_split_structure_and_topology() {
    let source = structure("CCC");
    let mut editor = source.to_editor();
    let bonds = editor.topology().bond_ids().collect::<Vec<_>>();
    editor
        .properties_mut()
        .bonds_mut()
        .set_value(key("dynamic"), bonds[1], Some(PropertyValue::Int(17)))
        .unwrap();
    editor
        .topology_mut()
        .properties_mut()
        .bonds_mut()
        .set_value(key("static"), bonds[1], Some(PropertyValue::Int(23)))
        .unwrap();
    editor.delete_bond(bonds[0]).unwrap();
    let structural = editor.topology().clone();
    let finished_topology: Topology = structural.clone().finish().unwrap();
    let recovered_topology: Topology = structural.try_finish().unwrap();
    assert!(finished_topology.same_layout(&recovered_topology));
    assert_eq!(
        finished_topology.properties(),
        recovered_topology.properties()
    );
    assert_eq!(finished_topology.instance_count(), 2);
    assert_eq!(finished_topology.bond_count(), 1);
    let finished: Structure = editor.clone().finish().unwrap();
    let recovered: Structure = editor.try_finish().unwrap();
    // Independent publications have different snapshot identities. Compare the
    // represented layout and stored values explicitly.
    assert!(finished.topology().same_layout(recovered.topology()));
    assert_eq!(
        finished.topology().properties(),
        recovered.topology().properties()
    );
    assert_eq!(finished.properties(), recovered.properties());
    assert_eq!(finished.positions(), recovered.positions());
    assert_eq!(finished.cell(), recovered.cell());
    assert!(finished.topology().same_layout(&finished_topology));
    assert_eq!(
        finished.topology().properties(),
        finished_topology.properties()
    );
    assert_eq!(finished.positions(), source.positions());
    let bond = finished.topology().bond_ids()[0];
    assert_eq!(
        finished
            .properties()
            .bonds()
            .value(
                &key("dynamic"),
                finished.topology().bond_index(bond).unwrap()
            )
            .unwrap(),
        Some(PropertyValue::Int(17))
    );
    assert_eq!(
        finished
            .topology()
            .bond(bond)
            .unwrap()
            .property(&key("static")),
        Some(PropertyValue::Int(23))
    );
}

#[test]
fn failures_are_atomic_and_empty_publication_is_recoverable() {
    let source = structure("CC");
    let mut editor = source.to_editor();
    let handles = editor.topology().atom_ids().collect::<Vec<_>>();
    let mut foreign = StructureEditor::new();
    let invalid = foreign
        .add_atom(
            atom("O"),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    let before = format!("{editor:?}");
    assert!(editor.delete_atoms([handles[0], invalid]).is_err());
    assert!(editor
        .add_bond(handles[0], handles[1], BondOrder::Single)
        .is_err());
    assert!(editor
        .add_atom(
            atom("O"),
            (Point3::new(f64::NAN, 0.0, 0.0)).scaled(Length::from_angstrom(1.0).as_nm())
        )
        .is_err());
    assert!(editor
        .set_atom_positions([
            (
                handles[0],
                Point3::origin().scaled(Length::from_angstrom(1.0).as_nm())
            ),
            (
                invalid,
                Point3::origin().scaled(Length::from_angstrom(1.0).as_nm())
            )
        ])
        .is_err());
    assert_eq!(format!("{editor:?}"), before);
    editor.delete_atoms(handles).unwrap();
    let before = format!("{editor:?}");
    let failure = editor.try_finish().unwrap_err();
    assert_eq!(format!("{:?}", failure.draft()), before);
    let mut editor = failure.into_draft();
    editor
        .add_atom(
            atom("O"),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    assert_eq!(editor.finish().unwrap().atom_count(), 1);
}

#[test]
fn append_preserves_sparse_local_ids_dense_order_and_definition_order() {
    let mut molecule = molecule("CCC").into_editor();
    let removed = molecule.atom_ids().next().unwrap();
    molecule.delete_atom(removed).unwrap();
    let source =
        Structure::from_molecule(molecule.finish().unwrap().clone(), &positions(&[3.0, 7.0]))
            .unwrap();
    let mut editor = source.to_editor();
    editor
        .add_molecule((self::molecule("O")).clone(), &positions(&[8.0]))
        .unwrap();
    let result = editor.finish().unwrap();
    assert_eq!(
        &result.topology().atom_ids()[..source.atom_count()],
        source.topology().atom_ids()
    );
    assert_eq!(
        &result.topology().bond_ids()[..source.topology().bond_count()],
        source.topology().bond_ids()
    );
    for &id in source.topology().atom_ids() {
        assert_eq!(result.position(id).unwrap(), source.position(id).unwrap());
    }
    assert_eq!(result.atom_count(), 3);
    assert_eq!(
        result
            .topology()
            .atom(result.topology().atom_ids()[2])
            .unwrap()
            .element()
            .symbol(),
        "O"
    );
    assert_eq!(result.positions(), &positions(&[3.0, 7.0, 8.0]));
}

#[test]
fn merge_property_conflicts_roll_back_and_stereo_survives_unrelated_append() {
    let mut left = molecule("C");
    let id = left.atom_ids().next().unwrap();
    left.properties_mut()
        .atoms_mut()
        .set_value(key("tag"), id, Some(PropertyValue::Int(3)))
        .unwrap();
    let mut right = molecule("C");
    let id = right.atom_ids().next().unwrap();
    right
        .properties_mut()
        .atoms_mut()
        .set_value(key("tag"), id, Some(PropertyValue::String("x".into())))
        .unwrap();
    let mut editor = Topology::from_molecule(molecule("O"))
        .unwrap()
        .into_editor();
    let left = *editor
        .add_molecule(left.clone())
        .unwrap()
        .atoms()
        .values()
        .next()
        .unwrap();
    let right = *editor
        .add_molecule(right.clone())
        .unwrap()
        .atoms()
        .values()
        .next()
        .unwrap();
    let before = format!("{editor:?}");
    assert!(editor.add_bond(left, right, BondOrder::Single).is_err());
    assert_eq!(format!("{editor:?}"), before);
    let stereo = molecule("F[C@](Cl)(Br)I");
    let mut editor = Topology::from_molecule(stereo.clone())
        .unwrap()
        .into_editor();
    editor.add_molecule((molecule("O")).clone()).unwrap();
    let topology = editor.finish().unwrap();
    assert_eq!(topology.definitions().next().unwrap().molecule(), &stereo);
}

#[test]
fn unchanged_molecule_publication_keeps_perception_and_columns_round_trip() {
    let mut source = molecule("CCC");
    source.perceive().unwrap();
    assert_eq!(
        source.to_editor().finish().unwrap().perception(),
        source.perception()
    );
    let mut editor = source.into_editor();
    let deleted = editor.atom_ids().next().unwrap();
    editor.delete_atom(deleted).unwrap();
    // Draft rows are atom IDs; the deleted atom keeps an allocated, missing row.
    assert_eq!(
        editor.properties_mut().atoms_mut().insert(
            key("tag"),
            PropertyColumn::Int(vec![Some(0), Some(1), Some(2)])
        ),
        Err(kekule::properties::PropertyError::RemovedRow {
            index: deleted.index()
        })
    );
    editor
        .properties_mut()
        .atoms_mut()
        .insert(
            key("tag"),
            PropertyColumn::Int(vec![None, Some(1), Some(2)]),
        )
        .unwrap();
    let column = editor
        .properties()
        .atoms()
        .get(&key("tag"))
        .unwrap()
        .clone();
    assert_eq!(column.len(), 3);
    assert_eq!(
        editor
            .properties_mut()
            .atoms_mut()
            .insert(key("tag"), column.clone())
            .unwrap(),
        Some(column.clone())
    );
    assert_eq!(
        editor.properties_mut().atoms_mut().remove(&key("tag")),
        Some(column)
    );
    assert!(MoleculeEditor::new().finish().is_err());
}

#[test]
fn classification_overrides_are_occurrence_and_component_local() {
    let carbon = molecule("CC");
    let source =
        Arc::new(Topology::from_molecules(std::iter::repeat_n(Arc::new(carbon), 2)).unwrap());
    let mut editor = source.to_editor();
    let atoms = editor.atom_ids().collect::<Vec<_>>();
    editor
        .set_molecule_class(atoms[0], MoleculeClass::Other)
        .unwrap();
    let classified = editor.clone().finish().unwrap();
    let class = |result: &Topology, row: usize| {
        result
            .instance(result.atom_ids()[row].instance())
            .unwrap()
            .class()
    };
    assert_eq!(class(&classified, 0), MoleculeClass::Other);
    assert_eq!(class(&classified, 2), MoleculeClass::SmallMolecule);
    let bond = editor.bond_ids().next().unwrap();
    editor.delete_bond(bond).unwrap();
    editor
        .set_molecule_class(atoms[0], MoleculeClass::Ion)
        .unwrap();
    editor
        .set_molecule_class(atoms[1], MoleculeClass::Other)
        .unwrap();
    let split = editor.clone().finish().unwrap();
    assert_eq!(class(&split, 0), MoleculeClass::Ion);
    assert_eq!(class(&split, 1), MoleculeClass::Other);
    assert_eq!(class(&split, 2), MoleculeClass::SmallMolecule);
    editor
        .add_bond(atoms[0], atoms[1], BondOrder::Single)
        .unwrap();
    let restored = editor.finish().unwrap();
    assert_eq!(class(&restored, 0), MoleculeClass::SmallMolecule);
}

#[test]
fn rewiring_preserves_bond_identity_and_all_three_annotation_scopes() {
    let mut source = structure("CC.O");
    let source_bond = source.topology().bond_ids()[0];
    let row = source.topology().bond_index(source_bond).unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .bonds_mut()
        .set_value(key("dynamic"), row, Some(PropertyValue::Int(10)))
        .unwrap();
    let mut editor = source.to_editor();
    let atoms = editor.topology().atom_ids().collect::<Vec<_>>();
    let bond = editor.topology().bond_handle(source_bond).unwrap();
    editor
        .topology_mut()
        .properties_mut()
        .bonds_mut()
        .set_value(key("static"), bond, Some(PropertyValue::Int(20)))
        .unwrap();
    editor
        .topology_mut()
        .properties_mut()
        .set_definition_bond_value(key("definition"), bond, Some(PropertyValue::Int(30)))
        .unwrap();
    let before = editor.topology().bond(bond).unwrap();
    assert!(editor.set_bond_endpoints(bond, atoms[2], atoms[2]).is_err());
    assert_eq!(editor.topology().bond(bond).unwrap(), before);
    editor.set_bond_endpoints(bond, atoms[0], atoms[2]).unwrap();
    let result = editor.finish().unwrap();
    let target = result.topology().bond_ids()[0];
    assert_eq!(result.topology().instance_count(), 2);
    let actual = result.topology().bond(target).unwrap();
    // Survivors keep source dense order: C0, the now-isolated C1, then O.
    let [a, isolated, b] = [0, 1, 2].map(|index| result.topology().atom_ids()[index]);
    assert_eq!(a.instance(), b.instance());
    assert_ne!(a.instance(), isolated.instance());
    assert_eq!(actual.endpoints(), (a.atom(), b.atom()));
    assert_eq!(
        result
            .properties()
            .bonds()
            .value(
                &key("dynamic"),
                result.topology().bond_index(target).unwrap()
            )
            .unwrap(),
        Some(PropertyValue::Int(10))
    );
    assert_eq!(
        result
            .topology()
            .bond(target)
            .unwrap()
            .property(&key("static")),
        Some(PropertyValue::Int(20))
    );
    assert_eq!(
        result
            .topology()
            .instance(target.instance())
            .unwrap()
            .molecule()
            .properties()
            .bonds()
            .value(&key("definition"), target.bond())
            .unwrap(),
        Some(PropertyValue::Int(30))
    );
    assert_eq!(result.topology().bond_ids().len(), 1);
    assert_eq!(actual.order(), BondOrder::Single);
    // Rewiring CC.O to C-O + C repartitions instances without reordering atoms.
    assert_eq!(result.positions(), &positions(&[0.0, 1.0, 2.0]));
    assert_eq!(
        result
            .topology()
            .atoms()
            .map(|a| a.element().symbol())
            .collect::<Vec<_>>(),
        ["C", "C", "O"]
    );
}

#[test]
fn bond_replacement_rolls_back_failed_group_merges_and_preserves_the_handle() {
    use kekule::topology::edit::EditBond;

    let source = structure("CC.O");
    let mut editor = TopologyEditor::from_topology(source.shared_topology());
    let atoms = editor.atom_ids().collect::<Vec<_>>();
    let bond = editor.bond_ids().next().unwrap();
    editor
        .properties_mut()
        .bonds_mut()
        .set_value(key("tag"), bond, Some(PropertyValue::Int(7)))
        .unwrap();
    let previous = editor.bond(bond).unwrap();
    let snapshot = format!("{editor:?}");
    // The oxygen group is merged before the molecular editor rejects the loop.
    assert!(editor
        .replace_bond(bond, EditBond::new(atoms[2], atoms[2], BondOrder::Double))
        .is_err());
    assert_eq!(format!("{editor:?}"), snapshot);

    let replacement = EditBond::new(atoms[0], atoms[2], BondOrder::Double);
    assert_eq!(editor.replace_bond(bond, replacement).unwrap(), previous);
    assert_eq!(editor.bond(bond).unwrap(), replacement);
    assert_eq!(
        editor
            .properties()
            .bonds()
            .value(&key("tag"), bond)
            .unwrap(),
        Some(PropertyValue::Int(7))
    );
    let result = editor.finish().unwrap();
    assert_eq!(result.instance_count(), 2);
    assert_eq!(result.bond_count(), 1);
    assert_eq!(result.bonds().next().unwrap().order(), BondOrder::Double);
}

#[test]
fn structure_property_batch_recreation_preserves_unit_symbols_and_signed_zero() {
    use kekule::units::Unit;

    let mut editor = structure("C").into_editor();
    let atom = editor.topology().atom_ids().next().unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(
            key("length"),
            atom,
            Some(PropertyValue::Real {
                value: 0.0,
                unit: NANOMETER,
            }),
        )
        .unwrap();
    let alias = Unit::new(NANOMETER.dimension(), NANOMETER.scale(), Some("custom_nm")).unwrap();
    assert_eq!(alias, NANOMETER); // Unit equality deliberately ignores symbols.
    editor
        .properties_mut()
        .atoms_mut()
        .set_values(
            key("length"),
            [
                (atom, None),
                (
                    atom,
                    Some(PropertyValue::Real {
                        value: -0.0,
                        unit: alias,
                    }),
                ),
            ],
        )
        .unwrap();
    let Some(PropertyValue::Real { value, unit }) = editor
        .properties()
        .atoms()
        .value(&key("length"), atom)
        .unwrap()
    else {
        panic!("expected recreated real column");
    };
    assert!(value.is_sign_negative());
    assert_eq!(unit.symbol(), Some("custom_nm"));
    editor.finish().unwrap();
}

#[test]
fn editor_property_batches_are_transactional_and_follow_ordered_update_semantics() {
    macro_rules! check_batches {
        ($editor:expr, $atoms:expr, $bonds:expr) => {{
            let editor = &mut $editor;
            let (atoms, bonds): (Vec<EditAtomId>, Vec<EditBondId>) = ($atoms, $bonds);
            editor
                .properties_mut()
                .atoms_mut()
                .set_value(key("untouched"), atoms[0], Some(PropertyValue::Int(1)))
                .unwrap();
            editor
                .properties_mut()
                .bonds_mut()
                .set_value(key("untouched"), bonds[0], Some(PropertyValue::Int(2)))
                .unwrap();
            let untouched_atoms = editor.properties().atoms().get(&key("untouched"));
            let untouched_bonds = editor.properties().bonds().get(&key("untouched"));
            editor
                .properties_mut()
                .atoms_mut()
                .set_value(key("edited"), atoms[0], Some(PropertyValue::Int(3)))
                .unwrap();
            editor
                .properties_mut()
                .bonds_mut()
                .set_value(key("edited"), bonds[0], Some(PropertyValue::Int(3)))
                .unwrap();
            editor
                .properties_mut()
                .atoms_mut()
                .set_values(
                    key("edited"),
                    [
                        (atoms[0], Some(PropertyValue::Int(3))),
                        (atoms[0], None),
                        (
                            atoms[1],
                            Some(PropertyValue::Real {
                                value: 10.0,
                                unit: ANGSTROM,
                            }),
                        ),
                        (
                            atoms[1],
                            Some(PropertyValue::Real {
                                value: 2.0,
                                unit: NANOMETER,
                            }),
                        ),
                    ],
                )
                .unwrap();
            assert_eq!(
                editor
                    .properties()
                    .atoms()
                    .value(&key("edited"), atoms[1])
                    .unwrap(),
                Some(PropertyValue::Real {
                    value: 20.0,
                    unit: ANGSTROM
                })
            );
            let snapshot = editor.properties().atoms().get(&key("edited"));
            assert!(editor
                .properties_mut()
                .atoms_mut()
                .set_values(
                    key("edited"),
                    [
                        (
                            atoms[0],
                            Some(PropertyValue::Real {
                                value: 1.0,
                                unit: ANGSTROM
                            })
                        ),
                        (atoms[1], Some(PropertyValue::String("bad type".into()))),
                    ]
                )
                .is_err());
            assert_eq!(editor.properties().atoms().get(&key("edited")), snapshot);
            editor
                .properties_mut()
                .bonds_mut()
                .set_values(
                    key("edited"),
                    [
                        (bonds[0], Some(PropertyValue::Int(3))),
                        (bonds[0], None),
                        (bonds[1], Some(PropertyValue::String("new type".into()))),
                    ],
                )
                .unwrap();
            assert_eq!(
                editor
                    .properties()
                    .bonds()
                    .value(&key("edited"), bonds[1])
                    .unwrap(),
                Some(PropertyValue::String("new type".into()))
            );
            let snapshot = editor.properties().bonds().get(&key("edited"));
            assert!(editor
                .properties_mut()
                .bonds_mut()
                .set_values(
                    key("edited"),
                    [
                        (bonds[0], Some(PropertyValue::String("staged".into()))),
                        (bonds[1], Some(PropertyValue::Int(4))),
                    ]
                )
                .is_err());
            assert_eq!(editor.properties().bonds().get(&key("edited")), snapshot);
            editor
                .properties_mut()
                .bonds_mut()
                .set_values(key("edited"), [(bonds[1], None)])
                .unwrap();
            assert!(editor.properties().bonds().get(&key("edited")).is_none());
            assert_eq!(
                editor.properties().atoms().get(&key("untouched")),
                untouched_atoms
            );
            assert_eq!(
                editor.properties().bonds().get(&key("untouched")),
                untouched_bonds
            );
        }};
    }

    let source = structure("CCC");
    let mut topology_editor = TopologyEditor::from_topology(source.shared_topology());
    topology_editor
        .properties_mut()
        .owner_mut()
        .insert(key("owner"), PropertyValue::String("retained".into()))
        .unwrap();
    let (atoms, bonds) = (
        topology_editor.atom_ids().collect(),
        topology_editor.bond_ids().collect(),
    );
    check_batches!(topology_editor, atoms, bonds);
    assert_eq!(
        topology_editor.properties().owner().get(&key("owner")),
        Some(&PropertyValue::String("retained".into()))
    );
    topology_editor.finish().unwrap();
    let mut editor = source.into_editor();
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("owner"), PropertyValue::String("retained".into()))
        .unwrap();
    let (atoms, bonds) = (
        editor.topology().atom_ids().collect(),
        editor.topology().bond_ids().collect(),
    );
    check_batches!(editor, atoms, bonds);
    assert_eq!(
        editor.properties().owner().get(&key("owner")),
        Some(&PropertyValue::String("retained".into()))
    );
    // Generic structure keys are unreserved: "occupancy" is independent of
    // the typed occupancy state.
    let atom = editor.topology().atom_ids().next().unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .set_values(key("occupancy"), [(atom, Some(PropertyValue::Int(1)))])
        .unwrap();
    assert_eq!(editor.occupancy(atom), None);
    editor.finish().unwrap();
}

#[test]
fn recovery_keeps_editor_handles() {
    let mut source = Structure::from_molecule(molecule("C"), &positions(&[3.0])).unwrap();
    let id = source.topology().atom_ids()[0];
    let row = source.topology().atom_index(id).unwrap();
    source.geometry_mut().set_occupancy(row, Some(0.5)).unwrap();
    source
        .set_atom_positions([(id, Point3::new(0.4, 0.0, 0.0))])
        .unwrap();
    assert_eq!(
        source
            .position(id)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom())
            .x,
        4.0
    );
    assert_eq!(source.occupancy(row), Some(0.5));
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_values(key("tag"), [(row, Some(PropertyValue::Int(7)))])
        .unwrap();
    assert_eq!(
        source.properties().atoms().value(&key("tag"), row).unwrap(),
        Some(PropertyValue::Int(7))
    );
    let mut editor = source.into_editor();
    let handle = editor.topology().atom_handle(id).unwrap();
    editor.delete_atom(handle).unwrap();
    let failed = editor.try_finish().unwrap_err();
    assert_eq!(failed.to_string(), failed.error().to_string());
    let mut editor = failed.into_draft();
    let replacement = editor
        .add_atom(
            atom("N"),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    assert_ne!(handle, replacement);
    assert!(editor.topology().atom(handle).is_none());
    let result = editor.finish().unwrap();
    assert_eq!(result.atom_count(), 1);
    assert_eq!(result.topology().instance_count(), 1);
    assert_eq!(
        result
            .topology()
            .atom(result.topology().atom_ids()[0])
            .unwrap()
            .element()
            .symbol(),
        "N"
    );
    assert_eq!(result.positions(), &positions(&[0.0]));
    assert_eq!(
        result.occupancy(
            result
                .topology()
                .atom_index(result.topology().atom_ids()[0])
                .unwrap()
        ),
        None
    );
    assert_eq!(
        result
            .atom(result.topology().atom_ids()[0])
            .unwrap()
            .geometry_property(&key("tag")),
        None
    );
}

#[test]
fn resumed_structure_editing_retains_entity_state_and_extends_missing_rows() {
    let mut draft = molecule("NCC").into_editor();
    let removed = draft.atom_ids().next().unwrap();
    draft.delete_atom(removed).unwrap();
    let mut carbon = draft.finish().unwrap();
    carbon.perceive().unwrap();
    let carbon = Arc::new(carbon);
    let mut editor = StructureEditor::new();
    let first = editor
        .add_molecule(Arc::clone(&carbon), &positions(&[2.0, 3.0]))
        .unwrap();
    editor
        .add_molecule(Arc::clone(&carbon), &positions(&[5.0, 6.0]))
        .unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor.add_residue(chain, "UNL", None, None, None).unwrap();
    let a = first.atoms()[&carbon.atom_ids().next().unwrap()];
    editor
        .add_atom_site(residue, a, AtomSiteMetadata::default())
        .unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(key("dynamic"), a, Some(PropertyValue::Int(4)))
        .unwrap();
    editor
        .topology_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(key("static"), a, Some(PropertyValue::Int(8)))
        .unwrap();
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("old_owner"), PropertyValue::Int(1))
        .unwrap();
    editor
        .topology_mut()
        .properties_mut()
        .owner_mut()
        .insert(key("old_owner"), PropertyValue::Int(2))
        .unwrap();
    let (source, ids) = editor.finish_with_correspondence().unwrap();
    let (a, dense) = ids.atom(a).unwrap();
    assert_eq!(dense.index(), 0);
    assert_eq!(source.topology().definition_count(), 1);
    let definition = source
        .topology()
        .instance(a.instance())
        .unwrap()
        .definition_id();
    let unchanged = source.to_editor().finish().unwrap();
    assert_eq!(unchanged.properties(), source.properties());
    assert_eq!(
        unchanged.topology().properties(),
        source.topology().properties()
    );
    let mut extended = source.clone().into_editor();
    extended
        .add_instance(definition, &positions(&[8.0, 9.0]))
        .unwrap();
    let result = extended.finish().unwrap();
    assert_eq!(result.topology().definition_count(), 1);
    assert_eq!(
        &result.topology().atom_ids()[..4],
        source.topology().atom_ids()
    );
    assert_eq!(
        &result.topology().bond_ids()[..2],
        source.topology().bond_ids()
    );
    assert_eq!(
        result.positions().values()[..4],
        source.positions().values()[..]
    );
    assert_eq!(
        hierarchy_record(result.topology()),
        hierarchy_record(source.topology())
    );
    assert_eq!(
        result
            .topology()
            .definition(definition)
            .unwrap()
            .molecule()
            .perception(),
        carbon.perception()
    );
    assert_eq!(
        result.atom(a).unwrap().geometry_property(&key("dynamic")),
        Some(PropertyValue::Int(4))
    );
    assert_eq!(
        result.topology().atom(a).unwrap().property(&key("static")),
        Some(PropertyValue::Int(8))
    );
    assert_eq!(
        result
            .atom(result.topology().atom_ids()[4])
            .unwrap()
            .geometry_property(&key("dynamic")),
        None
    );
    assert!(result.properties().owner().get(&key("old_owner")).is_none());
    assert!(result
        .topology()
        .properties()
        .owner()
        .get(&key("old_owner"))
        .is_none());
}

#[test]
fn sparse_batches_are_atomic_and_deleted_rows_do_not_poison_new_values() {
    let mut source = structure("CCC");
    let ids = source.topology().atom_ids().to_vec();
    let before = source.positions().clone();
    assert!(source
        .set_atom_positions([
            (
                ids[0],
                Point3::new(4.0, 0.0, 0.0).scaled(Length::from_angstrom(1.0).as_nm())
            ),
            (
                ids[1],
                Point3::new(f64::NAN, 0.0, 0.0).scaled(Length::from_angstrom(1.0).as_nm())
            ),
        ])
        .is_err());
    assert_eq!(source.positions(), &before);
    let rows = ids
        .iter()
        .map(|id| source.topology().atom_index(*id).unwrap())
        .collect::<Vec<_>>();
    let error = source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_values(
            key("tag"),
            [
                (rows[0], Some(PropertyValue::Int(1))),
                (rows[1], Some(PropertyValue::String("bad".into()))),
            ],
        )
        .unwrap_err();
    assert_eq!(
        error,
        kekule::properties::PropertyError::TypeMismatch { key: key("tag") }
    );
    assert!(source.properties().atoms().get(&key("tag")).is_none());
    let mut editor = source.into_editor();
    let handles = editor.topology().atom_ids().collect::<Vec<_>>();
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(key("tag"), handles[0], Some(PropertyValue::Int(5)))
        .unwrap();
    editor.delete_atom(handles[0]).unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(
            key("tag"),
            handles[1],
            Some(PropertyValue::String("valid".into())),
        )
        .unwrap();
    let snapshot = editor.positions();
    assert!(editor
        .set_atom_positions([
            (
                handles[1],
                Point3::origin().scaled(Length::from_angstrom(1.0).as_nm())
            ),
            (
                handles[0],
                Point3::origin().scaled(Length::from_angstrom(1.0).as_nm())
            ),
        ])
        .is_err());
    assert_eq!(editor.positions(), snapshot);
    let result = editor.finish().unwrap();
    assert_eq!(
        result
            .atom(result.topology().atom_ids()[0])
            .unwrap()
            .geometry_property(&key("tag")),
        Some(PropertyValue::String("valid".into()))
    );
}

#[test]
fn unchanged_setters_keep_topology_snapshot_and_perception() {
    let mut carbon = molecule("CC");
    carbon.perceive().unwrap();
    let bond = carbon.bond_ids().next().unwrap();
    let mut molecule_editor = carbon.to_editor();
    molecule_editor
        .set_bond_order(bond, BondOrder::Single)
        .unwrap();
    assert_eq!(
        molecule_editor.finish().unwrap().perception(),
        carbon.perception()
    );
    let source = Arc::new(Topology::from_molecule(carbon.clone()).unwrap());
    let mut editor = TopologyEditor::from_topology(Arc::clone(&source));
    let a = editor.atom_ids().next().unwrap();
    let b = editor.bond_ids().next().unwrap();
    editor
        .replace_atom(a, editor.atom(a).unwrap().clone())
        .unwrap();
    editor.set_bond_order(b, BondOrder::Single).unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(key("absent"), a, None)
        .unwrap();
    editor
        .properties_mut()
        .set_definition_atom_value(key("absent"), a, None)
        .unwrap();
    editor
        .properties_mut()
        .set_definition_bond_value(key("absent"), b, None)
        .unwrap();
    assert!(editor.finish().unwrap().shares_layout(&source));
}

#[test]
fn split_publication_preserves_surviving_stereo_and_prunes_changed_centers() {
    let source = structure("F[C@](Cl)(Br)CC");
    let mut editor = source.to_editor();
    let terminal = editor
        .topology()
        .atoms()
        .find(|(id, a)| {
            a.element().symbol() == "C" && editor.topology().neighbors(*id).unwrap().count() == 1
        })
        .unwrap()
        .0;
    let cut = editor
        .topology()
        .incident_bonds(terminal)
        .unwrap()
        .next()
        .unwrap();
    editor.delete_bond(cut).unwrap();
    let result = editor.clone().finish().unwrap();
    assert_eq!(
        result
            .topology()
            .definitions()
            .map(|d| d.molecule().stereo_elements().count())
            .sum::<usize>(),
        1
    );
    // Two carriers deleted leave the center two hydrogens.
    let halogens = editor
        .topology()
        .atoms()
        .filter(|(_, a)| ["F", "Cl"].contains(&a.element().symbol()))
        .map(|(id, _)| id)
        .collect::<Vec<_>>();
    editor.delete_atoms(halogens).unwrap();
    let result = editor.finish().unwrap();
    assert_eq!(
        result
            .topology()
            .definitions()
            .map(|d| d.molecule().stereo_elements().count())
            .sum::<usize>(),
        0
    );
}

#[test]
fn independently_created_or_cleared_drafts_never_accept_foreign_handles() {
    let source = structure("C");
    let mut first = source.to_editor();
    let mut second = source.to_editor();
    let a = first.topology().atom_ids().next().unwrap();
    let b = second.topology().atom_ids().next().unwrap();
    assert_ne!(a, b);
    assert!(first.delete_atom(b).is_err());
    assert!(second.delete_atom(a).is_err());
    let mut branch = first.clone();
    let c = first
        .add_atom(
            atom("O"),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    let d = branch
        .add_atom(
            atom("N"),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    assert_ne!(c, d);
    assert!(branch.topology().atom(c).is_none());
    first.clear();
    let e = first
        .add_atom(
            atom("C"),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    assert_ne!(a, e);
    assert!(first.topology().atom(a).is_none());
}

#[test]
fn publication_correspondence_tracks_reordering_deletion_and_bonds() {
    let mut editor = StructureEditor::new();
    let a = editor
        .add_atom(
            bare_atom(6),
            Point3::new(1., 0., 0.).scaled(Length::from_bohr(1.0).as_nm()),
        )
        .unwrap();
    let b = editor
        .add_atom(
            bare_atom(8),
            Point3::new(2., 0., 0.).scaled(Length::from_bohr(1.0).as_nm()),
        )
        .unwrap();
    let c = editor
        .add_atom(
            bare_atom(7),
            Point3::new(3., 0., 0.).scaled(Length::from_bohr(1.0).as_nm()),
        )
        .unwrap();
    let removed = editor
        .add_atom(
            bare_atom(1),
            Point3::new(4., 0., 0.).scaled(Length::from_bohr(1.0).as_nm()),
        )
        .unwrap();
    editor.delete_atom(removed).unwrap();
    let bond = editor.add_bond(a, c, BondOrder::Single).unwrap();
    let (structure, map) = editor.finish_with_correspondence().unwrap();
    assert!(map.atom(removed).is_none());
    for (handle, x) in [(a, 1.), (b, 2.), (c, 3.)] {
        let (id, index) = map.atom(handle).unwrap();
        assert_eq!(structure.topology().atom_ids()[index.index()], id);
        assert!(
            (structure
                .position(id)
                .unwrap()
                .scaled(Length::from_nm(1.0).as_bohr())
                .x
                - x)
                .abs()
                < 1e-12
        );
    }
    let (id, index) = map.bond(bond).unwrap();
    assert_eq!(structure.topology().bond_ids()[index.index()], id);
    let mut next = structure.to_editor();
    let handle = next.topology().bond_handle(id).unwrap();
    next.delete_bond(handle).unwrap();
    let (split, second) = next.finish_with_correspondence().unwrap();
    assert!(second.bond(handle).is_none());
    assert_eq!(split.topology().instance_count(), 3);
}

#[test]
fn no_op_publication_retains_snapshot_and_foreign_handles_do_not_map() {
    let mut e = StructureEditor::new();
    e.add_atom(
        bare_atom(2),
        Point3::origin().scaled(Length::from_bohr(1.0).as_nm()),
    )
    .unwrap();
    let structure = e.finish().unwrap();
    let source = structure.shared_topology();
    let edit = TopologyEditor::from_topology(source.clone());
    let handle = edit
        .atom_handle(structure.topology().atom_ids()[0])
        .unwrap();
    let (topology, map) = edit.finish_with_correspondence().unwrap();
    assert!(topology.shares_layout(&source));
    assert_eq!(
        map.atom(handle).unwrap().0,
        structure.topology().atom_ids()[0]
    );
    let mut foreign = structure.topology().to_editor();
    let other = foreign.add_atom(bare_atom(2)).unwrap();
    assert!(map.atom(other).is_none());
}

#[test]
fn stereo_replacement_is_occurrence_local_and_rejects_changed_source() {
    let molecule = kekule::smiles::to_molecules("F[C@](Cl)(Br)I")
        .unwrap()
        .pop()
        .unwrap();
    assert_eq!(molecule.stereo_elements().count(), 1);
    let topology = Topology::from_molecules([molecule.clone(), molecule.clone()]).unwrap();
    let original = Structure::new(topology, Positions::zeros(10)).unwrap();
    let instances = original
        .topology()
        .instances()
        .map(|m| m.id())
        .collect::<Vec<_>>();
    let flat = without_stereo(&molecule);
    let mut editor = original.to_editor();
    editor
        .replace_source_instance_stereo(instances[0], &flat)
        .unwrap();
    let result = editor.finish().unwrap();
    let counts = result
        .topology()
        .instances()
        .map(|m| m.molecule().stereo_elements().count())
        .collect::<Vec<_>>();
    assert_eq!(counts, vec![0, 1]);
    assert!(original
        .topology()
        .instances()
        .all(|m| m.molecule().stereo_elements().count() == 1));
    let mut changed = original.to_editor();
    let id = changed
        .topology()
        .atom_handle(original.topology().atom_ids()[0])
        .unwrap();
    let a = changed
        .topology()
        .atom(id)
        .unwrap()
        .clone()
        .with_isotope(NonZeroU16::new(19));
    changed.replace_atom(id, a).unwrap();
    assert!(changed
        .replace_source_instance_stereo(instances[0], &flat)
        .is_err());
}

fn without_stereo(molecule: &Molecule) -> Molecule {
    let mut editor = molecule.to_editor();
    for (id, _) in molecule.stereo_groups() {
        editor.remove_stereo_group(id).unwrap();
    }
    for (id, _) in molecule.stereo_elements() {
        editor.remove_stereo_element(id).unwrap();
    }
    editor.finish().unwrap()
}

/// `molecule` with some of its stereo elements replaced in place.
fn with_stereo_elements(
    molecule: &Molecule,
    replacements: &[(StereoElementId, StereoElement)],
) -> Molecule {
    let mut editor = molecule.to_editor();
    for (id, element) in replacements {
        editor.replace_stereo_element(*id, element.clone()).unwrap();
    }
    editor.finish().unwrap()
}

/// Three stereocenters, the first two in an AND group.
fn grouped_stereo_molecule() -> Molecule {
    let mut editor = molecule("C[C@H](F)[C@H](Cl)[C@H](Br)C").to_editor();
    let ids = editor.stereo_element_ids().collect::<Vec<_>>();
    assert_eq!(ids.len(), 3);
    editor
        .add_stereo_group(StereoGroup::new(StereoGroupKind::And, ids[..2].to_vec()))
        .unwrap();
    editor.finish().unwrap()
}

fn inverted(element: &StereoElement) -> StereoElement {
    let mut element = element.clone();
    let StereoElementKind::Tetrahedral(stereo) = &mut element.kind else {
        panic!("a tetrahedral element");
    };
    stereo.orientation = stereo.orientation.map(|orientation| match orientation {
        TetrahedralOrientation::Clockwise => TetrahedralOrientation::CounterClockwise,
        TetrahedralOrientation::CounterClockwise => TetrahedralOrientation::Clockwise,
    });
    element
}

fn stereo_of(
    topology: &Topology,
    instance: MoleculeInstanceId,
) -> Vec<(StereoElementId, StereoElement)> {
    topology
        .instance(instance)
        .unwrap()
        .molecule()
        .stereo_elements()
        .map(|(id, element)| (id, element.clone()))
        .collect()
}

fn groups_of(
    topology: &Topology,
    instance: MoleculeInstanceId,
) -> Vec<(StereoGroupId, StereoGroup)> {
    topology
        .instance(instance)
        .unwrap()
        .molecule()
        .stereo_groups()
        .map(|(id, group)| (id, group.clone()))
        .collect()
}

#[test]
fn stereo_element_replacement_keeps_groups_other_elements_and_identity() {
    let molecule = grouped_stereo_molecule();
    let mut built = Topology::from_molecules([molecule.clone(), molecule.clone()]).unwrap();
    built
        .properties_mut()
        .molecule_instances_mut()
        .insert(key("tag"), PropertyColumn::Int(vec![Some(1), Some(2)]))
        .unwrap();
    let mut classed = built.to_editor();
    let handle = classed.atom_handle(built.atom_ids()[0]).unwrap();
    classed
        .set_molecule_class(handle, MoleculeClass::Other)
        .unwrap();
    let source = classed.finish().unwrap();
    let instances = source.instances().map(|m| m.id()).collect::<Vec<_>>();
    let before = stereo_of(&source, instances[0]);
    let grouped = before.iter().find(|(_, e)| e.group().is_some()).unwrap();
    let ungrouped = before.iter().find(|(_, e)| e.group().is_none()).unwrap();

    let mut editor = source.to_editor();
    let first = with_stereo_elements(&molecule, &[(grouped.0, inverted(&grouped.1))]);
    editor
        .replace_source_instance_stereo(instances[0], &first)
        .unwrap();
    // Local IDs stay the source's, so the instance takes a second replacement.
    let second = with_stereo_elements(&first, &[(ungrouped.0, inverted(&ungrouped.1))]);
    editor
        .replace_source_instance_stereo(instances[0], &second)
        .unwrap();
    // The stereo the instance has already changes nothing.
    editor
        .replace_source_instance_stereo(instances[1], &molecule)
        .unwrap();
    let result = editor.finish().unwrap();

    let expected = before
        .iter()
        .map(|(id, e)| {
            let replaced = *id == grouped.0 || *id == ungrouped.0;
            (*id, if replaced { inverted(e) } else { e.clone() })
        })
        .collect::<Vec<_>>();
    assert_eq!(stereo_of(&result, instances[0]), expected);
    for &instance in &instances {
        assert_eq!(groups_of(&result, instance), groups_of(&source, instance));
    }
    assert_eq!(
        stereo_of(&result, instances[1]),
        stereo_of(&source, instances[1])
    );
    // Identity, class, and instance properties stay; the definitions do not.
    assert_eq!(result.atom_ids(), source.atom_ids());
    assert_eq!(result.bond_ids(), source.bond_ids());
    for (kept, original) in result.instances().zip(source.instances()) {
        assert_eq!(kept.id(), original.id());
        assert_eq!(kept.class_assignment(), original.class_assignment());
        assert_eq!(kept.property(&key("tag")), original.property(&key("tag")));
    }
    assert!(result
        .instances()
        .next()
        .unwrap()
        .class_assignment()
        .is_explicit());
    assert!(!result.same_layout(&source));
}

#[test]
fn stereo_element_replacement_is_atomic_and_keeps_positions() {
    let molecule = grouped_stereo_molecule();
    let xs = (0..molecule.atom_count())
        .map(|i| i as f64)
        .collect::<Vec<_>>();
    let original = Structure::from_molecule(molecule.clone(), &positions(&xs)).unwrap();
    let instance = original.topology().instances().next().unwrap().id();
    let before = stereo_of(original.topology(), instance);
    let grouped = before.iter().find(|(_, e)| e.group().is_some()).unwrap();

    // A replacement that drops its element from the group is refused.
    let mut dropped = molecule.to_editor();
    assert!(matches!(
        dropped.replace_stereo_element(grouped.0, StereoElement::new(grouped.1.kind.clone())),
        Err(MoleculeError::InvalidStereoReference(_))
    ));

    let mut editor = original.to_editor();
    let foreign = self::molecule("F[C@](Cl)(Br)I");
    let error = editor
        .replace_source_instance_stereo(instance, &foreign)
        .unwrap_err();
    assert_eq!(
        error,
        StructureError::Topology(TopologyEditError::StereoSourceMismatch(instance))
    );
    assert_eq!(
        error.to_string(),
        "The molecule with the new stereo does not have the atoms and bonds of instance 0."
    );
    let unchanged = editor.clone().finish().unwrap();
    assert_eq!(stereo_of(unchanged.topology(), instance), before);

    let stated = with_stereo_elements(&molecule, &[(grouped.0, inverted(&grouped.1))]);
    editor
        .replace_source_instance_stereo(instance, &stated)
        .unwrap();
    let result = editor.finish().unwrap();
    assert_eq!(result.positions(), original.positions());
    assert_ne!(stereo_of(result.topology(), instance), before);
}

#[test]
fn stereo_replacement_refuses_an_edited_instance_and_repeats() {
    let molecule = grouped_stereo_molecule();
    let source = Topology::from_molecule(molecule.clone()).unwrap();
    let instance = source.instances().next().unwrap().id();
    let before = stereo_of(&source, instance);
    let replacement = with_stereo_elements(&molecule, &[(before[0].0, inverted(&before[0].1))]);

    let mut edited = source.to_editor();
    let id = edited.atom_handle(source.atom_ids()[0]).unwrap();
    let atom = edited
        .atom(id)
        .unwrap()
        .clone()
        .with_isotope(NonZeroU16::new(13));
    edited.replace_atom(id, atom).unwrap();
    assert_eq!(
        edited.replace_source_instance_stereo(instance, &replacement),
        Err(TopologyEditError::InvalidSourceInstance(instance))
    );

    let mut replaced = source.to_editor();
    replaced
        .replace_source_instance_stereo(instance, &without_stereo(&molecule))
        .unwrap();
    replaced
        .replace_source_instance_stereo(instance, &replacement)
        .unwrap();
    let result = replaced.finish().unwrap();
    assert_eq!(
        stereo_of(&result, instance),
        (replacement.stereo_elements())
            .map(|(id, element)| (id, element.clone()))
            .collect::<Vec<_>>()
    );
    assert_eq!(groups_of(&result, instance), groups_of(&source, instance));
}

#[test]
fn editor_property_guards_reject_deleted_handles_with_the_typed_error() {
    use kekule::topology::edit::TopologyEditError;

    let source = structure("CO");
    let value = Some(PropertyValue::Int(1));
    let mut editor = source.shared_topology().to_editor();
    let chain = editor.add_chain("A", None).unwrap();
    let [carbon, oxygen]: [EditAtomId; 2] =
        editor.atom_ids().collect::<Vec<_>>().try_into().unwrap();
    let bond = editor.bond_ids().next().unwrap();
    editor.delete_bond(bond).unwrap();
    editor.delete_atom(oxygen).unwrap();
    editor.delete_chain(chain).unwrap();
    let mut properties = editor.properties_mut();
    assert_eq!(
        properties
            .atoms_mut()
            .set_value(key("tag"), oxygen, value.clone()),
        Err(TopologyEditError::InvalidAtom(oxygen))
    );
    assert_eq!(
        properties
            .bonds_mut()
            .set_values(key("tag"), [(bond, value.clone())]),
        Err(TopologyEditError::InvalidBond(bond))
    );
    assert_eq!(
        properties.chains_mut().clear_value(key("tag"), chain),
        Err(TopologyEditError::InvalidChain(chain))
    );
    assert_eq!(
        editor.properties().atoms().value(&key("tag"), oxygen),
        Err(TopologyEditError::InvalidAtom(oxygen))
    );
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(key("tag"), carbon, value.clone())
        .unwrap();
    assert_eq!(
        editor.properties().atoms().get(&key("tag")),
        Some(PropertyColumn::Int(vec![Some(1)]))
    );

    // Structure annotations of a structure draft resolve handles the same way.
    let mut structure_editor = source.into_editor();
    let [_, oxygen]: [EditAtomId; 2] = structure_editor
        .topology()
        .atom_ids()
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    let bond = structure_editor.topology().bond_ids().next().unwrap();
    structure_editor.delete_bond(bond).unwrap();
    structure_editor.delete_atom(oxygen).unwrap();
    assert_eq!(
        structure_editor
            .properties_mut()
            .atoms_mut()
            .set_value(key("tag"), oxygen, value),
        Err(TopologyEditError::InvalidAtom(oxygen))
    );
}

#[test]
fn owner_only_topology_edits_publish_a_new_topology() {
    let source = Arc::new(structure("C").topology().clone());
    let mut editor = TopologyEditor::from_topology(Arc::clone(&source));
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("note"), PropertyValue::String("edited".into()))
        .unwrap();
    let edited = editor.finish().unwrap();
    assert_eq!(
        edited.properties().owner().get(&key("note")),
        Some(&PropertyValue::String("edited".into()))
    );
    assert_eq!(source.properties().owner().get(&key("note")), None);
}

#[test]
fn stereo_restated_from_coordinates_keeps_groups_and_identity() {
    use kekule::stereo::coordinates::{infer_coordinate_stereo, state_coordinate_stereo};
    let molecule = grouped_stereo_molecule();
    let points = (0..molecule.atom_count())
        .map(|index| {
            let t = index as f64;
            Point3::new(
                1.5 * t + (1.3 * t).sin(),
                1.7 * (2.1 * t).cos(),
                1.9 * (0.9 * t + 0.4).sin(),
            )
        })
        .collect::<Vec<_>>();
    let positions = Positions::from_angstrom(points).unwrap();
    let mut editor = StructureEditor::new();
    editor.add_molecule(molecule.clone(), &positions).unwrap();
    editor.add_molecule(molecule, &positions).unwrap();
    let original = editor.finish().unwrap();
    let instances = original
        .topology()
        .instances()
        .map(|m| m.id())
        .collect::<Vec<_>>();

    let mut draft = original
        .topology()
        .instance(instances[0])
        .unwrap()
        .molecule()
        .to_editor();
    let statement = state_coordinate_stereo(&mut draft, &positions, Default::default()).unwrap();
    let stated = draft.finish().unwrap();
    let mut editor = original.to_editor();
    editor
        .replace_source_instance_stereo(instances[0], &stated)
        .unwrap();
    // The instance keeps its local IDs, so it takes the stereo again.
    editor
        .replace_source_instance_stereo(instances[0], &stated)
        .unwrap();
    let result = editor.finish().unwrap();

    let restated = result.topology().instance(instances[0]).unwrap().molecule();
    assert_eq!(
        stereo_of(result.topology(), instances[0]),
        stated
            .stereo_elements()
            .map(|(id, element)| (id, element.clone()))
            .collect::<Vec<_>>()
    );
    let groups = groups_of(result.topology(), instances[0]);
    assert_eq!(
        groups,
        stated
            .stereo_groups()
            .map(|(id, group)| (id, group.clone()))
            .collect::<Vec<_>>()
    );
    let [(_, group)] = &groups[..] else {
        panic!("expected the AND group, got {groups:?}");
    };
    assert_eq!(group.kind, StereoGroupKind::And);
    assert_eq!(group.members.len(), 2);
    // Only a reported group's members may disagree with the coordinates.
    for &id in infer_coordinate_stereo(restated, &positions, Default::default())
        .unwrap()
        .disagreements()
    {
        assert!(restated.stereo_element(id).unwrap().group().is_some());
        assert!(!statement.contradicted_groups().is_empty());
    }
    assert_eq!(
        stereo_of(result.topology(), instances[1]),
        stereo_of(original.topology(), instances[1])
    );
    assert_eq!(result.positions(), original.positions());
    assert_eq!(result.topology().atom_ids(), original.topology().atom_ids());
    assert_eq!(result.topology().bond_ids(), original.topology().bond_ids());
}

#[test]
fn stereo_restatement_refuses_another_molecule() {
    let molecule = grouped_stereo_molecule();
    let source = Topology::from_molecule(molecule.clone()).unwrap();
    let instance = source.instances().next().unwrap().id();
    let mut other = molecule.to_editor();
    let atom = other
        .atom(kekule::molecule::AtomId::new(0))
        .unwrap()
        .clone()
        .with_isotope(NonZeroU16::new(13));
    other
        .replace_atom(kekule::molecule::AtomId::new(0), atom)
        .unwrap();
    let other = other.finish().unwrap();

    let mut editor = source.to_editor();
    assert_eq!(
        editor.replace_source_instance_stereo(instance, &other),
        Err(TopologyEditError::StereoSourceMismatch(instance))
    );
    editor
        .replace_source_instance_stereo(instance, &molecule)
        .unwrap();
    let unchanged = editor.finish().unwrap();
    assert_eq!(
        stereo_of(&unchanged, instance),
        stereo_of(&source, instance)
    );
    assert!(unchanged.same_layout(&source));
}

#[test]
fn instances_of_a_source_definition_reuse_it_and_shared_molecules_stay_shared() {
    // Instances of one Arc share one definition, which publication keeps.
    let water = Arc::new(molecule("O"));
    let methane = Arc::new(molecule("C"));
    let mut editor = TopologyEditor::new();
    for _ in 0..3 {
        editor.add_molecule(Arc::clone(&water)).unwrap();
    }
    let added = editor.add_molecule(Arc::clone(&methane)).unwrap();
    let carbon = *added.atoms().values().next().unwrap();
    editor
        .set_molecule_class(carbon, MoleculeClass::Other)
        .unwrap();
    let source = editor.finish().unwrap();
    assert_eq!((source.definition_count(), source.instance_count()), (2, 4));
    let water_definition = source.instances().next().unwrap().definition_id();
    let methane_definition = source.instances().last().unwrap().definition_id();
    assert!(std::ptr::eq(
        source.instances().next().unwrap().molecule(),
        &*water
    ));

    // Extending with N instances of each source definition adds no
    // definition, keeps each class as it is, and residues do not split it.
    let mut editor = source.to_editor();
    let chain = editor.add_chain("S", None).unwrap();
    for _ in 0..5 {
        let added = editor.add_instance(water_definition).unwrap();
        let residue = editor.add_residue(chain, "HOH", None, None, None).unwrap();
        for &atom in added.atoms().values() {
            editor
                .add_atom_site(residue, atom, AtomSiteMetadata::default())
                .unwrap();
        }
    }
    editor.add_instance(methane_definition).unwrap();
    let extended = editor.finish().unwrap();
    assert_eq!(
        (extended.definition_count(), extended.instance_count()),
        (2, 10)
    );
    let shared = extended
        .instances()
        .filter(|instance| std::ptr::eq(instance.molecule(), &*water))
        .count();
    assert_eq!(shared, 8);
    assert!(extended.instances().all(|instance| {
        instance.class_assignment()
            == source
                .instance(MoleculeInstanceId::new(
                    if instance.definition_id() == water_definition {
                        0
                    } else {
                        3
                    },
                ))
                .unwrap()
                .class_assignment()
    }));
    assert_eq!(
        extended.instances().last().unwrap().class_assignment(),
        kekule::topology::ClassAssignment::Explicit(MoleculeClass::Other)
    );

    // An edit of an added instance's chemistry gives it a definition of its
    // own, as it does a source instance.
    let mut editor = source.to_editor();
    let added = editor.add_instance(water_definition).unwrap();
    editor
        .replace_atom(*added.atoms().values().next().unwrap(), atom("S"))
        .unwrap();
    assert_eq!(editor.finish().unwrap().definition_count(), 3);

    // Structure editors take positions in the definition's atom order.
    let structure = Structure::new(source.clone(), Positions::zeros(source.atom_count())).unwrap();
    let mut editor = structure.to_editor();
    let atoms = water.atom_count();
    let error = editor
        .add_instance(water_definition, &Positions::zeros(atoms + 1))
        .unwrap_err();
    assert!(matches!(error, StructureError::Positions(_)), "{error}");
    let added = editor
        .add_instance(water_definition, &positions(&vec![7.0; atoms]))
        .unwrap();
    let first = *added.atoms().values().next().unwrap();
    assert_eq!(
        editor
            .position(first)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom()),
        Point3::new(7.0, 0.0, 0.0)
    );
    let extended = editor.finish().unwrap();
    assert_eq!(extended.topology().definition_count(), 2);

    // An editor with no source, or a definition its source lacks, refuses.
    let missing = kekule::topology::MoleculeDefinitionId::new(2);
    assert_eq!(
        TopologyEditor::new()
            .add_instance(water_definition)
            .unwrap_err(),
        TopologyEditError::InvalidSourceDefinition(water_definition)
    );
    let error = source.to_editor().add_instance(missing).unwrap_err();
    assert_eq!(error, TopologyEditError::InvalidSourceDefinition(missing));
    assert_eq!(
        error.to_string(),
        "Molecule definition 2 is not in the editor's source topology."
    );
}
