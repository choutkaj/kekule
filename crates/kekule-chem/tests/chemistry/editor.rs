use kekule_chem::perception::Perception;
use kekule_core::diagnostics::EditErrorKind;
use kekule_core::molecule::{Atom, Bond, BondOrder, Element, ImplicitHydrogens};
use kekule_core::properties::{PropertyColumn, PropertyKey, PropertyUnit, PropertyValue};
use kekule_core::stereo::{
    AxisOrientation, AxisStereo, DoubleBondOrientation, DoubleBondStereo, StereoCarrier,
    StereoElement, StereoElementKind, StereoGroup, StereoGroupId, StereoGroupKind,
    TetrahedralStereo,
};
use kekule_core::topology::{AtomIndex, BondIndex, RepeatedSeparation, Topology, TopologyEditor};

fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}
fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}
fn molecule(smiles: &str) -> Topology {
    kekule_chem::smiles::read(smiles, &Default::default())
        .unwrap()
        .topology
}
fn snapshot(editor: &TopologyEditor) -> String {
    format!("{editor:#?}")
}

#[test]
fn public_editor_builds_inspects_and_edits_without_a_molecule_view() {
    let mut editor = TopologyEditor::new();
    assert!(editor.is_empty());
    assert!(!editor.is_connected());
    let a = editor.add_atom(atom("C")).unwrap();
    let b = editor.add_atom(atom("O")).unwrap();
    assert_eq!(editor.connected_components(), vec![vec![a], vec![b]]);
    let bond = editor.add_bond(a, b, BondOrder::Single).unwrap();
    assert!(editor.is_connected());
    assert_eq!(editor.atom_ids().collect::<Vec<_>>(), vec![a, b]);
    assert_eq!(editor.bond_ids().collect::<Vec<_>>(), vec![bond]);
    assert_eq!(editor.atoms().count(), 2);
    assert_eq!(editor.bonds().count(), 1);
    assert_eq!(editor.neighbors(a).unwrap().collect::<Vec<_>>(), vec![b]);
    assert_eq!(editor.incident_bonds(b).unwrap().next().unwrap().0, bond);
    assert_eq!(editor.bond_between(a, b), Some(bond));
    editor.atom_mut(a).unwrap().set_formal_charge(1);
    assert_eq!(editor.formal_charge(), 1);
    assert_eq!(
        editor.replace_atom(a, atom("N")).unwrap().formal_charge(),
        1
    );
    editor.set_bond_order(bond, BondOrder::Double).unwrap();
    assert_eq!(editor.bond(bond).unwrap().order(), BondOrder::Double);
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("label"), PropertyValue::String("draft".into()))
        .unwrap();
    editor.validate().unwrap();
    let (published, _) = editor.finish().unwrap();
    let mut edited = published.edit();
    edited.atom_mut(a).unwrap().set_formal_charge(1);
    assert_eq!(published.atom(a).unwrap().formal_charge(), 0);
    // Owner properties follow a chemistry edit; only perception is dropped.
    assert_eq!(
        edited.properties().owner().get(&key("label")),
        Some(&PropertyValue::String("draft".into()))
    );
    let atom_pointer = published.atom(a).unwrap() as *const Atom;
    let moved = published.into_editor();
    assert_eq!(moved.atom(a).unwrap() as *const Atom, atom_pointer);
}

#[test]
fn rewiring_retains_ids_properties_and_checks_every_endpoint_before_mutation() {
    let mut editor = molecule("CCCC").into_editor();
    let ids = editor.atom_ids().collect::<Vec<_>>();
    let bonds = editor.bond_ids().collect::<Vec<_>>();
    editor
        .properties_mut()
        .bonds_mut()
        .set_value(key("score"), bonds[0], Some(PropertyValue::Int(3)))
        .unwrap();
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("label"), PropertyValue::Int(8))
        .unwrap();
    let before = snapshot(&editor);
    for replacement in [
        Bond::new(ids[0], ids[0], BondOrder::Single),
        Bond::new(ids[1], ids[2], BondOrder::Single),
        Bond::new(ids[0], AtomIndex::new(999), BondOrder::Single),
    ] {
        assert!(editor.replace_bond(bonds[0], replacement).is_err());
        assert_eq!(snapshot(&editor), before);
    }
    editor.set_bond_endpoints(bonds[0], ids[0], ids[3]).unwrap();
    assert_eq!(editor.bond_between(ids[0], ids[1]), None);
    assert_eq!(editor.bond_between(ids[0], ids[3]), Some(bonds[0]));
    assert_eq!(
        editor.neighbors(ids[0]).unwrap().collect::<Vec<_>>(),
        vec![ids[3]]
    );
    assert_eq!(
        editor.neighbors(ids[1]).unwrap().collect::<Vec<_>>(),
        vec![ids[2]]
    );
    assert_eq!(
        editor
            .properties()
            .bonds()
            .value(&key("score"), bonds[0])
            .unwrap(),
        Some(PropertyValue::Int(3))
    );
    assert_eq!(
        editor.properties().owner().get(&key("label")),
        Some(&PropertyValue::Int(8))
    );
    editor.validate().unwrap();
    editor.finish().unwrap();
}

#[test]
fn batch_deletion_is_atomic_and_retains_surviving_identity() {
    let mut editor = molecule("CCCC").into_editor();
    let ids = editor.atom_ids().collect::<Vec<_>>();
    let bonds = editor.bond_ids().collect::<Vec<_>>();
    let before = snapshot(&editor);
    assert!(editor.delete_atoms([ids[0], AtomIndex::new(999)]).is_err());
    assert!(editor
        .delete_bonds([bonds[0], BondIndex::new(999)])
        .is_err());
    assert!(editor.retain_atoms([ids[0], AtomIndex::new(999)]).is_err());
    assert_eq!(snapshot(&editor), before);
    assert_eq!(editor.delete_bonds([bonds[0], bonds[0]]).unwrap().len(), 1);
    assert_eq!(editor.delete_atoms([ids[0], ids[0]]).unwrap().len(), 1);
    assert_eq!(editor.retain_atoms([ids[2], ids[3]]).unwrap().len(), 1);
    assert_eq!(editor.atom_ids().collect::<Vec<_>>(), ids[2..]);
    assert_eq!(editor.bond_ids().collect::<Vec<_>>(), vec![bonds[2]]);
    editor.validate().unwrap();
    editor.clear();
    assert!(editor.is_empty());
    assert_eq!(editor.bond_count(), 0);
    // Draft slots are never reused: an atom added after clearing takes the
    // next index.
    assert_eq!(editor.add_atom(atom("O")).unwrap(), AtomIndex::new(4));
}

#[test]
fn property_tables_use_atom_id_rows_and_batches_preserve_state_on_error() {
    let mut editor = molecule("CCC").into_editor();
    let ids = editor.atom_ids().collect::<Vec<_>>();
    let bond = editor.bond_ids().last().unwrap();
    editor.delete_atom(ids[0]).unwrap();
    // Draft rows are allocated atom IDs: a deleted atom keeps its row, which
    // must stay missing.
    assert_eq!(
        editor
            .properties_mut()
            .atoms_mut()
            .insert(
                key("length"),
                PropertyColumn::Real {
                    unit: PropertyUnit::Angstrom,
                    values: vec![Some(0.0), Some(1.0), Some(2.0)],
                },
            )
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::RemovedRow {
            index: ids[0].index()
        })
    );
    editor
        .properties_mut()
        .atoms_mut()
        .insert(
            key("length"),
            PropertyColumn::Real {
                unit: PropertyUnit::Angstrom,
                values: vec![None, Some(1.0), Some(2.0)],
            },
        )
        .unwrap();
    // Reading a deleted atom's row fails as writing a value to it does.
    assert_eq!(
        editor
            .properties()
            .atoms()
            .value(&key("length"), ids[0])
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::RemovedRow {
            index: ids[0].index()
        })
    );
    assert_eq!(
        editor
            .properties()
            .atoms()
            .value(&key("length"), ids[1])
            .unwrap(),
        Some(PropertyValue::real(1.0, PropertyUnit::Angstrom).unwrap())
    );
    assert_eq!(
        editor
            .properties_mut()
            .atoms_mut()
            .set_value(
                key("length"),
                ids[0],
                Some(PropertyValue::real(1.0, PropertyUnit::Angstrom).unwrap())
            )
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::RemovedRow {
            index: ids[0].index()
        })
    );
    editor
        .properties_mut()
        .bonds_mut()
        .insert(key("score"), PropertyColumn::Int(vec![None, Some(4)]))
        .unwrap();
    assert_eq!(
        editor
            .properties()
            .bonds()
            .value(&key("score"), bond)
            .unwrap(),
        Some(PropertyValue::Int(4))
    );
    let before = snapshot(&editor);
    assert!(editor
        .properties_mut()
        .atoms_mut()
        .insert(key("length"), PropertyColumn::Int(vec![Some(1)]))
        .is_err());
    assert!(editor
        .properties_mut()
        .atoms_mut()
        .set_values(
            key("length"),
            [
                (
                    ids[1],
                    Some(PropertyValue::real(2.0, PropertyUnit::Angstrom).unwrap())
                ),
                (
                    ids[2],
                    Some(PropertyValue::real(3.0, PropertyUnit::Kelvin).unwrap())
                )
            ]
        )
        .is_err());
    assert!(editor
        .properties_mut()
        .atoms_mut()
        .set_values(
            key("x"),
            [
                (ids[1], Some(PropertyValue::Int(2))),
                (ids[0], Some(PropertyValue::Int(3)))
            ]
        )
        .is_err());
    assert!(editor
        .properties_mut()
        .bonds_mut()
        .set_values(
            key("x"),
            [
                (bond, Some(PropertyValue::Int(2))),
                (BondIndex::new(999), None)
            ]
        )
        .is_err());
    assert_eq!(snapshot(&editor), before);
    editor
        .properties_mut()
        .atoms_mut()
        .set_values(
            key("length"),
            [(
                ids[1],
                Some(PropertyValue::real(0.5, PropertyUnit::Nanometer).unwrap()),
            )],
        )
        .unwrap();
    assert_eq!(
        editor
            .properties()
            .atoms()
            .value(&key("length"), ids[1])
            .unwrap(),
        Some(PropertyValue::real(5.0, PropertyUnit::Angstrom).unwrap())
    );
    editor
        .properties_mut()
        .bonds_mut()
        .set_values(key("score"), [(bond, Some(PropertyValue::Int(7)))])
        .unwrap();
    assert_eq!(
        editor
            .properties_mut()
            .bonds_mut()
            .remove(&key("score"))
            .unwrap()
            .value(bond.index())
            .unwrap(),
        Some(PropertyValue::Int(7))
    );
    assert!(editor
        .properties_mut()
        .atoms_mut()
        .remove(&key("length"))
        .is_some());
    editor.finish().unwrap();
}

fn grouped_fragment() -> Topology {
    let mut editor = molecule("F[C@](Cl)(Br)I").into_editor();
    let stereo = editor.stereo_element_ids().next().unwrap();
    editor
        .add_stereo_group(StereoGroup::new(StereoGroupKind::And, vec![stereo]))
        .unwrap();
    let atom = editor.atom_ids().next().unwrap();
    let bond = editor.bond_ids().next().unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(key("tag"), atom, Some(PropertyValue::Int(5)))
        .unwrap();
    editor
        .properties_mut()
        .bonds_mut()
        .set_value(key("tag"), bond, Some(PropertyValue::Int(6)))
        .unwrap();
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("source"), PropertyValue::Int(9))
        .unwrap();
    editor.finish().unwrap().0
}

/// The stereo element of `editor` whose focus is `kind`'s focus carried
/// through `map`.
fn appended_element(
    editor: &TopologyEditor,
    map: &kekule_core::topology::EditMap,
    kind: &StereoElementKind,
) -> kekule_core::stereo::StereoElementId {
    let found = editor
        .stereo_elements()
        .find(|(_, element)| match (kind, &element.kind) {
            (StereoElementKind::Tetrahedral(old), StereoElementKind::Tetrahedral(new)) => {
                map.atom(old.center) == Some(new.center)
            }
            (StereoElementKind::DoubleBond(old), StereoElementKind::DoubleBond(new)) => {
                map.bond(old.bond) == Some(new.bond)
            }
            (StereoElementKind::Axis(old), StereoElementKind::Axis(new)) => {
                map.bond(old.axis) == Some(new.axis)
            }
            _ => false,
        });
    found.expect("the appended copy").0
}

#[test]
fn append_preserves_fragment_stereo_groups_and_entity_properties() {
    let source = grouped_fragment();
    let mut editor = molecule("C").into_editor();
    let existing = editor.atom_ids().next().unwrap();
    let map = editor.append(&source).unwrap();
    assert_eq!(editor.connected_components().len(), 2);
    assert_eq!(map.atoms().iter().flatten().count(), source.atom_count());
    assert_eq!(map.bonds().iter().flatten().count(), source.bond_count());
    let old_atom = source.atom_ids().next().unwrap();
    let new_atom = map.atom(old_atom).unwrap();
    assert_eq!(
        editor
            .properties()
            .atoms()
            .value(&key("tag"), new_atom)
            .unwrap(),
        Some(PropertyValue::Int(5))
    );
    let old_bond = source.bond_ids().next().unwrap();
    assert_eq!(
        editor
            .properties()
            .bonds()
            .value(&key("tag"), map.bond(old_bond).unwrap())
            .unwrap(),
        Some(PropertyValue::Int(6))
    );
    let (_, old_element) = source.stereo_elements().next().unwrap();
    let new_id = appended_element(&editor, &map, &old_element.kind);
    let new_element = editor.stereo_element(new_id).unwrap();
    let old_group = old_element.group().unwrap();
    let new_group = new_element.group().unwrap();
    assert_eq!(
        editor.stereo_group(new_group).unwrap().kind,
        source.stereo_group(old_group).unwrap().kind
    );
    assert_eq!(
        editor.stereo_group(new_group).unwrap().members,
        vec![new_id]
    );
    let StereoElementKind::Tetrahedral(old) = &old_element.kind else {
        panic!("tetrahedral fixture")
    };
    let StereoElementKind::Tetrahedral(new) = &new_element.kind else {
        panic!("tetrahedral copy")
    };
    assert_eq!(Some(new.center), map.atom(old.center));
    assert_eq!(new.orientation, old.orientation);
    assert_eq!(
        new.carriers.to_vec(),
        old.carriers
            .iter()
            .map(|c| match c {
                StereoCarrier::Atom(id) => StereoCarrier::Atom(map.atom(*id).unwrap()),
                other => *other,
            })
            .collect::<Vec<_>>()
    );
    assert!(editor.properties().owner().get(&key("source")).is_none());
    editor
        .add_bond(existing, new_atom, BondOrder::Single)
        .unwrap();
    editor.finish().unwrap();
}

#[test]
fn append_conflicts_roll_back_graph_properties_and_id_allocation() {
    let mut editor = molecule("C").into_editor();
    let id = editor.atom_ids().next().unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(key("tag"), id, Some(PropertyValue::String("text".into())))
        .unwrap();
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("label"), PropertyValue::Int(4))
        .unwrap();
    let before = snapshot(&editor);
    assert!(editor.append(&grouped_fragment()).is_err());
    assert_eq!(snapshot(&editor), before);
    assert_eq!(editor.add_atom(atom("C")).unwrap(), AtomIndex::new(1));
}

#[test]
fn append_remaps_double_bond_and_axis_stereo_across_sparse_ids() {
    let mut source = molecule("F/C=C/C=C").into_editor();
    let atoms = source.atom_ids().collect::<Vec<_>>();
    let focus = source.bond_between(atoms[2], atoms[3]).unwrap();
    let double = source.stereo_element_ids().next().unwrap();
    let axis = source
        .add_stereo_element(StereoElement::new(StereoElementKind::Axis(
            AxisStereo::new(
                focus,
                [StereoCarrier::Atom(atoms[1]), StereoCarrier::Atom(atoms[4])],
                Some(AxisOrientation::Clockwise),
            ),
        )))
        .unwrap();
    let removed = source.add_atom(atom("H")).unwrap();
    source.delete_atom(removed).unwrap();
    let (source, _) = source.finish().unwrap();
    // The target's draft has a deleted slot before the appended atoms.
    let mut target = molecule("CC").into_editor();
    target.delete_atom(AtomIndex::new(0)).unwrap();
    let map = target.append(&source).unwrap();
    assert_eq!(map.atom(removed), None);
    assert_eq!(map.atoms().len(), 5);
    assert_eq!(map.atom(atoms[0]), Some(AtomIndex::new(2)));
    let atom = |old: AtomIndex| map.atom(old).unwrap();
    for id in [double, axis] {
        let old = &source.stereo_element(id).unwrap().kind;
        let new = &target
            .stereo_element(appended_element(&target, &map, old))
            .unwrap()
            .kind;
        match (old, new) {
            (StereoElementKind::DoubleBond(old), StereoElementKind::DoubleBond(new)) => {
                assert_eq!(Some(new.bond), map.bond(old.bond));
                assert_eq!(new.left, atom(old.left));
                assert_eq!(new.right, atom(old.right));
                assert_eq!(new.left_carrier, StereoCarrier::Atom(atom(atoms[0])));
                assert_eq!(new.right_carrier, StereoCarrier::Atom(atom(atoms[3])));
                assert_eq!(new.orientation, old.orientation);
            }
            (StereoElementKind::Axis(old), StereoElementKind::Axis(new)) => {
                assert_eq!(Some(new.axis), map.bond(old.axis));
                assert_eq!(
                    new.carriers,
                    [
                        StereoCarrier::Atom(atom(atoms[1])),
                        StereoCarrier::Atom(atom(atoms[4]))
                    ]
                );
                assert_eq!(new.orientation, old.orientation);
            }
            _ => panic!("stereo kind changed during append"),
        }
    }
    target
        .add_bond(AtomIndex::new(1), atom(atoms[0]), BondOrder::Single)
        .unwrap();
    target.finish().unwrap();
}

#[test]
fn property_no_op_and_chemistry_edits_keep_properties() {
    let source = molecule("CC");
    let mut editor = source.into_editor();
    let id = editor.atom_ids().next().unwrap();
    let bond = editor.bond_ids().next().unwrap();
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("label"), PropertyValue::Int(7))
        .unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(key("tag"), id, Some(PropertyValue::Int(2)))
        .unwrap();
    editor
        .replace_atom(id, editor.atom(id).unwrap().clone())
        .unwrap();
    editor.set_bond_order(bond, BondOrder::Single).unwrap();
    assert_eq!(
        editor.properties().owner().get(&key("label")),
        Some(&PropertyValue::Int(7))
    );
    editor.set_bond_order(bond, BondOrder::Double).unwrap();
    // Owner properties survive a chemistry edit.
    assert_eq!(
        editor.properties().owner().get(&key("label")),
        Some(&PropertyValue::Int(7))
    );
    assert_eq!(
        editor.properties().atoms().value(&key("tag"), id).unwrap(),
        Some(PropertyValue::Int(2))
    );
}

#[test]
#[allow(clippy::forget_non_drop)] // Deliberately exercises the guard-forgetting contract.
fn forgetting_a_mutation_guard_keeps_owner_properties() {
    let mut source = molecule("CC");
    source
        .properties_mut()
        .owner_mut()
        .insert(key("identity"), PropertyValue::Int(7))
        .unwrap();
    let mut editor = source.into_editor();
    let id = editor.atom_ids().next().unwrap();
    let mut guard = editor.atom_mut(id).unwrap();
    guard.set_element(Element::from_symbol("N").unwrap());
    std::mem::forget(guard);
    // Owner properties survive a chemistry edit.
    assert_eq!(
        editor.properties().owner().get(&key("identity")),
        Some(&PropertyValue::Int(7))
    );
    let (published, _) = editor.finish().unwrap();
    assert_eq!(
        published.properties().owner().get(&key("identity")),
        Some(&PropertyValue::Int(7))
    );
}

#[test]
fn stereo_group_replacement_preserves_identity_and_rewiring_prunes_affected_stereo() {
    let mut editor = grouped_fragment().into_editor();
    let (id, group) = editor
        .stereo_groups()
        .next()
        .map(|(id, g)| (id, g.clone()))
        .unwrap();
    let before = snapshot(&editor);
    assert!(editor
        .replace_stereo_group(id, StereoGroup::new(StereoGroupKind::Or, vec![]))
        .is_err());
    assert_eq!(snapshot(&editor), before);
    editor
        .replace_stereo_group(
            id,
            StereoGroup::new(StereoGroupKind::Or, group.members.clone()),
        )
        .unwrap();
    assert_eq!(editor.stereo_group(id).unwrap().kind, StereoGroupKind::Or);
    assert_eq!(
        editor.stereo_element(group.members[0]).unwrap().group(),
        Some(id)
    );
    let StereoElementKind::Tetrahedral(original) = editor
        .stereo_element(group.members[0])
        .unwrap()
        .kind
        .clone()
    else {
        panic!("tetrahedral fixture")
    };
    // Turn the iodine ligand into a second, distinct tetrahedral center.
    // Both assertions then depend on their shared bond for the rewiring check.
    let center = editor.atom_ids().last().unwrap();
    editor.replace_atom(center, atom("C")).unwrap();
    let mut carriers = vec![StereoCarrier::Atom(original.center)];
    for symbol in ["F", "Cl", "Br"] {
        let ligand = editor.add_atom(atom(symbol)).unwrap();
        editor.add_bond(center, ligand, BondOrder::Single).unwrap();
        carriers.push(StereoCarrier::Atom(ligand));
    }
    let added = editor
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo::new(center, carriers.try_into().unwrap(), original.orientation),
        )))
        .unwrap();
    let before = snapshot(&editor);
    assert!(editor
        .replace_stereo_group(
            id,
            StereoGroup::new(StereoGroupKind::And, vec![added, added])
        )
        .is_err());
    assert_eq!(snapshot(&editor), before);
    editor
        .replace_stereo_group(id, StereoGroup::new(StereoGroupKind::And, vec![added]))
        .unwrap();
    assert_eq!(
        editor.stereo_element(group.members[0]).unwrap().group(),
        None
    );
    assert_eq!(editor.stereo_element(added).unwrap().group(), Some(id));
    let bond = editor.bond_between(original.center, center).unwrap();
    let other = editor.add_atom(atom("C")).unwrap();
    editor
        .set_bond_endpoints(bond, original.center, other)
        .unwrap();
    assert_eq!(editor.stereo_elements().count(), 0);
    assert_eq!(editor.stereo_groups().count(), 0);
}

/// A draft of chloric acid's unnormalized `Cl(=O)O` core, which
/// publication rejects, and its chlorine.
fn unnormalized_chlorine_draft() -> (TopologyEditor, AtomIndex) {
    let mut editor = TopologyEditor::new();
    let chlorine = editor.add_atom(atom("Cl")).unwrap();
    for order in [BondOrder::Double, BondOrder::Single] {
        let oxygen = editor.add_atom(atom("O")).unwrap();
        editor.add_bond(chlorine, oxygen, order).unwrap();
    }
    (editor, chlorine)
}

#[test]
fn failed_finish_returns_exact_draft_for_repair() {
    let (mut editor, chlorine) = unnormalized_chlorine_draft();
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("note"), PropertyValue::Int(3))
        .unwrap();
    let before = snapshot(&editor);
    assert!(editor.validate().is_err());
    assert_eq!(snapshot(&editor), before);
    let error = editor.finish().unwrap_err();
    assert_eq!(
        error.error().kind(),
        &EditErrorKind::UnnormalizedOxohalogen { atom: chlorine }
    );
    assert_eq!(snapshot(error.draft()), before);
    let mut editor = error.into_draft();
    assert_eq!(editor.normalize_oxohalogens(), [chlorine]);
    assert_eq!(editor.finish().unwrap().0.atom_count(), 3);
}

#[test]
fn publication_compacts_every_id_space_and_carries_annotations() {
    let mut source = molecule("[2H]C[C@@H](F)Cl |&1:2|");
    let tag = key("source_atom");
    for id in source.atom_ids().collect::<Vec<_>>() {
        source
            .properties_mut()
            .atoms_mut()
            .set_value(tag.clone(), id, Some(PropertyValue::Int(id.index() as i64)))
            .unwrap();
    }
    let element = source.stereo_element_ids().next().unwrap();
    let (group, _) = source.stereo_groups().next().unwrap();

    let mut editor = source.edit();
    // Leave deleted slots in every identifier space before the survivors.
    editor.delete_atom(AtomIndex::new(0)).unwrap();
    let kind = editor.remove_stereo_group(group).unwrap().kind;
    let regrouped = editor
        .add_stereo_group(StereoGroup::new(kind, vec![element]))
        .unwrap();
    assert_eq!(regrouped, StereoGroupId::new(1));
    let (published, ids) = editor.finish().unwrap();

    assert_eq!(ids.atom(AtomIndex::new(0)), None);
    assert_eq!(ids.bond(BondIndex::new(0)), None);
    for raw in 1..5 {
        assert_eq!(ids.atom(AtomIndex::new(raw)), Some(AtomIndex::new(raw - 1)));
    }
    assert_eq!(
        published.atom_ids().collect::<Vec<_>>(),
        (0..4).map(AtomIndex::new).collect::<Vec<_>>()
    );
    assert_eq!(
        published.bond_ids().collect::<Vec<_>>(),
        (0..3).map(BondIndex::new).collect::<Vec<_>>()
    );
    assert_eq!(published.properties().atoms().len(), published.atom_count());
    assert_eq!(published.properties().bonds().len(), published.bond_count());
    for (source_id, target) in ids.atoms().iter().enumerate() {
        let Some(target) = target else { continue };
        assert_eq!(
            published.properties().atoms().value(&tag, *target).unwrap(),
            Some(PropertyValue::Int(source_id as i64))
        );
    }
    let (element, stored) = published.stereo_elements().next().unwrap();
    assert_eq!(published.stereo_elements().count(), 1);
    let StereoElementKind::Tetrahedral(stereo) = &stored.kind else {
        panic!("tetrahedral stereo survives");
    };
    assert_eq!(stereo.center, AtomIndex::new(1));
    assert!(stereo
        .carriers
        .contains(&StereoCarrier::Atom(AtomIndex::new(0))));
    // Stereo groups are numbered densely too.
    assert_eq!(stored.group(), Some(StereoGroupId::new(0)));
    let groups = published.stereo_groups().collect::<Vec<_>>();
    assert_eq!(groups.len(), 1);
    assert_eq!(groups[0].0, StereoGroupId::new(0));
    assert_eq!(groups[0].1.members, vec![element]);
    // An unchanged draft publishes the identity and keeps the layout.
    let (again, identity) = published.edit().finish().unwrap();
    assert_eq!(identity.atoms().len(), published.atom_count());
    assert!(identity
        .atoms()
        .iter()
        .enumerate()
        .all(|(from, to)| *to == Some(AtomIndex::new(from as u32))));
    assert_eq!(again, published);
    assert!(again.shares_layout(&published));
}

#[test]
fn editor_publishes_empty_single_atom_and_disconnected_topologies() {
    let (empty, _) = TopologyEditor::new().finish().unwrap();
    assert_eq!(empty.atom_count(), 0);
    assert_eq!(empty.molecule_count(), 0);

    let mut single_atom = TopologyEditor::new();
    single_atom.add_atom(atom("He")).unwrap();
    let (single_atom, _) = single_atom.finish().unwrap();
    assert_eq!(single_atom.atom_count(), 1);
    assert_eq!(single_atom.molecule_count(), 1);

    let mut disconnected = TopologyEditor::new();
    disconnected.add_atom(atom("C")).unwrap();
    disconnected.add_atom(atom("O")).unwrap();
    let (disconnected, _) = disconnected.finish().unwrap();
    assert_eq!(disconnected.atom_count(), 2);
    assert_eq!(disconnected.molecule_count(), 2);
}

#[test]
fn editor_ids_are_stable_while_drafting_and_compact_on_publication() {
    let mut editor = TopologyEditor::new();
    let first = editor.add_atom(atom("C")).unwrap();
    let tombstone = editor.add_atom(atom("C")).unwrap();
    let last = editor.add_atom(atom("C")).unwrap();
    editor
        .add_bond(first, tombstone, BondOrder::Single)
        .unwrap();
    editor.add_bond(tombstone, last, BondOrder::Single).unwrap();
    editor.delete_atom(tombstone).unwrap();
    assert!(!editor.is_connected());
    // Draft IDs remain stable across deletion while the graph is edited.
    editor.add_bond(first, last, BondOrder::Single).unwrap();
    assert_eq!(last, AtomIndex::new(2));
    let (molecule, ids) = editor.finish().expect("the graph publishes");
    // Publication drops the deleted slot and renumbers survivors densely.
    assert_eq!(
        molecule.atom_ids().collect::<Vec<_>>(),
        [AtomIndex::new(0), AtomIndex::new(1)]
    );
    assert_eq!(ids.atom(first), Some(AtomIndex::new(0)));
    assert_eq!(ids.atom(tombstone), None);
    assert_eq!(ids.atom(last), Some(AtomIndex::new(1)));
}

#[test]
fn a_mutable_atom_guard_debugs_as_its_id_and_current_value() {
    let mut editor = TopologyEditor::new();
    let carbon = editor.add_atom(atom("C")).unwrap();
    let expected_atom = atom("C");
    assert_eq!(
        format!("{:?}", editor.atom_mut(carbon).unwrap()),
        format!("AtomMut {{ id: {carbon:?}, atom: {expected_atom:?}, .. }}")
    );
}

/// The formal charges and bond orders that `normalize_pnictogens` leaves, and
/// the atoms it reports.
fn normalized_pnictogens(
    smiles: &str,
    repeated: RepeatedSeparation,
) -> (Vec<i8>, Vec<BondOrder>, Vec<u32>) {
    let mut editor = kekule_chem::smiles::read(smiles, &Default::default())
        .unwrap()
        .topology
        .edit();
    let rewritten = editor.normalize_pnictogens(repeated);
    let (molecule, _) = editor.finish().unwrap();
    (
        molecule.atoms().map(|(_, a)| a.formal_charge()).collect(),
        molecule.bonds().map(|(_, bond)| bond.order()).collect(),
        rewritten.into_iter().map(|atom| atom.raw()).collect(),
    )
}

// Expected forms are read off RDKit 2026.03.3 `MolOps.cpp`.
#[test]
fn pentavalent_nitrogen_and_phosphorus_are_charge_separated() {
    use BondOrder::{Double, Single};
    for repeated in [RepeatedSeparation::Skip, RepeatedSeparation::LikeRdkit] {
        for (smiles, charges, orders, rewritten) in [
            // The first oxygen of a nitro group takes the charge.
            (
                "CN(=O)=O",
                vec![0, 1, -1, 0],
                vec![Single, Single, Double],
                vec![1],
            ),
            (
                "CN=N#N",
                vec![0, 0, 1, -1],
                vec![Single, Double, Double],
                vec![2],
            ),
            // Fixed hydrogens count.
            ("[NH](=O)=O", vec![1, -1, 0], vec![Single, Double], vec![0]),
            // The ylide bond of phosphorus stays double.
            (
                "CP(=O)=CC",
                vec![0, 1, -1, 0, 0],
                vec![Single, Single, Double, Single],
                vec![1],
            ),
            // Not a phosphate, a terminal ylide or a charged nitrogen.
            (
                "CP(=O)(O)O",
                vec![0; 5],
                vec![Single, Double, Single, Single],
                vec![],
            ),
            ("CP(=O)=C", vec![0; 4], vec![Single, Double, Double], vec![]),
            (
                "C[N+](=O)[O-]",
                vec![0, 1, 0, -1],
                vec![Single, Double, Single],
                vec![],
            ),
        ] {
            assert_eq!(
                normalized_pnictogens(smiles, repeated),
                (charges, orders, rewritten),
                "{smiles} {repeated:?}"
            );
        }
    }
}

#[test]
fn a_nitrogen_with_both_oxygen_and_nitrogen_is_separated_as_asked() {
    use BondOrder::{Double, Single, Triple};
    assert_eq!(
        normalized_pnictogens("O=N#N", RepeatedSeparation::Skip),
        (vec![-1, 1, 0], vec![Single, Triple], vec![1])
    );
    assert_eq!(
        normalized_pnictogens("O=N#N", RepeatedSeparation::LikeRdkit),
        (vec![-1, 1, -1], vec![Single, Double], vec![1])
    );
}

#[test]
fn disconnected_drafts_publish_one_molecule_per_component() {
    let mut editor = TopologyEditor::new();
    editor.add_atom(atom("C")).unwrap();
    editor.add_atom(atom("C")).unwrap();
    let (topology, _) = editor.finish().unwrap();
    assert_eq!(topology.molecule_count(), 2);
    assert!(!topology.is_connected());
}

#[test]
fn deleting_a_bridge_splits_the_edit_and_leaves_the_source_unchanged() {
    let mut builder = TopologyEditor::new();
    let a = builder.add_atom(atom("C")).unwrap();
    let b = builder.add_atom(atom("C")).unwrap();
    let c = builder.add_atom(atom("C")).unwrap();
    let ab = builder.add_bond(a, b, BondOrder::Single).unwrap();
    builder.add_bond(b, c, BondOrder::Single).unwrap();
    let (source, _) = builder.finish().unwrap();
    let before = source.clone();

    let mut editor = source.edit();
    editor.delete_bond(ab).unwrap();
    let (split, _) = editor.clone().finish().unwrap();
    assert_eq!(split.molecule_count(), 2);
    // Reconnecting through another edge before finishing leaves one molecule.
    editor.add_bond(a, c, BondOrder::Single).unwrap();
    let (rejoined, _) = editor.finish().unwrap();
    assert_eq!(rejoined.molecule_count(), 1);
    assert_eq!(source, before);
    assert!(!rejoined.shares_layout(&source));
}

#[test]
fn canonical_bond_order_rewriting_prunes_obsolete_stereo_focus() {
    let mut editor = TopologyEditor::new();
    let chlorine = editor.add_atom(atom("Cl")).unwrap();
    // The oxo oxygen's fixed hydrogen lets the stereo name an implicit one.
    let oxo = editor
        .add_atom(atom("O").with_hydrogens(ImplicitHydrogens::Fixed(1)))
        .unwrap();
    let hydroxyl = editor.add_atom(atom("O")).unwrap();
    let bond = editor.add_bond(chlorine, oxo, BondOrder::Double).unwrap();
    editor
        .add_bond(chlorine, hydroxyl, BondOrder::Single)
        .unwrap();
    editor
        .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo::new(
                bond,
                [chlorine, oxo],
                [
                    StereoCarrier::Atom(hydroxyl),
                    StereoCarrier::ImplicitHydrogen,
                ],
                None,
            ),
        )))
        .unwrap();
    assert_eq!(editor.normalize_oxohalogens(), [chlorine]);
    let (topology, _) = editor.finish().unwrap();
    assert_eq!(topology.bond(bond).unwrap().order(), BondOrder::Single);
    assert_eq!(topology.stereo_elements().count(), 0);
}

#[test]
fn explicit_normalization_publishes_canonical_hypervalent_representation() {
    let mut builder = TopologyEditor::new();
    let chlorine = builder.add_atom(atom("Cl")).unwrap();
    let oxo = builder.add_atom(atom("O")).unwrap();
    let hydroxyl = builder.add_atom(atom("O")).unwrap();
    builder.add_bond(chlorine, oxo, BondOrder::Double).unwrap();
    builder
        .add_bond(chlorine, hydroxyl, BondOrder::Single)
        .unwrap();

    let before = builder.clone();
    assert_eq!(
        builder.validate().map_err(|error| error.kind().clone()),
        Err(EditErrorKind::UnnormalizedOxohalogen { atom: chlorine })
    );
    assert_eq!(builder, before, "validation never rewrites chemistry");
    let error = builder.finish().unwrap_err();
    assert_eq!(
        error.error().kind(),
        &EditErrorKind::UnnormalizedOxohalogen { atom: chlorine }
    );
    let mut builder = error.into_draft();
    assert_eq!(builder, before);
    assert_eq!(builder.normalize_oxohalogens(), [chlorine]);
    assert!(
        builder.normalize_oxohalogens().is_empty(),
        "normalization is idempotent"
    );
    let (topology, _) = builder.finish().unwrap();

    assert_eq!(topology.atom(chlorine).unwrap().formal_charge(), 1);
    assert_eq!(topology.atom(oxo).unwrap().formal_charge(), -1);
    let oxo_bond = topology.bond_between(chlorine, oxo).unwrap();
    assert_eq!(topology.bond(oxo_bond).unwrap().order(), BondOrder::Single);
}

#[test]
fn editor_rejects_unnormalized_oxohalogen_edits_until_normalized() {
    let mut builder = TopologyEditor::new();
    let chlorine = builder.add_atom(atom("Cl")).unwrap();
    let hydroxyl = builder.add_atom(atom("O")).unwrap();
    builder
        .add_bond(chlorine, hydroxyl, BondOrder::Single)
        .unwrap();
    let (topology, _) = builder.finish().unwrap();

    let mut editor = topology.edit();
    let oxo = editor.add_atom(atom("O")).unwrap();
    editor.add_bond(chlorine, oxo, BondOrder::Double).unwrap();
    assert!(matches!(
        editor.validate().map_err(|error| error.kind().clone()),
        Err(EditErrorKind::UnnormalizedOxohalogen { .. })
    ));
    editor.normalize_oxohalogens();
    let (topology, _) = editor.finish().unwrap();

    assert_eq!(topology.atom(chlorine).unwrap().formal_charge(), 1);
    assert_eq!(topology.atom(oxo).unwrap().formal_charge(), -1);
    let oxo_bond = topology.bond_between(chlorine, oxo).unwrap();
    assert_eq!(topology.bond(oxo_bond).unwrap().order(), BondOrder::Single);
}

#[test]
fn explicit_normalization_covers_direct_bond_order_changes() {
    let mut builder = TopologyEditor::new();
    let chlorine = builder.add_atom(atom("Cl")).unwrap();
    let anchor = builder.add_atom(atom("O")).unwrap();
    let oxo = builder.add_atom(atom("O")).unwrap();
    builder
        .add_bond(chlorine, anchor, BondOrder::Single)
        .unwrap();
    let oxo_bond = builder.add_bond(chlorine, oxo, BondOrder::Single).unwrap();
    let (topology, _) = builder.finish().unwrap();

    let mut editor = topology.edit();
    editor.set_bond_order(oxo_bond, BondOrder::Double).unwrap();
    assert_eq!(editor.normalize_oxohalogens(), [chlorine]);
    let (topology, _) = editor.finish().unwrap();

    assert_eq!(topology.atom(chlorine).unwrap().formal_charge(), 1);
    assert_eq!(topology.atom(oxo).unwrap().formal_charge(), -1);
    assert_eq!(topology.bond(oxo_bond).unwrap().order(), BondOrder::Single);
}

#[test]
fn editor_recanonicalizes_stereo_references_after_topology_changes() {
    let mut builder = TopologyEditor::new();
    let left = builder.add_atom(atom("C")).unwrap();
    let right = builder.add_atom(atom("C")).unwrap();
    let hydrogen = builder.add_atom(atom("H")).unwrap();
    let chlorine = builder.add_atom(atom("Cl")).unwrap();
    let bromine = builder.add_atom(atom("Br")).unwrap();
    let double_bond = builder.add_bond(left, right, BondOrder::Double).unwrap();
    builder.add_bond(left, hydrogen, BondOrder::Single).unwrap();
    builder
        .add_bond(right, chlorine, BondOrder::Single)
        .unwrap();
    builder.add_bond(right, bromine, BondOrder::Single).unwrap();
    builder
        .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo::new(
                double_bond,
                [left, right],
                [StereoCarrier::Atom(hydrogen), StereoCarrier::Atom(chlorine)],
                Some(DoubleBondOrientation::Together),
            ),
        )))
        .unwrap();
    let (topology, _) = builder.finish().unwrap();

    let mut editor = topology.edit();
    let fluorine = editor.add_atom(atom("F")).unwrap();
    editor.add_bond(left, fluorine, BondOrder::Single).unwrap();
    let (topology, _) = editor.finish().unwrap();

    let (_, element) = topology.stereo_elements().next().unwrap();
    let StereoElementKind::DoubleBond(stereo) = &element.kind else {
        panic!("expected double-bond stereo");
    };
    assert_eq!(stereo.left_carrier, StereoCarrier::Atom(fluorine));
    assert_eq!(stereo.right_carrier, StereoCarrier::Atom(chlorine));
    assert_eq!(stereo.orientation, Some(DoubleBondOrientation::Opposite));
}

#[test]
fn editor_publication_leaves_out_of_model_oxohalogens_for_valence_validation() {
    let mut builder = TopologyEditor::new();
    let chlorine = builder.add_atom(atom("Cl")).unwrap();
    let anchor = builder.add_atom(atom("O")).unwrap();
    builder
        .add_bond(chlorine, anchor, BondOrder::Single)
        .unwrap();
    let mut oxo_bonds = Vec::new();
    for _ in 0..128 {
        let oxygen = builder.add_atom(atom("O")).unwrap();
        oxo_bonds.push(
            builder
                .add_bond(chlorine, oxygen, BondOrder::Single)
                .unwrap(),
        );
    }
    let (topology, _) = builder.finish().unwrap();
    let before = topology.clone();

    let mut editor = topology.edit();
    for &bond in &oxo_bonds {
        editor.set_bond_order(bond, BondOrder::Double).unwrap();
    }
    let (edited, _) = editor
        .finish()
        .expect("publication does not validate valence");
    assert_eq!(edited.atom(chlorine).unwrap().formal_charge(), 0);
    assert!(oxo_bonds
        .iter()
        .all(|&bond| edited.bond(bond).unwrap().order() == BondOrder::Double));
    assert!(
        Perception::of(&edited).is_err(),
        "valence must reject this graph"
    );
    assert_eq!(topology, before);
}

#[test]
fn atom_and_bond_properties_follow_stable_ids_across_tombstones() {
    let mut molecule = TopologyEditor::new();
    let first = molecule.add_atom(atom("C")).unwrap();
    let removed = molecule.add_atom(atom("C")).unwrap();
    let last = molecule.add_atom(atom("O")).unwrap();
    let removed_bond = molecule
        .add_bond(first, removed, BondOrder::Single)
        .unwrap();
    let retained_bond = molecule.add_bond(first, last, BondOrder::Double).unwrap();
    let tag = PropertyKey::new("tag").unwrap();
    molecule
        .properties_mut()
        .atoms_mut()
        .set_value(tag.clone(), last, Some(PropertyValue::Int(3)))
        .unwrap();
    molecule
        .properties_mut()
        .bonds_mut()
        .set_value(
            tag.clone(),
            retained_bond,
            Some(PropertyValue::String("retained".into())),
        )
        .unwrap();
    molecule.delete_bond(removed_bond).unwrap();
    molecule.delete_atom(removed).unwrap();

    assert!(molecule
        .properties_mut()
        .atoms_mut()
        .set_value(tag.clone(), removed, Some(PropertyValue::Int(9)))
        .is_err());
    assert!(molecule
        .properties_mut()
        .bonds_mut()
        .set_value(tag.clone(), removed_bond, Some(PropertyValue::Int(9)))
        .is_err());
    assert_eq!(
        molecule
            .properties()
            .atoms()
            .row_has_data(removed)
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::RemovedRow {
            index: removed.index()
        })
    );
    assert_eq!(
        molecule
            .properties()
            .bonds()
            .row_has_data(removed_bond)
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::RemovedRow {
            index: removed_bond.index()
        })
    );

    assert_eq!(
        molecule.properties().atoms().value(&tag, last).unwrap(),
        Some(PropertyValue::Int(3))
    );
    assert_eq!(
        molecule
            .properties()
            .bonds()
            .value(&tag, retained_bond)
            .unwrap(),
        Some(PropertyValue::String("retained".into()))
    );
}
