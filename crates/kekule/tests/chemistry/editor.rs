use kekule::molecule::*;
use kekule::perception::Perception;
use kekule::properties::{PropertyColumn, PropertyError, PropertyKey, PropertyUnit, PropertyValue};
use kekule::stereo::{
    AxisOrientation, AxisStereo, StereoCarrier, StereoElement, StereoElementKind, StereoGroup,
    StereoGroupId, StereoGroupKind, TetrahedralStereo,
};

fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}
fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}
fn molecule(smiles: &str) -> Molecule {
    kekule::smiles::to_molecules(smiles).unwrap().pop().unwrap()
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
    editor.bond_mut(bond).unwrap().set_order(BondOrder::Double);
    assert_eq!(editor.bond(bond).unwrap().order(), BondOrder::Double);
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("label"), PropertyValue::String("draft".into()))
        .unwrap();
    editor.validate().unwrap();
    let published = editor.finish().unwrap();
    let mut edited = published.to_editor();
    edited.atom_mut(a).unwrap().set_formal_charge(1);
    assert_eq!(published.atom(a).unwrap().formal_charge(), 0);
    assert!(edited.properties().owner().get(&key("label")).is_none());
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
    assert!(editor.properties().owner().is_empty());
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
    assert!(editor.delete_bonds([bonds[0], BondIndex::new(999)]).is_err());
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
    assert_eq!(editor.add_atom(atom("O")).unwrap(), AtomIndex::new(0));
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
        editor.properties_mut().atoms_mut().insert(
            key("length"),
            PropertyColumn::Real {
                unit: PropertyUnit::Angstrom,
                values: vec![Some(0.0), Some(1.0), Some(2.0)],
            },
        ),
        Err(PropertyError::RemovedRow {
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
    assert_eq!(
        editor
            .properties()
            .atoms()
            .value(&key("length"), ids[0])
            .unwrap(),
        None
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
        editor.properties_mut().atoms_mut().set_value(
            key("length"),
            ids[0],
            Some(PropertyValue::real(1.0, PropertyUnit::Angstrom).unwrap())
        ),
        Err(PropertyError::RemovedRow {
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

fn grouped_fragment() -> Molecule {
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
    editor.finish().unwrap()
}

#[test]
fn append_preserves_fragment_stereo_groups_and_entity_properties() {
    let source = grouped_fragment();
    let mut editor = molecule("C").into_editor();
    let existing = editor.atom_ids().next().unwrap();
    let map = editor.append_molecule(&source).unwrap();
    assert_eq!(editor.connected_components().len(), 2);
    assert_eq!(map.atoms().len(), source.atom_count());
    assert_eq!(map.bonds().len(), source.bond_count());
    let old_atom = source.atom_ids().next().unwrap();
    assert_eq!(
        editor
            .properties()
            .atoms()
            .value(&key("tag"), map.atoms()[&old_atom])
            .unwrap(),
        Some(PropertyValue::Int(5))
    );
    let old_bond = source.bond_ids().next().unwrap();
    assert_eq!(
        editor
            .properties()
            .bonds()
            .value(&key("tag"), map.bonds()[&old_bond])
            .unwrap(),
        Some(PropertyValue::Int(6))
    );
    let (old_id, old_element) = source.stereo_elements().next().unwrap();
    let new_element = editor
        .stereo_element(map.stereo_elements()[&old_id])
        .unwrap();
    let old_group = old_element.group().unwrap();
    let new_group = map.stereo_groups()[&old_group];
    assert_eq!(new_element.group(), Some(new_group));
    assert_eq!(
        editor.stereo_group(new_group).unwrap().members,
        vec![map.stereo_elements()[&old_id]]
    );
    let StereoElementKind::Tetrahedral(old) = &old_element.kind else {
        panic!("tetrahedral fixture")
    };
    let StereoElementKind::Tetrahedral(new) = &new_element.kind else {
        panic!("tetrahedral copy")
    };
    assert_eq!(new.center, map.atoms()[&old.center]);
    assert_eq!(new.orientation, old.orientation);
    assert_eq!(
        new.carriers.to_vec(),
        old.carriers
            .iter()
            .map(|c| match c {
                StereoCarrier::Atom(id) => StereoCarrier::Atom(map.atoms()[id]),
                other => *other,
            })
            .collect::<Vec<_>>()
    );
    assert!(editor.properties().owner().get(&key("source")).is_none());
    editor
        .add_bond(existing, map.atoms()[&old_atom], BondOrder::Single)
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
    assert!(editor.append_molecule(&grouped_fragment()).is_err());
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
    let source = source.finish().unwrap();
    let mut target = molecule("CC").into_editor();
    target.delete_atom(AtomIndex::new(0)).unwrap();
    let map = target.append_molecule(&source).unwrap();
    assert!(!map.atoms().contains_key(&removed));
    assert_eq!(map.atoms().len(), 5);
    for id in [double, axis] {
        let old = &source.stereo_element(id).unwrap().kind;
        let new = &target
            .stereo_element(map.stereo_elements()[&id])
            .unwrap()
            .kind;
        match (old, new) {
            (StereoElementKind::DoubleBond(old), StereoElementKind::DoubleBond(new)) => {
                assert_eq!(new.bond, map.bonds()[&old.bond]);
                assert_eq!(new.left, map.atoms()[&old.left]);
                assert_eq!(new.right, map.atoms()[&old.right]);
                assert_eq!(
                    new.left_carrier,
                    StereoCarrier::Atom(map.atoms()[&atoms[0]])
                );
                assert_eq!(
                    new.right_carrier,
                    StereoCarrier::Atom(map.atoms()[&atoms[3]])
                );
                assert_eq!(new.orientation, old.orientation);
            }
            (StereoElementKind::Axis(old), StereoElementKind::Axis(new)) => {
                assert_eq!(new.axis, map.bonds()[&old.axis]);
                assert_eq!(
                    new.carriers,
                    [
                        StereoCarrier::Atom(map.atoms()[&atoms[1]]),
                        StereoCarrier::Atom(map.atoms()[&atoms[4]])
                    ]
                );
                assert_eq!(new.orientation, old.orientation);
            }
            _ => panic!("stereo kind changed during append"),
        }
    }
    target
        .add_bond(AtomIndex::new(1), map.atoms()[&atoms[0]], BondOrder::Single)
        .unwrap();
    target.finish().unwrap();
}

#[test]
fn property_and_no_op_edits_preserve_perception_but_chemistry_changes_clear_it() {
    let mut source = molecule("CC");
    source.perceive().unwrap();
    let cached = source.perception().clone();
    assert_ne!(cached, Perception::default());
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
    assert_eq!(editor.perception(), &cached);
    assert_eq!(
        editor.properties().owner().get(&key("label")),
        Some(&PropertyValue::Int(7))
    );
    editor.set_bond_order(bond, BondOrder::Double).unwrap();
    assert_eq!(editor.perception(), &Perception::default());
    assert!(editor.properties().owner().is_empty());
    assert_eq!(
        editor.properties().atoms().value(&key("tag"), id).unwrap(),
        Some(PropertyValue::Int(2))
    );
}

#[test]
#[allow(clippy::forget_non_drop)] // Deliberately exercises the guard-forgetting contract.
fn forgetting_mutation_guards_cannot_preserve_stale_annotations() {
    for change_atom in [true, false] {
        let mut source = molecule("CC");
        source.perceive().unwrap();
        source
            .properties_mut()
            .owner_mut()
            .insert(key("identity"), PropertyValue::Int(7))
            .unwrap();
        let mut editor = source.into_editor();
        if change_atom {
            let id = editor.atom_ids().next().unwrap();
            let mut guard = editor.atom_mut(id).unwrap();
            guard.set_element(Element::from_symbol("N").unwrap());
            std::mem::forget(guard);
        } else {
            let id = editor.bond_ids().next().unwrap();
            let mut guard = editor.bond_mut(id).unwrap();
            guard.set_order(BondOrder::Double);
            std::mem::forget(guard);
        }
        assert_eq!(editor.perception(), &Perception::default());
        assert!(editor.properties().owner().is_empty());
        assert!(editor.finish().unwrap().properties().owner().is_empty());
    }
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

#[test]
fn failed_finish_returns_exact_draft_for_repair() {
    let mut editor = TopologyEditor::new();
    let a = editor.add_atom(atom("C")).unwrap();
    let b = editor.add_atom(atom("O")).unwrap();
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("note"), PropertyValue::Int(3))
        .unwrap();
    let before = snapshot(&editor);
    assert!(editor.validate().is_err());
    assert_eq!(snapshot(&editor), before);
    let error = editor.try_finish().unwrap_err();
    assert!(matches!(
        error.error(),
        TopologyEditError::Disconnected { .. }
    ));
    assert_eq!(snapshot(error.draft()), before);
    let mut editor = error.into_draft();
    editor.add_bond(a, b, BondOrder::Single).unwrap();
    assert_eq!(editor.try_finish().unwrap().atom_count(), 2);
}

#[test]
fn publication_compacts_every_id_space_and_carries_annotations() {
    let mut source = molecule("[2H]C[C@@H](F)Cl |&1:2|");
    source.perceive().unwrap();
    let tag = key("source_atom");
    for id in source.atom_ids().collect::<Vec<_>>() {
        source
            .properties_mut()
            .atoms_mut()
            .set_value(tag.clone(), id, Some(PropertyValue::Int(id.raw().into())))
            .unwrap();
    }
    let element = source.stereo_element_ids().next().unwrap();
    let (group, _) = source.stereo_groups().next().unwrap();

    let mut editor = source.to_editor();
    // Leave deleted slots in every identifier space before the survivors.
    editor.delete_atom(AtomIndex::new(0)).unwrap();
    let kind = editor.remove_stereo_group(group).unwrap().kind;
    let regrouped = editor
        .add_stereo_group(StereoGroup::new(kind, vec![element]))
        .unwrap();
    assert_eq!(regrouped, StereoGroupId::new(1));
    let (published, ids) = editor.finish_with_correspondence().unwrap();

    assert_eq!(ids.atom(AtomIndex::new(0)), None);
    assert_eq!(ids.bond(BondIndex::new(0)), None);
    for raw in 1..5 {
        assert_eq!(ids.atom(AtomIndex::new(raw)), Some(AtomIndex::new(raw - 1)));
    }
    assert_eq!(ids.stereo_group(group), None);
    assert_eq!(ids.stereo_group(regrouped), Some(StereoGroupId::new(0)));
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
    for (source_id, target) in ids.atoms() {
        assert_eq!(
            published.properties().atoms().value(&tag, *target).unwrap(),
            Some(PropertyValue::Int(source_id.raw().into()))
        );
    }
    let element = ids.stereo_element(element).unwrap();
    let StereoElementKind::Tetrahedral(stereo) = &published.stereo_element(element).unwrap().kind
    else {
        panic!("tetrahedral stereo survives");
    };
    assert_eq!(stereo.center, AtomIndex::new(1));
    assert!(stereo
        .carriers
        .contains(&StereoCarrier::Atom(AtomIndex::new(0))));
    assert_eq!(
        published.stereo_element(element).unwrap().group(),
        Some(StereoGroupId::new(0))
    );
    let groups = published.stereo_groups().collect::<Vec<_>>();
    assert_eq!(groups.len(), 1);
    assert_eq!(groups[0].0, StereoGroupId::new(0));
    assert_eq!(groups[0].1.members, vec![element]);
    // Renumbering atoms invalidates perception like the deletion that caused it.
    assert_eq!(published.perception(), &Perception::default());
    // An unchanged draft publishes the identity and retains perception.
    let (again, identity) = published.to_editor().finish_with_correspondence().unwrap();
    assert_eq!(identity.atoms().len(), published.atom_count());
    assert!(identity.atoms().iter().all(|(from, to)| from == to));
    assert_eq!(again, published);
}

#[test]
fn editor_enforces_molecule_publication_invariants() {
    assert!(matches!(
        TopologyEditor::new().finish(),
        Err(kekule::molecule::TopologyEditError::EmptyGraph)
    ));

    let mut single_atom = TopologyEditor::new();
    single_atom
        .add_atom(Atom::new(Element::from_symbol("He").unwrap()))
        .unwrap();
    assert_eq!(single_atom.finish().unwrap().atom_count(), 1);

    let mut disconnected = TopologyEditor::new();
    disconnected
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    disconnected
        .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
        .unwrap();
    assert!(matches!(
        disconnected.finish(),
        Err(kekule::molecule::TopologyEditError::Disconnected { .. })
    ));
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
    assert!(matches!(
        editor.clone().finish(),
        Err(TopologyEditError::Disconnected { .. })
    ));
    // Draft IDs remain stable across deletion while the graph is edited.
    editor.add_bond(first, last, BondOrder::Single).unwrap();
    assert_eq!(last, AtomIndex::new(2));
    let (molecule, ids) = editor
        .finish_with_correspondence()
        .expect("connected graph publishes");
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
fn mutable_atom_and_bond_guards_debug_as_their_id_and_current_value() {
    let mut editor = TopologyEditor::new();
    let carbon = editor.add_atom(atom("C")).unwrap();
    let oxygen = editor.add_atom(atom("O")).unwrap();
    let bond = editor.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    let expected_atom = atom("C");
    assert_eq!(
        format!("{:?}", editor.atom_mut(carbon).unwrap()),
        format!("AtomMut {{ id: {carbon:?}, atom: {expected_atom:?}, .. }}")
    );
    let expected_bond = editor.bond(bond).unwrap().clone();
    assert_eq!(
        format!("{:?}", editor.bond_mut(bond).unwrap()),
        format!("BondMut {{ id: {bond:?}, bond: {expected_bond:?}, .. }}")
    );
}

/// The formal charges and bond orders that `normalize_pnictogens` leaves, and
/// the atoms it reports.
fn normalized_pnictogens(
    smiles: &str,
    repeated: RepeatedSeparation,
) -> (Vec<i8>, Vec<BondOrder>, Vec<u32>) {
    let mut editor = kekule::smiles::to_molecules(smiles)
        .unwrap()
        .remove(0)
        .to_editor();
    let rewritten = editor.normalize_pnictogens(repeated);
    let molecule = editor.finish().unwrap();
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
            DoubleBondStereo {
                bond,
                left: chlorine,
                right: oxo,
                left_carrier: StereoCarrier::Atom(hydroxyl),
                right_carrier: StereoCarrier::ImplicitHydrogen,
                orientation: None,
            },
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
    builder
        .add_bond(chlorine, oxo, BondOrder::Double)
        .unwrap();
    builder
        .add_bond(chlorine, hydroxyl, BondOrder::Single)
        .unwrap();

    let before = builder.clone();
    assert_eq!(
        builder.validate(),
        Err(TopologyEditError::UnnormalizedOxohalogen { atom: chlorine })
    );
    assert_eq!(builder, before, "validation never rewrites chemistry");
    let error = builder.finish().unwrap_err();
    assert_eq!(
        error.error(),
        &TopologyEditError::UnnormalizedOxohalogen { atom: chlorine }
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
    assert_eq!(topology.perception(), &Perception::default());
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
    editor
        .add_bond(chlorine, oxo, BondOrder::Double)
        .unwrap();
    assert!(matches!(
        editor.validate(),
        Err(TopologyEditError::UnnormalizedOxohalogen { .. })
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
            DoubleBondStereo {
                bond: double_bond,
                left,
                right,
                left_carrier: StereoCarrier::Atom(hydrogen),
                right_carrier: StereoCarrier::Atom(chlorine),
                orientation: Some(DoubleBondOrientation::Together),
            },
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
    let (mut edited, _) = editor
        .finish()
        .expect("publication does not validate valence");
    assert_eq!(edited.atom(chlorine).unwrap().formal_charge(), 0);
    assert!(oxo_bonds
        .iter()
        .all(|&bond| edited.bond(bond).unwrap().order() == BondOrder::Double));
    assert!(edited.perceive().is_err(), "valence must reject this graph");
    assert_eq!(topology, before);
}
