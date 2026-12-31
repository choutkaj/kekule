use kekule_chem::stereo::cleanup::prune_ineligible_stereo;
use kekule_core::diagnostics::EditErrorKind;
use kekule_core::topology::{AtomIndex, BondIndex, PrunedStereo, Topology};

use kekule_core::{
    molecule::{Atom, Bond, BondOrder, Element},
    stereo::{
        AxisStereo, StereoCarrier, StereoDescriptor, StereoElement, StereoElementId,
        StereoElementKind, StereoGroup, StereoGroupKind, TetrahedralStereo,
    },
};

use kekule_chem::perception::{Perceived, Perception};

fn molecule(text: &str) -> Topology {
    kekule_chem::smiles::read(text, &Default::default())
        .unwrap()
        .topology
}

/// How the editor reports the stereo elements `ids` of `source` when an edit
/// prunes them.
fn pruned(source: &Topology, ids: impl IntoIterator<Item = StereoElementId>) -> Vec<PrunedStereo> {
    ids.into_iter()
        .map(|id| match &source.stereo_element(id).unwrap().kind {
            StereoElementKind::Tetrahedral(stereo) => PrunedStereo::Tetrahedral {
                center: stereo.center,
            },
            StereoElementKind::DoubleBond(stereo) => PrunedStereo::DoubleBond {
                atoms: [stereo.left, stereo.right],
            },
            StereoElementKind::Allene(stereo) => PrunedStereo::Allene {
                center: stereo.center,
                ends: [stereo.left, stereo.right],
            },
            StereoElementKind::Axis(stereo) => PrunedStereo::Axis { bond: stereo.axis },
        })
        .collect()
}

#[test]
fn changed_bond_orders_prune_stereo_through_all_molecular_mutators() {
    let source = molecule("F/C=C/F");
    let bond = source
        .bonds()
        .find(|(_, bond)| bond.order() == BondOrder::Double)
        .unwrap()
        .0;
    let (a, b) = source.bond(bond).unwrap().endpoints();
    for operation in 0..2 {
        let mut editor = source.edit();
        match operation {
            0 => editor.set_bond_order(bond, BondOrder::Single).unwrap(),
            _ => {
                editor
                    .replace_bond(bond, Bond::new(b, a, BondOrder::Single))
                    .unwrap();
            }
        }
        assert_eq!(
            editor.pruned_stereo(),
            pruned(&source, [StereoElementId::new(0)]),
            "operation {operation}"
        );
        editor.validate().unwrap();
        let (result, _) = editor.finish().unwrap();
        assert_eq!(result.bond(bond).unwrap().order(), BondOrder::Single);
        assert_eq!(result.stereo_elements().count(), 0);
        let text = kekule_chem::smiles::write(
            &result,
            kekule_chem::smiles::SmilesWriteOptions::isomeric(),
        )
        .map(|(text, _)| text)
        .unwrap();
        let reparsed = molecule(&text);
        assert_eq!(reparsed.stereo_elements().count(), 0);
        assert_eq!(
            kekule_chem::smiles::write(
                &result,
                kekule_chem::smiles::SmilesWriteOptions::canonical()
            )
            .map(|(text, _)| text)
            .unwrap(),
            "FCCF"
        );
    }
    assert_eq!(source.stereo_elements().count(), 1);
}

#[test]
fn order_changes_update_stereo_groups_without_removing_unrelated_assertions() {
    let source = molecule("F/C=C/C=C/F");
    let bonds = source
        .bonds()
        .filter_map(|(id, bond)| (bond.order() == BondOrder::Double).then_some(id))
        .collect::<Vec<_>>();
    let elements = source.stereo_element_ids().collect::<Vec<_>>();
    assert_eq!(elements.len(), 2);
    let mut editor = source.into_editor();
    let group = editor
        .add_stereo_group(StereoGroup::new(StereoGroupKind::And, elements))
        .unwrap();
    let (source, _) = editor.finish().unwrap();
    let mut editor = source.edit();
    editor.set_bond_order(bonds[0], BondOrder::Double).unwrap();
    assert_eq!(editor.clone().finish().unwrap().0, source);
    editor.set_bond_order(bonds[0], BondOrder::Single).unwrap();
    let retained = editor.stereo_element_ids().next().unwrap();
    assert_eq!(editor.stereo_element_ids().count(), 1);
    assert_eq!(editor.stereo_group(group).unwrap().members, vec![retained]);
    assert_eq!(
        editor.stereo_element(retained).unwrap().group(),
        Some(group)
    );
    let mut editor = editor.finish().unwrap().0.into_editor();
    editor.set_bond_order(bonds[1], BondOrder::Single).unwrap();
    let (result, _) = editor.finish().unwrap();
    assert_eq!(result.stereo_elements().count(), 0);
    assert_eq!(result.stereo_groups().count(), 0);
}

#[test]
fn checked_stereo_insertion_and_replacement_reject_single_bond_focus() {
    let source = molecule("F/C=C/C=C/F");
    let elements = source.stereo_elements().collect::<Vec<_>>();
    let invalid = elements[0].1.clone();
    let StereoElementKind::DoubleBond(stereo) = &invalid.kind else {
        panic!("expected double-bond stereo");
    };
    let focus = stereo.bond;
    let retained_element = elements[1].0;
    let mut editor = source.edit();
    editor.set_bond_order(focus, BondOrder::Single).unwrap();
    let before = format!("{editor:?}");
    assert!(editor.add_stereo_element(invalid.clone()).is_err());
    assert!(editor
        .replace_stereo_element(retained_element, invalid)
        .is_err());
    assert_eq!(format!("{editor:?}"), before);
    assert_eq!(editor.finish().unwrap().0.stereo_elements().count(), 1);
}

#[test]
fn topology_order_changes_publish_without_stale_double_bond_stereo() {
    for replacement in [false, true] {
        let source = molecule("F/C=C/F");
        let mut editor = source.edit();
        let (id, bond) = editor
            .bonds()
            .find(|(_, bond)| bond.order() == BondOrder::Double)
            .map(|(id, bond)| (id, bond.clone()))
            .unwrap();
        if replacement {
            editor
                .replace_bond(id, Bond::new(bond.a(), bond.b(), BondOrder::Single))
                .unwrap();
        } else {
            editor.set_bond_order(id, BondOrder::Single).unwrap();
        }
        let (target, _) = editor.finish().unwrap();
        assert_eq!(target.stereo_elements().count(), 0);
        assert_eq!(source.stereo_elements().count(), 1);
    }
}

#[test]
fn bond_edits_prune_exactly_the_stereo_they_invalidate() {
    // Atoms: center 0, F 1, Cl 2, ring atoms 3-5. Bonds 3 and 4 are ring bonds
    // away from the center; bond 2 joins the center to the ring.
    let source = molecule("[C@@H](F)(Cl)C1CC1");
    let element = StereoElementId::new(0);
    // A new single bond to the center (atom 0) takes its only implicit
    // hydrogen, and the new neighbor takes the hydrogen's place among the
    // carriers, whatever unrelated edits accompany it. Bonds elsewhere, even
    // to a carrier such as F, leave the assertion intact.
    for (anchor, deleted, expected) in [
        (0, None, vec![]),
        (0, Some(4), vec![]),
        (0, Some(3), vec![]),
        (4, None, vec![]),
        (3, Some(4), vec![]),
        (1, Some(3), vec![]),
    ] {
        let mut editor = source.edit();
        let oxygen = editor
            .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
            .unwrap();
        editor
            .add_bond(AtomIndex::new(anchor), oxygen, BondOrder::Single)
            .unwrap();
        if let Some(bond) = deleted {
            editor.delete_bond(BondIndex::new(bond)).unwrap();
        }
        let row = format!("bond to {anchor}, delete {deleted:?}");
        let expected = pruned(&source, expected);
        let StereoElementKind::Tetrahedral(stereo) = &editor.stereo_element(element).unwrap().kind
        else {
            panic!("a center");
        };
        assert_eq!(
            stereo.carriers.contains(&StereoCarrier::Atom(oxygen)),
            anchor == 0,
            "{row}"
        );
        assert_eq!(
            stereo.carriers.contains(&StereoCarrier::ImplicitHydrogen),
            anchor != 0,
            "{row}"
        );
        assert_eq!(editor.pruned_stereo(), expected, "{row}");
        assert_eq!(editor.take_pruned_stereo(), expected, "{row}");
        assert_eq!(editor.pruned_stereo(), [], "{row}");
        let (result, _) = editor.finish().unwrap();
        assert_eq!(
            result.stereo_elements().count(),
            1 - expected.len(),
            "{row}"
        );
    }
}

#[test]
fn ring_bond_deletion_prunes_invalid_carriers_and_preserves_unrelated_stereo_groups() {
    let mut source = molecule("F[C@]1(Cl)CCNC1C[C@H](Br)I").into_editor();
    let elements = source.stereo_element_ids().collect::<Vec<_>>();
    assert_eq!(elements.len(), 2);
    let group = source
        .add_stereo_group(StereoGroup::new(StereoGroupKind::And, elements.clone()))
        .unwrap();
    let (source, _) = source.finish().unwrap();
    let StereoElementKind::Tetrahedral(stereo) = &source.stereo_element(elements[0]).unwrap().kind
    else {
        panic!("expected tetrahedral center");
    };
    let carrier = stereo
        .carriers
        .iter()
        .find_map(|carrier| match carrier {
            StereoCarrier::Atom(atom) if source.neighbors(*atom).unwrap().count() > 1 => {
                Some(*atom)
            }
            _ => None,
        })
        .unwrap();
    let removed = source.bond_between(stereo.center, carrier).unwrap();
    for batch in [false, true] {
        let mut editor = source.edit();
        if batch {
            editor.delete_bonds([removed]).unwrap();
        } else {
            editor.delete_bond(removed).unwrap();
        }
        assert!(editor.stereo_element(elements[0]).is_none());
        assert_eq!(editor.pruned_stereo(), pruned(&source, [elements[0]]));
        assert_eq!(
            editor.stereo_element(elements[1]).unwrap(),
            source.stereo_element(elements[1]).unwrap()
        );
        assert_eq!(
            editor.stereo_group(group).unwrap().members,
            vec![elements[1]]
        );
        editor.validate().unwrap();
        let (result, _) = editor.finish().unwrap();
        // Enhanced groups have a separate export capability; test carrier export
        // on an ungrouped copy after asserting the preserved group above.
        let mut ungrouped = result.edit();
        ungrouped.remove_stereo_group(group).unwrap();
        // Deleting the bond leaves the fixed-H carbon under-coordinated without
        // asserting a radical. Explicitly cap that site for the export check.
        ungrouped
            .atom_mut(stereo.center)
            .unwrap()
            .set_hydrogens(kekule_core::molecule::ImplicitHydrogens::Fixed(1));
        let text = kekule_chem::smiles::write(
            &ungrouped.finish().unwrap().0,
            kekule_chem::smiles::SmilesWriteOptions::isomeric(),
        )
        .map(|(text, _)| text)
        .unwrap();
        assert_eq!(molecule(&text).stereo_elements().count(), 1);
    }
    assert_eq!(source.stereo_elements().count(), 2);
}

#[test]
fn checked_stereo_boundaries_reject_nonadjacent_carriers_transactionally() {
    let mut axis = molecule("FCCF").into_editor();
    let atoms = axis.atom_ids().collect::<Vec<_>>();
    axis.add_stereo_element(StereoElement::new(StereoElementKind::Axis(
        AxisStereo::new(
            axis.bond_between(atoms[1], atoms[2]).unwrap(),
            [StereoCarrier::Atom(atoms[0]), StereoCarrier::Atom(atoms[3])],
            None,
        ),
    )))
    .unwrap();
    for source in [
        molecule("F[C@]1(Cl)CCNC1"),
        molecule("F/C=C/F"),
        axis.finish().unwrap().0,
    ] {
        let (id, original) = source.stereo_elements().next().unwrap();
        let mut invalid = original.clone();
        match &mut invalid.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                stereo.carriers[0] = StereoCarrier::Atom(stereo.center)
            }
            StereoElementKind::DoubleBond(stereo) => {
                stereo.left_carrier = StereoCarrier::Atom(stereo.right)
            }
            StereoElementKind::Axis(stereo) => {
                stereo.carriers[0] = StereoCarrier::Atom(source.bond(stereo.axis).unwrap().a())
            }
            other => unreachable!("no fixture asserts {other:?}"),
        }
        let mut editor = source.edit();
        let before = format!("{editor:?}");
        assert!(matches!(
            editor
                .add_stereo_element(invalid.clone())
                .map_err(|error| error.kind().clone()),
            Err(EditErrorKind::InvalidStereo(_))
        ));
        assert!(matches!(
            editor
                .replace_stereo_element(id, invalid)
                .map_err(|error| error.kind().clone()),
            Err(EditErrorKind::InvalidStereo(_))
        ));
        assert_eq!(format!("{editor:?}"), before);
        assert_eq!(editor.finish().unwrap().0, source);
    }
}

#[test]
fn constructed_stereo_values_are_validated_after_their_fields_change() {
    let source = molecule("F[C@H](Cl)Br");
    let (id, stored) = source.stereo_elements().next().unwrap();
    let StereoElementKind::Tetrahedral(stored) = &stored.kind else {
        unreachable!("the fixture has one center");
    };
    let mutations: [fn(&mut TetrahedralStereo); 2] = [
        |stereo| stereo.carriers[1] = stereo.carriers[0],
        |stereo| stereo.carriers[0] = StereoCarrier::Atom(stereo.center),
    ];
    for mutate in mutations {
        let mut stereo = TetrahedralStereo::new(stored.center, stored.carriers, stored.orientation);
        mutate(&mut stereo);
        let element = StereoElement::new(StereoElementKind::Tetrahedral(stereo));
        let mut editor = source.edit();
        assert!(matches!(
            editor
                .add_stereo_element(element.clone())
                .map_err(|error| error.kind().clone()),
            Err(EditErrorKind::InvalidStereo(_))
        ));
        assert!(matches!(
            editor
                .replace_stereo_element(id, element)
                .map_err(|error| error.kind().clone()),
            Err(EditErrorKind::InvalidStereo(_))
        ));
        assert_eq!(editor.finish().unwrap().0, source);
    }

    // A group whose members change after construction is checked too.
    let mut group = StereoGroup::new(StereoGroupKind::Racemic, vec![id]);
    group.members.push(id);
    let mut editor = source.edit();
    assert!(matches!(
        editor
            .add_stereo_group(group)
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::InvalidStereo(_))
    ));
    assert_eq!(editor.finish().unwrap().0, source);
}

/// Canonical isomeric SMILES of `molecule`, perceived.
fn canonical(molecule: &Topology) -> String {
    let perception = Perception::of(molecule).unwrap();
    kekule_chem::smiles::write(
        Perceived::new(molecule, &perception).unwrap(),
        kekule_chem::smiles::SmilesWriteOptions::canonical(),
    )
    .map(|(text, _)| text)
    .unwrap()
}

/// The stored elements of `molecule` by focus, as `C1` for a center and
/// `1=2` for a double bond.
fn foci(molecule: &Topology) -> Vec<String> {
    molecule
        .stereo_elements()
        .map(|(_, element)| match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => format!(
                "{}{}",
                molecule.atom(stereo.center).unwrap().element().symbol(),
                stereo.center.raw()
            ),
            StereoElementKind::DoubleBond(stereo) => {
                format!("{}={}", stereo.left.raw(), stereo.right.raw())
            }
            _ => "axis".to_owned(),
        })
        .collect()
}

fn set_element(editor: &mut kekule_core::topology::TopologyEditor, atom: u32, symbol: &str) {
    editor
        .atom_mut(AtomIndex::new(atom))
        .unwrap()
        .set_element(Element::from_symbol(symbol).unwrap());
}

#[test]
fn chemistry_edits_prune_stereo_whose_focus_they_remove() {
    use kekule_core::molecule::ImplicitHydrogens::Fixed;
    // (R)-butan-2-ol, C[C@@H](O)CC: atom 1 is the center, with a fixed
    // hydrogen, and atom 2 the oxygen.
    type Edit = fn(&mut kekule_core::topology::TopologyEditor);
    let edits: [(&str, Edit, Option<&str>); 5] = [
        // Butan-2-one: a carbonyl carbon is no center.
        (
            "C-O made double",
            |editor| {
                let bond = editor
                    .bond_between(AtomIndex::new(1), AtomIndex::new(2))
                    .unwrap();
                editor.set_bond_order(bond, BondOrder::Double).unwrap();
                editor
                    .atom_mut(AtomIndex::new(1))
                    .unwrap()
                    .set_hydrogens(Fixed(0));
            },
            Some("CCC(C)=O"),
        ),
        // An acyclic hydroxylamine nitrogen has no hydrogen for the
        // implicit-hydrogen carrier, and it inverts.
        (
            "center made N",
            |editor| {
                let mut atom = editor.atom_mut(AtomIndex::new(1)).unwrap();
                atom.set_element(Element::from_symbol("N").unwrap());
                atom.set_hydrogens(Fixed(0));
            },
            Some("CCN(C)O"),
        ),
        // Trigonal boron.
        (
            "center made B",
            |editor| {
                let mut atom = editor.atom_mut(AtomIndex::new(1)).unwrap();
                atom.set_element(Element::from_symbol("B").unwrap());
                atom.set_hydrogens(Fixed(0));
            },
            Some("CCB(C)O"),
        ),
        // A carbocation has no fourth ligand.
        (
            "center made a cation",
            |editor| {
                let mut atom = editor.atom_mut(AtomIndex::new(1)).unwrap();
                atom.set_formal_charge(1);
                atom.set_hydrogens(Fixed(0));
            },
            Some("CC[C+](C)O"),
        ),
        // Two methyls on the center.
        (
            "oxygen made carbon",
            |editor| set_element(editor, 2, "C"),
            Some("CC[CH](C)C"),
        ),
    ];
    for (name, edit, expected) in edits {
        let source = molecule("C[C@@H](O)CC");
        let mut editor = source.edit();
        edit(&mut editor);
        editor
            .validate()
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        prune_ineligible_stereo(&mut editor);
        assert_eq!(
            editor.take_pruned_stereo(),
            pruned(&source, [StereoElementId::new(0)]),
            "{name}"
        );
        prune_ineligible_stereo(&mut editor);
        let (edited, _) = editor.finish().unwrap();
        assert_eq!(edited.stereo_elements().count(), 0, "{name}");
        if let Some(expected) = expected {
            assert_eq!(canonical(&edited), canonical(&molecule(expected)), "{name}");
        }
    }
}

#[test]
fn edits_that_leave_a_focus_outside_its_valences_prune_it_at_publication() {
    // A pentavalent carbon, a neutral four-valent nitrogen, and a neutral
    // three-valent carbon whose hydrogen became a lone pair are in no
    // valence state their element and charge allow when the edits end.
    type Edit = fn(&mut kekule_core::topology::TopologyEditor);
    let edits: [(&str, Edit); 3] = [
        ("C-O made double with the hydrogen kept", |editor| {
            let bond = editor
                .bond_between(AtomIndex::new(1), AtomIndex::new(2))
                .unwrap();
            editor.set_bond_order(bond, BondOrder::Double).unwrap();
        }),
        ("center made N with the hydrogen kept", |editor| {
            set_element(editor, 1, "N")
        }),
        ("center hydrogens set to none", |editor| {
            editor
                .atom_mut(AtomIndex::new(1))
                .unwrap()
                .set_hydrogens(kekule_core::molecule::ImplicitHydrogens::Fixed(0));
        }),
    ];
    let source = molecule("C[C@@H](O)CC");
    for (name, edit) in edits {
        let mut editor = source.edit();
        edit(&mut editor);
        prune_ineligible_stereo(&mut editor);
        assert_eq!(
            editor.take_pruned_stereo(),
            pruned(&source, [StereoElementId::new(0)]),
            "{name}"
        );
        let mut editor = source.edit();
        edit(&mut editor);
        prune_ineligible_stereo(&mut editor);
        assert_eq!(
            editor.finish().unwrap().0.stereo_elements().count(),
            0,
            "{name}"
        );
        let mut editor = source.edit();
        edit(&mut editor);
        prune_ineligible_stereo(&mut editor);
        assert_eq!(
            editor.finish().ok().unwrap().0.stereo_elements().count(),
            0,
            "{name}"
        );
    }
}

#[test]
fn publication_prunes_stereo_that_chemistry_edits_leave_without_a_focus() {
    let source = molecule("C[C@@H](O)CC");
    let bond = source
        .bond_between(AtomIndex::new(1), AtomIndex::new(2))
        .unwrap();
    let ketone = |editor: &mut kekule_core::topology::TopologyEditor| {
        editor.set_bond_order(bond, BondOrder::Double).unwrap();
        editor
            .atom_mut(AtomIndex::new(1))
            .unwrap()
            .set_hydrogens(kekule_core::molecule::ImplicitHydrogens::Fixed(0));
    };
    let mut editor = source.edit();
    ketone(&mut editor);
    // Nothing is pruned until the draft is checked.
    assert_eq!(editor.pruned_stereo(), []);
    prune_ineligible_stereo(&mut editor);
    let (published, _) = editor.finish().unwrap();
    assert_eq!(published.stereo_elements().count(), 0);
    assert_eq!(canonical(&published), "CCC(C)=O");

    // A failed finish hands back the draft as it was; once repaired, its
    // check prunes the center.
    for attached in [false, true] {
        let mut editor = source.edit();
        ketone(&mut editor);
        // An unnormalized chloric acid fails publication.
        let chlorine = editor
            .add_atom(Atom::new(Element::from_symbol("Cl").unwrap()))
            .unwrap();
        let mut oxygen = chlorine;
        for order in [BondOrder::Double, BondOrder::Single] {
            oxygen = editor
                .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
                .unwrap();
            editor.add_bond(chlorine, oxygen, order).unwrap();
        }
        if attached {
            // Its hydroxyl oxygen bonds to the ketone's ethyl end.
            editor
                .add_bond(AtomIndex::new(4), oxygen, BondOrder::Single)
                .unwrap();
        }
        let before = editor.clone();
        let error = editor.finish().unwrap_err();
        assert!(matches!(
            error.error().kind(),
            EditErrorKind::UnnormalizedOxohalogen { .. }
        ));
        assert_eq!(format!("{:#?}", error.draft()), format!("{before:#?}"));
        assert_eq!(error.draft(), &before);
        let mut draft = error.into_draft();
        // While the center's molecule cannot be perceived, its check judges
        // nothing and the center stays; another molecule's valence does not
        // hold it.
        let mut unrepaired = draft.clone();
        let expected = if attached {
            Vec::new()
        } else {
            pruned(&source, [StereoElementId::new(0)])
        };
        prune_ineligible_stereo(&mut unrepaired);
        assert_eq!(unrepaired.take_pruned_stereo(), expected, "{attached}");
        assert_eq!(draft.normalize_oxohalogens(), [chlorine]);
        prune_ineligible_stereo(&mut draft);
        assert_eq!(
            draft.take_pruned_stereo(),
            pruned(&source, [StereoElementId::new(0)]),
            "{attached}"
        );
        prune_ineligible_stereo(&mut draft);
        assert_eq!(draft.finish().unwrap().0.stereo_elements().count(), 0);
    }
}

#[test]
fn chemistry_edits_keep_stereo_whose_focus_stays() {
    for (text, atom, symbol, charge) in [
        // A silicon center is still a center.
        ("C[C@@H](O)CC", 1, "Si", 0),
        // A carrier made another element keeps the center.
        ("F[C@H](Cl)Br", 3, "I", 0),
        // Bromine made a methyl: H, F, Cl, and CH3 differ.
        ("F[C@H](Cl)Br", 3, "C", 0),
        // An edit away from the center leaves it alone.
        ("F[C@H](Cl)CCCO", 6, "N", 0),
    ] {
        let source = molecule(text);
        let mut editor = source.edit();
        {
            let mut edited = editor.atom_mut(AtomIndex::new(atom)).unwrap();
            edited.set_element(Element::from_symbol(symbol).unwrap());
            edited.set_formal_charge(charge);
        }
        assert_eq!(editor.take_pruned_stereo(), [], "{text}");
        assert_eq!(
            editor.finish().unwrap().0.stereo_elements().count(),
            source.stereo_elements().count(),
            "{text}"
        );
    }
}

#[test]
fn a_carrier_edit_that_repeats_a_terminal_ligand_prunes_the_center() {
    // CHFClBr with Cl made F is CHF2Br, which has no center.
    let source = molecule("F[C@H](Cl)Br");
    let mut editor = source.edit();
    set_element(&mut editor, 2, "F");
    prune_ineligible_stereo(&mut editor);
    assert_eq!(
        editor.take_pruned_stereo(),
        pruned(&source, [StereoElementId::new(0)])
    );
    prune_ineligible_stereo(&mut editor);
    assert_eq!(canonical(&editor.finish().unwrap().0), "FC(F)Br");
}

#[test]
fn an_alkene_end_made_cumulated_loses_its_double_bond_stereo() {
    // (E)-but-2-ene with C1-C2 made double is buta-1,2-diene, an allene
    // whose CH2 end leaves it no axial stereo.
    let source = molecule("C/C=C/C");
    let mut editor = source.edit();
    let bond = source
        .bond_between(AtomIndex::new(0), AtomIndex::new(1))
        .unwrap();
    editor.set_bond_order(bond, BondOrder::Double).unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(
        editor.take_pruned_stereo(),
        pruned(&source, [StereoElementId::new(0)])
    );
    prune_ineligible_stereo(&mut editor);
    assert_eq!(canonical(&editor.finish().unwrap().0), "C=C=CC");

    // A methyl made an ethyl keeps the double bond stereo.
    let mut editor = source.edit();
    let carbon = editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    editor
        .add_bond(AtomIndex::new(0), carbon, BondOrder::Single)
        .unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.take_pruned_stereo(), []);
    prune_ineligible_stereo(&mut editor);
    assert_eq!(
        canonical(&editor.finish().unwrap().0),
        canonical(&molecule("CC/C=C/C"))
    );
}

#[test]
fn opening_an_aziridine_prunes_its_nitrogen_center() {
    // An aziridine nitrogen does not invert; opened, it is an amine that does.
    let source = molecule("C[N@]1CC1(C)C");
    assert_eq!(foci(&source), ["N1"]);
    let ring = source
        .bond_between(AtomIndex::new(2), AtomIndex::new(3))
        .unwrap();
    let mut editor = source.edit();
    editor.delete_bond(ring).unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(
        editor.take_pruned_stereo(),
        pruned(&source, [StereoElementId::new(0)])
    );
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.finish().unwrap().0.stereo_elements().count(), 0);
}

#[test]
fn implicit_hydrogen_carriers_must_match_inferred_counts() {
    // The middle carbon of CC(=C)F infers no hydrogen, so a center that
    // names an implicit hydrogen there is refused.
    let mut editor = molecule("CC(=C)F").into_editor();
    let center = AtomIndex::new(1);
    let element = StereoElement::new(StereoElementKind::Tetrahedral(
        kekule_core::stereo::TetrahedralStereo::new(
            center,
            [
                StereoCarrier::Atom(AtomIndex::new(0)),
                StereoCarrier::Atom(AtomIndex::new(2)),
                StereoCarrier::Atom(AtomIndex::new(3)),
                StereoCarrier::ImplicitHydrogen,
            ],
            Some(kekule_core::stereo::TetrahedralOrientation::Clockwise),
        ),
    ));
    assert_eq!(
        editor
            .add_stereo_element(element)
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::InvalidStereo(vec![
            kekule_core::stereo::StereoViolation::ImplicitHydrogenCarrierMismatch {
                element: StereoElementId::new(0),
                atom: center,
                implicit_hydrogens: 0,
            }
        ]))
    );
}

#[test]
fn hydrogen_transforms_keep_stereo() {
    for text in [
        "F[C@H](Cl)Br",
        "F[C@@H](Cl)Br",
        "C/C=C/C",
        "C/C=C\\C",
        "N[C@@H](C)C(=O)O",
    ] {
        let source = molecule(text);
        let mut explicit = source.clone();
        kekule_chem::hydrogens::add_hydrogens(
            &mut explicit,
            &Perception::of(&source).unwrap(),
            Default::default(),
        )
        .unwrap();
        assert_eq!(canonical(&explicit), canonical(&source), "{text}");
        let mut implicit = explicit.clone();
        kekule_chem::hydrogens::remove_hydrogens(
            &mut implicit,
            &Perception::of(&explicit).unwrap(),
        )
        .unwrap();
        assert_eq!(canonical(&implicit), canonical(&source), "{text}");
    }
}

/// The molecule of `text` with atom `deleted` deleted and its stereo and
/// groups stated again after the edit, so the edit's own check leaves them
/// for cleanup, as input would not.
fn restated_after_deletion(text: &str, deleted: u32) -> Topology {
    let mut editor = molecule(text).edit();
    let group_ids: Vec<_> = editor.stereo_groups().map(|(id, _)| id).collect();
    let groups: Vec<_> = group_ids
        .into_iter()
        .map(|id| editor.remove_stereo_group(id).unwrap())
        .collect();
    let ids: Vec<_> = editor.stereo_element_ids().collect();
    let elements: Vec<_> = ids
        .into_iter()
        .map(|id| (id, editor.remove_stereo_element(id).unwrap()))
        .collect();
    editor.delete_atom(AtomIndex::new(deleted)).unwrap();
    let mut renamed = std::collections::BTreeMap::new();
    for (old, element) in elements {
        let element = StereoElement::new(element.kind);
        renamed.insert(old, editor.add_stereo_element(element).unwrap());
    }
    for mut group in groups {
        group.members = group.members.iter().map(|member| renamed[member]).collect();
        editor.add_stereo_group(group).unwrap();
    }
    editor.finish().unwrap().0
}

#[test]
fn symmetry_cleanup_removes_a_center_an_edit_made_symmetric() {
    // Hexan-3-ol loses its terminal carbon and becomes 3-pentanol: the
    // center stays locally eligible, but its two ethyls are equivalent. The
    // edit's own check prunes it, and cleanup removes the same center stated
    // again after the edit.
    let mut editor = molecule("CCC[C@H](O)CC").edit();
    editor.delete_atom(AtomIndex::new(0)).unwrap();
    let asserted = editor
        .stereo_elements()
        .map(|(_, element)| match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => PrunedStereo::Tetrahedral {
                center: stereo.center,
            },
            other => panic!("a center, not {other:?}"),
        })
        .collect::<Vec<_>>();
    assert_eq!(asserted.len(), 1, "graph edits keep the center");
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.take_pruned_stereo(), asserted);

    let restated = restated_after_deletion("CCC[C@H](O)CC", 0);
    let asserted = restated.stereo_element_ids().collect::<Vec<_>>();
    assert_eq!(asserted.len(), 1);
    let (cleaned, _, report) =
        kekule_chem::stereo::cleanup::cleanup_stereo(&restated, Default::default()).unwrap();

    assert_eq!(report.removed_elements, asserted);
    assert_eq!(report.unclassified_elements, []);
    assert_eq!(cleaned.stereo_elements().count(), 0);
}

#[test]
fn symmetry_cleanup_keeps_a_group_without_its_redundant_member() {
    for (tag, kind) in [
        ("&1", StereoGroupKind::And),
        ("o1", StereoGroupKind::Or),
        ("a", StereoGroupKind::Absolute),
    ] {
        // Atom 3 carries two ethyls once the propyl's end goes; atom 1 stays
        // a stereocenter.
        let source = restated_after_deletion(&format!("C[C@H](O)[C@@H](CC)CCC |{tag}:1,3|"), 8);
        assert_eq!(source.stereo_elements().count(), 2, "{tag}");
        let kept = source
            .stereo_elements()
            .find(|(_, element)| {
                matches!(&element.kind, StereoElementKind::Tetrahedral(stereo)
                    if stereo.center == AtomIndex::new(1))
            })
            .map(|(_, element)| element.kind.clone())
            .unwrap();
        let (cleaned, _, report) =
            kekule_chem::stereo::cleanup::cleanup_stereo(&source, Default::default()).unwrap();

        assert_eq!(report.removed_elements.len(), 1, "{tag}");
        let elements = cleaned.stereo_elements().collect::<Vec<_>>();
        let [(id, element)] = elements[..] else {
            panic!("{tag}: expected one element, got {elements:?}");
        };
        assert_eq!(element.kind, kept, "{tag}");
        let groups = cleaned
            .stereo_groups()
            .map(|(_, group)| group.clone())
            .collect::<Vec<_>>();
        assert_eq!(groups, [StereoGroup::new(kind, vec![id])], "{tag}");
    }
}
/// The element at center atom `center` of `molecule`, if any.
fn center_element(molecule: &Topology, center: u32) -> Option<StereoElement> {
    molecule
        .stereo_elements()
        .find(|(_, element)| {
            matches!(&element.kind, StereoElementKind::Tetrahedral(stereo)
                if stereo.center == AtomIndex::new(center))
        })
        .map(|(_, element)| element.clone())
}

fn add_methyl(editor: &mut kekule_core::topology::TopologyEditor, atom: u32) -> AtomIndex {
    let carbon = editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    editor
        .add_bond(AtomIndex::new(atom), carbon, BondOrder::Single)
        .unwrap();
    carbon
}

#[test]
fn edits_never_prune_stereo_the_rules_refused_before() {
    // An acyclic amine nitrogen is outside perception's lone-pair rules, so
    // input drops it; stated through the editor, it is stored. A remote
    // edit, of any kind, leaves it, as it leaves the bridgehead nitrogens of
    // Troger's base.
    let amine = {
        let mut editor = molecule("CN(CC)CCC").edit();
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
                kekule_core::stereo::TetrahedralStereo::new(
                    AtomIndex::new(1),
                    [
                        StereoCarrier::Atom(AtomIndex::new(0)),
                        StereoCarrier::ImplicitLonePair,
                        StereoCarrier::Atom(AtomIndex::new(2)),
                        StereoCarrier::Atom(AtomIndex::new(4)),
                    ],
                    Some(kekule_core::stereo::TetrahedralOrientation::Clockwise),
                ),
            )))
            .unwrap();
        editor.finish().unwrap().0
    };
    for (text, source, remote) in [
        (
            "Troger's base",
            molecule("CC1=CC2=C(C=C1)[N@]3CC4=C(C=CC(=C4)C)[N@@](C2)C3"),
            0,
        ),
        ("acyclic amine", amine, 5),
    ] {
        let count = source.stereo_elements().count();
        assert!(count > 0, "{text}");
        type Edit = fn(&mut kekule_core::topology::TopologyEditor, u32);
        let edits: [(&str, Edit); 3] = [
            ("methyl", |editor, atom| {
                add_methyl(editor, atom);
            }),
            ("13C", |editor, atom| {
                editor
                    .atom_mut(AtomIndex::new(atom))
                    .unwrap()
                    .set_isotope(std::num::NonZeroU16::new(13));
            }),
            ("Si", |editor, atom| set_element(editor, atom, "Si")),
        ];
        for (name, edit) in edits {
            let mut editor = source.edit();
            edit(&mut editor, remote);
            assert_eq!(editor.take_pruned_stereo(), [], "{text}: {name}");
            assert_eq!(
                editor.finish().unwrap().0.stereo_elements().count(),
                count,
                "{text}: {name}"
            );
        }
    }
}

#[test]
fn edits_prune_a_center_their_symmetry_removes_however_far() {
    type Edit = fn(&mut kekule_core::topology::TopologyEditor);
    let cases: [(&str, &str, Edit); 5] = [
        ("[2H]C[C@H](C)O", "D made protium", |editor| {
            editor
                .atom_mut(AtomIndex::new(0))
                .unwrap()
                .set_isotope(None);
        }),
        ("[2H]C[C@H](C)O", "D deleted", |editor| {
            editor.delete_atom(AtomIndex::new(0)).unwrap();
        }),
        ("[2H]C[C@H](C)O", "D replaced by H", |editor| {
            editor
                .replace_atom(
                    AtomIndex::new(0),
                    Atom::new(Element::from_symbol("H").unwrap())
                        .with_hydrogens(kekule_core::molecule::ImplicitHydrogens::Fixed(0)),
                )
                .unwrap();
        }),
        ("[2H]C/C(C)=C/C", "D made protium", |editor| {
            editor
                .atom_mut(AtomIndex::new(0))
                .unwrap()
                .set_isotope(None);
        }),
        ("FC[C@H](C)O", "F made H", |editor| {
            editor
                .replace_atom(
                    AtomIndex::new(0),
                    Atom::new(Element::from_symbol("H").unwrap())
                        .with_hydrogens(kekule_core::molecule::ImplicitHydrogens::Fixed(0)),
                )
                .unwrap();
        }),
    ];
    for (text, name, edit) in cases {
        let source = molecule(text);
        assert_eq!(source.stereo_elements().count(), 1, "{text}");
        let mut editor = source.edit();
        edit(&mut editor);
        prune_ineligible_stereo(&mut editor);
        assert_eq!(
            editor.take_pruned_stereo(),
            pruned(&source, [StereoElementId::new(0)]),
            "{text}: {name}"
        );
        prune_ineligible_stereo(&mut editor);
        assert_eq!(
            editor.finish().unwrap().0.stereo_elements().count(),
            0,
            "{text}: {name}"
        );
    }
}

#[test]
fn a_new_bond_at_a_lone_pair_takes_its_place() {
    // An aziridine nitrogen made an N-oxide, alkylated, and a phosphine
    // oxidized go with retention: the new neighbor stands where the lone
    // pair was.
    for (text, center, symbol, charge, order) in [
        ("C[N@]1CC1(C)C", 1, "O", 1, BondOrder::Single),
        ("C[N@]1CC1(C)C", 1, "Si", 1, BondOrder::Single),
        ("C[P@](CC)c1ccccc1", 1, "O", 0, BondOrder::Double),
    ] {
        let source = molecule(text);
        let before = center_element(&source, center).unwrap();
        let mut editor = source.edit();
        let added = editor
            .add_atom(Atom::new(Element::from_symbol(symbol).unwrap()))
            .unwrap();
        editor
            .add_bond(AtomIndex::new(center), added, order)
            .unwrap();
        editor
            .atom_mut(AtomIndex::new(center))
            .unwrap()
            .set_formal_charge(charge);
        prune_ineligible_stereo(&mut editor);
        assert_eq!(editor.take_pruned_stereo(), [], "{text}");
        prune_ineligible_stereo(&mut editor);
        let after = center_element(&editor.finish().unwrap().0, center).unwrap();
        let (StereoElementKind::Tetrahedral(before), StereoElementKind::Tetrahedral(after)) =
            (&before.kind, &after.kind)
        else {
            panic!("{text}: tetrahedral elements");
        };
        let expected = before.carriers.map(|carrier| match carrier {
            StereoCarrier::ImplicitLonePair => StereoCarrier::Atom(added),
            other => other,
        });
        assert_eq!(after.carriers, expected, "{text}");
        assert_eq!(after.orientation, before.orientation, "{text}");
    }

    // A sulfoxide oxidized to a sulfone has two identical oxygens.
    let source = molecule("C[S@](=O)CC");
    let mut editor = source.edit();
    let oxygen = editor
        .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
        .unwrap();
    editor
        .add_bond(AtomIndex::new(1), oxygen, BondOrder::Double)
        .unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(
        editor.take_pruned_stereo(),
        pruned(&source, [StereoElementId::new(0)])
    );
}

#[test]
fn a_conversion_keeps_its_stereo_when_it_is_complete_at_the_check() {
    // A sulfoxide made a sulfonium oxide in one draft, in either order: the
    // S=O bond single, then the charges, or the charges, then the bond.
    let source = molecule("C[S@](=O)CC");
    let single = |editor: &mut kekule_core::topology::TopologyEditor| {
        let bond = editor
            .bond_between(AtomIndex::new(1), AtomIndex::new(2))
            .unwrap();
        editor.set_bond_order(bond, BondOrder::Single).unwrap();
    };
    let charges = |editor: &mut kekule_core::topology::TopologyEditor| {
        editor
            .atom_mut(AtomIndex::new(1))
            .unwrap()
            .set_formal_charge(1);
        editor
            .atom_mut(AtomIndex::new(2))
            .unwrap()
            .set_formal_charge(-1);
    };
    for bond_first in [true, false] {
        let mut editor = source.edit();
        if bond_first {
            single(&mut editor);
            charges(&mut editor);
        } else {
            charges(&mut editor);
            single(&mut editor);
        }
        prune_ineligible_stereo(&mut editor);
        assert_eq!(editor.take_pruned_stereo(), [], "bond first: {bond_first}");
        prune_ineligible_stereo(&mut editor);
        assert_eq!(
            canonical(&editor.finish().unwrap().0),
            "CC[S@+](C)[O-]",
            "bond first: {bond_first}"
        );
    }
    // Published after the bond alone, with its fixed count kept at none, the
    // sulfur is three-valent and neutral. (The bond alone settles the count
    // to a hydrogen.)
    let mut editor = source.edit();
    single(&mut editor);
    editor
        .atom_mut(AtomIndex::new(1))
        .unwrap()
        .set_hydrogens(kekule_core::molecule::ImplicitHydrogens::Fixed(0));
    prune_ineligible_stereo(&mut editor);
    assert_eq!(
        editor.take_pruned_stereo(),
        pruned(&source, [StereoElementId::new(0)])
    );

    // A quaternary carbon made nitrogen, then an ammonium, in one draft.
    let source = molecule("C[C@](CC)(CCC)CCCC");
    let mut editor = source.edit();
    set_element(&mut editor, 1, "N");
    editor
        .atom_mut(AtomIndex::new(1))
        .unwrap()
        .set_formal_charge(1);
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.take_pruned_stereo(), []);
    prune_ineligible_stereo(&mut editor);
    let (stepped, _) = editor.finish().unwrap();
    let mut editor = source.edit();
    editor
        .replace_atom(
            AtomIndex::new(1),
            Atom::new(Element::from_symbol("N").unwrap()).with_formal_charge(1),
        )
        .unwrap();
    prune_ineligible_stereo(&mut editor);
    let (one_step, _) = editor.finish().unwrap();
    assert_eq!(one_step.stereo_elements().count(), 1);
    assert_eq!(canonical(&stepped), canonical(&one_step));
    // Published as a neutral nitrogen, it has four bonds.
    let mut editor = source.edit();
    set_element(&mut editor, 1, "N");
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.finish().unwrap().0.stereo_elements().count(), 0);
}

#[test]
fn a_deleted_substituent_hands_its_place_to_the_hydrogen_it_leaves() {
    use kekule_core::molecule::ImplicitHydrogens::{Fixed, Inferred};
    let expected = canonical(&molecule("F[C@H](Cl)CC"));
    let fixed = molecule("F[C@](C)(Cl)CC");
    let inferred = {
        let mut editor = fixed.edit();
        editor
            .atom_mut(AtomIndex::new(1))
            .unwrap()
            .set_hydrogens(Inferred);
        prune_ineligible_stereo(&mut editor);
        editor.finish().unwrap().0
    };
    // An inferred count gains the hydrogen; a fixed one settles to it, and
    // stating it again changes nothing.
    for (name, source, count) in [
        ("inferred", &inferred, None),
        ("fixed", &fixed, Some(Fixed(1))),
    ] {
        let mut editor = source.edit();
        editor.delete_atom(AtomIndex::new(2)).unwrap();
        if let Some(count) = count {
            editor
                .atom_mut(AtomIndex::new(1))
                .unwrap()
                .set_hydrogens(count);
        }
        prune_ineligible_stereo(&mut editor);
        assert_eq!(editor.take_pruned_stereo(), [], "{name}");
        prune_ineligible_stereo(&mut editor);
        assert_eq!(canonical(&editor.finish().unwrap().0), expected, "{name}");
    }
    let mut editor = fixed.edit();
    editor.delete_atom(AtomIndex::new(2)).unwrap();
    assert_eq!(
        editor.atom(AtomIndex::new(1)).unwrap().hydrogens(),
        Fixed(1)
    );
    // A fixed count set back to none holds no hydrogen for the place, and a
    // second carrier deleted at the center leaves two hydrogens.
    editor
        .atom_mut(AtomIndex::new(1))
        .unwrap()
        .set_hydrogens(Fixed(0));
    prune_ineligible_stereo(&mut editor);
    assert_eq!(
        editor.take_pruned_stereo(),
        pruned(&fixed, [StereoElementId::new(0)])
    );
    let mut editor = inferred.edit();
    editor.delete_atom(AtomIndex::new(2)).unwrap();
    editor.delete_atom(AtomIndex::new(3)).unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(
        editor.take_pruned_stereo(),
        pruned(&inferred, [StereoElementId::new(0)])
    );
}

#[test]
fn an_element_edit_that_makes_a_biaryl_ring_symmetric_prunes_its_axis() {
    // A tetra-ortho-substituted biaryl, F and Cl on one ring and Br and I
    // on the other: atoms 7 and 8 are the axis ends, atoms 1 and 9 the
    // carriers, and atom 6 the chlorine.
    let mut editor = molecule("Fc1cccc(Cl)c1-c1c(Br)cccc1I").into_editor();
    let axis = editor
        .bond_between(AtomIndex::new(7), AtomIndex::new(8))
        .unwrap();
    editor
        .add_stereo_element(StereoElement::new(StereoElementKind::Axis(
            AxisStereo::new(
                axis,
                [
                    StereoCarrier::Atom(AtomIndex::new(1)),
                    StereoCarrier::Atom(AtomIndex::new(9)),
                ],
                Some(kekule_core::stereo::AxisOrientation::Clockwise),
            ),
        )))
        .unwrap();
    prune_ineligible_stereo(&mut editor);
    let (source, _) = editor.finish().unwrap();
    // Iodine made chlorine keeps the axis: each ring still has two
    // different ortho groups.
    let mut editor = source.edit();
    set_element(&mut editor, 15, "Cl");
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.take_pruned_stereo(), []);
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.finish().unwrap().0.stereo_elements().count(), 1);
    // Chlorine made fluorine gives the first ring two fluorines, so the
    // axis has no configuration left.
    let mut editor = source.edit();
    set_element(&mut editor, 6, "F");
    prune_ineligible_stereo(&mut editor);
    assert_eq!(
        editor.take_pruned_stereo(),
        pruned(&source, [StereoElementId::new(0)])
    );
    prune_ineligible_stereo(&mut editor);
    assert_eq!(editor.finish().unwrap().0.stereo_elements().count(), 0);
    // An axis bond made double is no axis.
    let mut editor = source.edit();
    editor.set_bond_order(axis, BondOrder::Double).unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(
        editor.take_pruned_stereo(),
        pruned(&source, [StereoElementId::new(0)])
    );
}

#[test]
fn inverted_elements_state_the_other_configuration_in_their_group() {
    for (text, other) in [
        ("F[C@H](Cl)Br", "F[C@@H](Cl)Br"),
        ("F/C=C/F", "F/C=C\\F"),
        ("CC=[C@]=CC", "CC=[C@@]=CC"),
    ] {
        let source = molecule(text);
        let mut editor = source.edit();
        let elements = source.stereo_elements().collect::<Vec<_>>();
        assert_eq!(elements.len(), 1, "{text}");
        let (id, element) = elements[0];
        editor
            .replace_stereo_element(id, element.inverted())
            .unwrap();
        let (inverted, _) = editor.finish().unwrap();
        assert_eq!(canonical(&inverted), canonical(&molecule(other)), "{text}");
    }
    // A grouped element keeps its group, and an unknown configuration stays
    // unknown.
    let grouped = molecule("F[C@H](Cl)[C@@H](Br)I |o1:1,3|");
    let (_, element) = grouped.stereo_elements().next().unwrap();
    assert!(element.group().is_some());
    assert_eq!(element.inverted().group(), element.group());
    assert_ne!(element.inverted(), *element);
    assert_eq!(element.inverted().inverted(), *element);
    let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
        unreachable!("a tetrahedral center");
    };
    let unknown = StereoElement::new(StereoElementKind::Tetrahedral(TetrahedralStereo::new(
        stereo.center,
        stereo.carriers,
        None,
    )));
    assert_eq!(unknown.inverted(), unknown);
}

#[test]
fn descriptors_have_opposites_and_grouped_names() {
    for descriptor in StereoDescriptor::ALL {
        assert_ne!(descriptor.opposite(), descriptor);
        assert_eq!(descriptor.opposite().opposite(), descriptor);
        assert_eq!(descriptor.grouped_name(None), descriptor.name());
        assert_eq!(
            descriptor.grouped_name(Some(StereoGroupKind::Absolute)),
            descriptor.name()
        );
        for kind in [StereoGroupKind::Or, StereoGroupKind::Relative] {
            assert_eq!(
                descriptor.grouped_name(Some(kind)),
                format!("{}*", descriptor.name())
            );
        }
    }
    let mixture = |descriptor: StereoDescriptor| {
        [StereoGroupKind::And, StereoGroupKind::Racemic]
            .map(|kind| descriptor.grouped_name(Some(kind)))
    };
    assert_eq!(mixture(StereoDescriptor::R), ["RS", "RS"]);
    assert_eq!(mixture(StereoDescriptor::S), ["SR", "SR"]);
    assert_eq!(mixture(StereoDescriptor::M), ["MP", "MP"]);
    assert_eq!(mixture(StereoDescriptor::P), ["PM", "PM"]);
    assert_eq!(mixture(StereoDescriptor::LowerR), ["r*", "r*"]);
    assert_eq!(mixture(StereoDescriptor::E), ["E*", "E*"]);
    assert_eq!(mixture(StereoDescriptor::SeqCis), ["seqCis*", "seqCis*"]);
}

#[test]
fn the_stereo_check_grows_linearly_with_the_molecules() {
    // A pass over the whole draft for each molecule with stereo makes eight
    // times the molecules cost about sixty-four times the time; a check in
    // time proportional to each molecule costs eight. One chemistry edit
    // makes `finish` check every element, and the best of five runs keeps
    // scheduling noise out of the ratio.
    let best = |molecules: usize| {
        // Atom maps keep the molecules apart, so none shares another's check.
        let source = molecule(
            &(1..=molecules)
                .map(|map| format!("[F:{map}][C@H](Cl)Br"))
                .collect::<Vec<_>>()
                .join("."),
        );
        assert_eq!(source.stereo_elements().count(), molecules);
        (0..5)
            .map(|_| {
                // A new water, bonded in the draft, is a chemistry edit.
                let mut editor = source.edit();
                let oxygen = editor
                    .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
                    .unwrap();
                let hydrogen = editor
                    .add_atom(Atom::new(Element::from_symbol("H").unwrap()))
                    .unwrap();
                editor
                    .add_bond(oxygen, hydrogen, BondOrder::Single)
                    .unwrap();
                let start = std::time::Instant::now();
                let (edited, _) = editor.finish().unwrap();
                let elapsed = start.elapsed();
                assert_eq!(edited.stereo_elements().count(), molecules);
                elapsed
            })
            .min()
            .unwrap()
    };
    let (small, large) = (best(500), best(4_000));
    let ratio = large.as_secs_f64() / small.as_secs_f64();
    assert!(
        ratio < 16.0,
        "{small:?} for 500 molecules, {large:?} for 4,000"
    );
}

#[test]
fn equal_molecules_share_their_stereo_check_and_others_keep_their_own() {
    // Bromine becomes chlorine in the first and third copies, which stay
    // equal to each other and lose their centers; the second keeps its own.
    let source = molecule("F[C@H](Cl)Br.F[C@H](Cl)Br.F[C@H](Cl)Br");
    let mut editor = source.edit();
    set_element(&mut editor, 3, "Cl");
    set_element(&mut editor, 11, "Cl");
    prune_ineligible_stereo(&mut editor);
    let (edited, _) = editor.finish().unwrap();
    let centers = edited
        .stereo_elements()
        .map(|(_, element)| match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => stereo.center.index(),
            _ => panic!("tetrahedral stereo"),
        })
        .collect::<Vec<_>>();
    assert_eq!(centers, [5]);
}

/// A subset that cuts a bond keeps a stereo element on a center the cut made
/// degenerate: the core crate judges no symmetry. Stereo cleanup, the
/// chemistry step for a topology a core operation returns, removes and
/// reports it.
#[test]
fn a_cutting_subset_keeps_a_degenerate_center_for_cleanup_to_remove() {
    use kekule_chem::smiles::SmilesWriteOptions;
    use kekule_chem::stereo::cleanup::{cleanup_stereo, plan_stereo_cleanup};
    use kekule_core::topology::AtomSelection;

    // (R)-butan-2-ol without its last methyl is propan-2-ol, whose
    // carbinol carbon holds two methyl groups.
    let butanol = molecule("C[C@@H](O)CC");
    let kept = AtomSelection::from_atoms(butanol.clone(), (0..4).map(AtomIndex::new)).unwrap();
    let (subset, _) = butanol.subset(&kept).unwrap();
    let stereo = subset.stereo_elements().collect::<Vec<_>>();
    assert_eq!(stereo.len(), 1);
    let (id, element) = stereo[0];
    assert_eq!(
        element.kind.focus(),
        butanol.stereo_elements().next().unwrap().1.kind.focus()
    );

    let plan = plan_stereo_cleanup(&subset, Default::default()).unwrap();
    assert_eq!(plan.removed_elements, [id]);
    assert!(plan.unclassified_elements.is_empty());
    let (cleaned, _, report) = cleanup_stereo(&subset, Default::default()).unwrap();
    assert_eq!(report, plan);
    assert_eq!(cleaned.stereo_elements().count(), 0);

    let canonical = |topology: &Topology| {
        let perception = Perception::of(topology).unwrap();
        let perceived = Perceived::new(topology, &perception).unwrap();
        kekule_chem::smiles::write(perceived, SmilesWriteOptions::canonical())
            .unwrap()
            .0
    };
    assert_eq!(canonical(&cleaned), canonical(&molecule("CC(C)O")));
}
