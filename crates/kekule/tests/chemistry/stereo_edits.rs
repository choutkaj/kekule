use std::sync::Arc;

use kekule::topology::{BondIndex, Topology};
use kekule::{
    molecule::{Atom, AtomIndex, Bond, BondIndex, BondOrder, Element, Molecule, MoleculeError},
    stereo::{
        AxisStereo, StereoCarrier, StereoDescriptor, StereoElement, StereoElementId,
        StereoElementKind, StereoGroup, StereoGroupKind, TetrahedralStereo,
    },
};

fn molecule(text: &str) -> Molecule {
    kekule::smiles::to_molecules(text).unwrap().pop().unwrap()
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
    for operation in 0..3 {
        let mut editor = source.to_editor();
        match operation {
            0 => editor.set_bond_order(bond, BondOrder::Single).unwrap(),
            1 => editor.bond_mut(bond).unwrap().set_order(BondOrder::Single),
            _ => {
                editor
                    .replace_bond(bond, Bond::new(b, a, BondOrder::Single))
                    .unwrap();
            }
        }
        assert_eq!(
            editor.pruned_stereo_elements(),
            [StereoElementId::new(0)],
            "operation {operation}"
        );
        editor.validate().unwrap();
        let result = editor.try_finish().unwrap();
        assert_eq!(result.bond(bond).unwrap().order(), BondOrder::Single);
        assert_eq!(result.stereo_elements().count(), 0);
        let text = kekule::smiles::write(&result, kekule::smiles::SmilesWriteOptions::isomeric())
            .map(|(text, _)| text)
            .unwrap();
        let reparsed = molecule(&text);
        assert_eq!(reparsed.stereo_elements().count(), 0);
        assert_eq!(
            kekule::smiles::write(&result, kekule::smiles::SmilesWriteOptions::canonical())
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
    let source = editor.finish().unwrap();
    let mut editor = source.to_editor();
    editor.set_bond_order(bonds[0], BondOrder::Double).unwrap();
    assert_eq!(editor.clone().finish().unwrap(), source);
    editor.set_bond_order(bonds[0], BondOrder::Single).unwrap();
    let retained = editor.stereo_element_ids().next().unwrap();
    assert_eq!(editor.stereo_element_ids().count(), 1);
    assert_eq!(editor.stereo_group(group).unwrap().members, vec![retained]);
    assert_eq!(
        editor.stereo_element(retained).unwrap().group(),
        Some(group)
    );
    let mut editor = editor.finish().unwrap().into_editor();
    editor.set_bond_order(bonds[1], BondOrder::Single).unwrap();
    let result = editor.finish().unwrap();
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
    let mut editor = source.to_editor();
    editor.set_bond_order(focus, BondOrder::Single).unwrap();
    let before = format!("{editor:?}");
    assert!(editor.add_stereo_element(invalid.clone()).is_err());
    assert!(editor
        .replace_stereo_element(retained_element, invalid)
        .is_err());
    assert_eq!(format!("{editor:?}"), before);
    assert_eq!(editor.finish().unwrap().stereo_elements().count(), 1);
}

#[test]
fn topology_order_changes_publish_without_stale_double_bond_stereo() {
    for replacement in [false, true] {
        let source = Arc::new(Topology::from_molecule((molecule("F/C=C/F")).clone()).unwrap());
        let mut editor = source.to_editor();
        let (id, bond) = editor
            .bonds()
            .find(|(_, bond)| bond.order == BondOrder::Double)
            .unwrap();
        if replacement {
            editor
                .replace_bond(
                    id,
                    kekule::topology::edit::EditBond::new(bond.a(), bond.b(), BondOrder::Single),
                )
                .unwrap();
        } else {
            editor.set_bond_order(id, BondOrder::Single).unwrap();
        }
        let target = editor.finish().unwrap();
        let definition = target.instances().next().unwrap();
        assert_eq!(definition.molecule().stereo_elements().count(), 0);
        assert_eq!(
            source
                .instances()
                .next()
                .unwrap()
                .molecule()
                .stereo_elements()
                .count(),
            1
        );
    }
}

#[test]
fn bond_edits_prune_exactly_the_stereo_they_invalidate() {
    // Atoms: center 0, F 1, Cl 2, ring atoms 3-5. Bonds 3 and 4 are ring bonds
    // away from the center; bond 2 joins the center to the ring.
    let source = molecule("[C@@H](F)(Cl)C1CC1");
    let element = StereoElementId::new(0);
    // A new bond to the center (atom 0) adds a neighbor its carriers do not
    // list, so the assertion is pruned, whatever unrelated edits accompany
    // it. Bonds elsewhere, even to a carrier such as F, leave it intact.
    for (anchor, deleted, pruned) in [
        (0, None, vec![element]),
        (0, Some(4), vec![element]),
        (0, Some(3), vec![element]),
        (4, None, vec![]),
        (3, Some(4), vec![]),
        (1, Some(3), vec![]),
    ] {
        let mut editor = source.to_editor();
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
        assert_eq!(editor.pruned_stereo_elements(), pruned, "{row}");
        assert_eq!(editor.take_pruned_stereo_elements(), pruned, "{row}");
        assert_eq!(editor.pruned_stereo_elements(), [], "{row}");
        let result = editor.finish().unwrap();
        assert_eq!(result.stereo_elements().count(), 1 - pruned.len(), "{row}");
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
    let source = source.finish().unwrap();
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
        let mut editor = source.to_editor();
        if batch {
            editor.delete_bonds([removed]).unwrap();
        } else {
            editor.delete_bond(removed).unwrap();
        }
        assert!(editor.stereo_element(elements[0]).is_none());
        assert_eq!(editor.pruned_stereo_elements(), [elements[0]]);
        assert_eq!(
            editor.stereo_element(elements[1]).unwrap(),
            source.stereo_element(elements[1]).unwrap()
        );
        assert_eq!(
            editor.stereo_group(group).unwrap().members,
            vec![elements[1]]
        );
        editor.validate().unwrap();
        let result = editor.try_finish().unwrap();
        // Enhanced groups have a separate export capability; test carrier export
        // on an ungrouped copy after asserting the preserved group above.
        let mut ungrouped = result.to_editor();
        ungrouped.remove_stereo_group(group).unwrap();
        // Deleting the bond leaves the fixed-H carbon under-coordinated without
        // asserting a radical. Explicitly cap that site for the export check.
        ungrouped
            .atom_mut(stereo.center)
            .unwrap()
            .set_hydrogens(kekule::molecule::ImplicitHydrogens::Fixed(1));
        let text = kekule::smiles::write(
            &ungrouped.finish().unwrap(),
            kekule::smiles::SmilesWriteOptions::isomeric(),
        )
        .map(|(text, _)| text)
        .unwrap();
        assert_eq!(molecule(&text).stereo_elements().count(), 1);
    }
    let topology = Arc::new(Topology::from_molecule(source.clone()).unwrap());
    let instance = topology.instances().next().unwrap().id();
    let mut editor = topology.to_editor();
    let bond = editor
        .bond_handle(BondIndex::new(instance, removed))
        .unwrap();
    editor.delete_bond(bond).unwrap();
    let result = editor.finish().unwrap();
    let result = result.instances().next().unwrap();
    assert_eq!(result.molecule().stereo_elements().count(), 1);
    let mut ungrouped = result.molecule().to_editor();
    for group in result.molecule().stereo_groups().map(|(id, _)| id) {
        ungrouped.remove_stereo_group(group).unwrap();
    }
    ungrouped
        .atom_mut(stereo.center)
        .unwrap()
        .set_hydrogens(kekule::molecule::ImplicitHydrogens::Fixed(1));
    kekule::smiles::write(
        &ungrouped.finish().unwrap(),
        kekule::smiles::SmilesWriteOptions::isomeric(),
    )
    .map(|(text, _)| text)
    .unwrap();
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
        axis.finish().unwrap(),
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
        let mut editor = source.to_editor();
        let before = format!("{editor:?}");
        assert!(matches!(
            editor.add_stereo_element(invalid.clone()),
            Err(MoleculeError::InvalidStereoReference(_))
        ));
        assert!(matches!(
            editor.replace_stereo_element(id, invalid),
            Err(MoleculeError::InvalidStereoReference(_))
        ));
        assert_eq!(format!("{editor:?}"), before);
        assert_eq!(editor.finish().unwrap(), source);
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
        let mut editor = source.to_editor();
        assert!(matches!(
            editor.add_stereo_element(element.clone()),
            Err(MoleculeError::InvalidStereoReference(_))
        ));
        assert!(matches!(
            editor.replace_stereo_element(id, element),
            Err(MoleculeError::InvalidStereoReference(_))
        ));
        assert_eq!(editor.finish().unwrap(), source);
    }

    // A group whose members change after construction is checked too.
    let mut group = StereoGroup::new(StereoGroupKind::Racemic, vec![id]);
    group.members.push(id);
    let mut editor = source.to_editor();
    assert!(matches!(
        editor.add_stereo_group(group),
        Err(MoleculeError::InvalidStereoReference(_))
    ));
    assert_eq!(editor.finish().unwrap(), source);
}

/// Canonical isomeric SMILES of `molecule`, perceived.
fn canonical(molecule: &Molecule) -> String {
    let mut molecule = molecule.clone();
    molecule.perceive().unwrap();
    kekule::smiles::write(&molecule, kekule::smiles::SmilesWriteOptions::canonical())
        .map(|(text, _)| text)
        .unwrap()
}

/// The stored elements of `molecule` by focus, as `C1` for a center and
/// `1=2` for a double bond.
fn foci(molecule: &Molecule) -> Vec<String> {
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

fn set_element(editor: &mut kekule::molecule::MoleculeEditor, atom: u32, symbol: &str) {
    editor
        .atom_mut(AtomIndex::new(atom))
        .unwrap()
        .set_element(Element::from_symbol(symbol).unwrap());
}

#[test]
fn chemistry_edits_prune_stereo_whose_focus_they_remove() {
    use kekule::molecule::ImplicitHydrogens::Fixed;
    // (R)-butan-2-ol, C[C@@H](O)CC: atom 1 is the center, with a fixed
    // hydrogen, and atom 2 the oxygen.
    type Edit = fn(&mut kekule::molecule::MoleculeEditor);
    let edits: [(&str, Edit, Option<&str>); 5] = [
        // Butan-2-one: a carbonyl carbon is no center.
        (
            "C-O made double",
            |editor| {
                let bond = editor.bond_between(AtomIndex::new(1), AtomIndex::new(2)).unwrap();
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
        let mut editor = source.to_editor();
        edit(&mut editor);
        editor
            .validate()
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(
            editor.take_pruned_stereo_elements(),
            [StereoElementId::new(0)],
            "{name}"
        );
        let edited = editor.finish().unwrap();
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
    type Edit = fn(&mut kekule::molecule::MoleculeEditor);
    let edits: [(&str, Edit); 3] = [
        ("C-O made double with the hydrogen kept", |editor| {
            let bond = editor.bond_between(AtomIndex::new(1), AtomIndex::new(2)).unwrap();
            editor.set_bond_order(bond, BondOrder::Double).unwrap();
        }),
        ("center made N with the hydrogen kept", |editor| {
            set_element(editor, 1, "N")
        }),
        ("center hydrogens set to none", |editor| {
            editor
                .atom_mut(AtomIndex::new(1))
                .unwrap()
                .set_hydrogens(kekule::molecule::ImplicitHydrogens::Fixed(0));
        }),
    ];
    let source = molecule("C[C@@H](O)CC");
    for (name, edit) in edits {
        let mut editor = source.to_editor();
        edit(&mut editor);
        assert_eq!(
            editor.take_pruned_stereo_elements(),
            [StereoElementId::new(0)],
            "{name}"
        );
        let mut editor = source.to_editor();
        edit(&mut editor);
        assert_eq!(
            editor.finish().unwrap().stereo_elements().count(),
            0,
            "{name}"
        );
        let mut editor = source.to_editor();
        edit(&mut editor);
        assert_eq!(
            editor.try_finish().ok().unwrap().stereo_elements().count(),
            0,
            "{name}"
        );
    }
}

#[test]
fn publication_prunes_stereo_that_chemistry_edits_leave_without_a_focus() {
    let source = molecule("C[C@@H](O)CC");
    let bond = source.bond_between(AtomIndex::new(1), AtomIndex::new(2)).unwrap();
    let ketone = |editor: &mut kekule::molecule::MoleculeEditor| {
        editor.set_bond_order(bond, BondOrder::Double).unwrap();
        editor
            .atom_mut(AtomIndex::new(1))
            .unwrap()
            .set_hydrogens(kekule::molecule::ImplicitHydrogens::Fixed(0));
    };
    let mut editor = source.to_editor();
    ketone(&mut editor);
    // Nothing is pruned until the draft is checked.
    assert_eq!(editor.pruned_stereo_elements(), []);
    let published = editor.finish().unwrap();
    assert_eq!(published.stereo_elements().count(), 0);
    assert_eq!(canonical(&published), "CCC(C)=O");

    // try_finish hands back the pruned draft on failure.
    let mut editor = source.to_editor();
    ketone(&mut editor);
    let carbon = editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    let mut draft = editor.try_finish().unwrap_err().into_draft();
    assert_eq!(draft.pruned_stereo_elements(), [StereoElementId::new(0)]);
    draft.delete_atom(carbon).unwrap();
    assert_eq!(draft.finish().unwrap().stereo_elements().count(), 0);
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
        let mut editor = source.to_editor();
        {
            let mut edited = editor.atom_mut(AtomIndex::new(atom)).unwrap();
            edited.set_element(Element::from_symbol(symbol).unwrap());
            edited.set_formal_charge(charge);
        }
        assert_eq!(editor.take_pruned_stereo_elements(), [], "{text}");
        assert_eq!(
            editor.finish().unwrap().stereo_elements().count(),
            source.stereo_elements().count(),
            "{text}"
        );
    }
}

#[test]
fn a_carrier_edit_that_repeats_a_terminal_ligand_prunes_the_center() {
    // CHFClBr with Cl made F is CHF2Br, which has no center.
    let source = molecule("F[C@H](Cl)Br");
    let mut editor = source.to_editor();
    set_element(&mut editor, 2, "F");
    assert_eq!(
        editor.take_pruned_stereo_elements(),
        [StereoElementId::new(0)]
    );
    assert_eq!(canonical(&editor.finish().unwrap()), "FC(F)Br");
}

#[test]
fn an_alkene_end_made_cumulated_loses_its_double_bond_stereo() {
    // (E)-but-2-ene with C1-C2 made double is buta-1,2-diene, an allene
    // whose CH2 end leaves it no axial stereo.
    let source = molecule("C/C=C/C");
    let mut editor = source.to_editor();
    let bond = source.bond_between(AtomIndex::new(0), AtomIndex::new(1)).unwrap();
    editor.set_bond_order(bond, BondOrder::Double).unwrap();
    assert_eq!(
        editor.take_pruned_stereo_elements(),
        [StereoElementId::new(0)]
    );
    assert_eq!(canonical(&editor.finish().unwrap()), "C=C=CC");

    // A methyl made an ethyl keeps the double bond stereo.
    let mut editor = source.to_editor();
    let carbon = editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    editor
        .add_bond(AtomIndex::new(0), carbon, BondOrder::Single)
        .unwrap();
    assert_eq!(editor.take_pruned_stereo_elements(), []);
    assert_eq!(
        canonical(&editor.finish().unwrap()),
        canonical(&molecule("CC/C=C/C"))
    );
}

#[test]
fn opening_an_aziridine_prunes_its_nitrogen_center() {
    // An aziridine nitrogen does not invert; opened, it is an amine that does.
    let source = molecule("C[N@]1CC1(C)C");
    assert_eq!(foci(&source), ["N1"]);
    let ring = source.bond_between(AtomIndex::new(2), AtomIndex::new(3)).unwrap();
    let mut editor = source.to_editor();
    editor.delete_bond(ring).unwrap();
    assert_eq!(
        editor.take_pruned_stereo_elements(),
        [StereoElementId::new(0)]
    );
    assert_eq!(editor.finish().unwrap().stereo_elements().count(), 0);
}

#[test]
fn implicit_hydrogen_carriers_must_match_inferred_counts() {
    // The middle carbon of CC(=C)F infers no hydrogen, so a center that
    // names an implicit hydrogen there is refused.
    let mut editor = molecule("CC(=C)F").into_editor();
    let center = AtomIndex::new(1);
    let element = StereoElement::new(StereoElementKind::Tetrahedral(
        kekule::stereo::TetrahedralStereo::new(
            center,
            [
                StereoCarrier::Atom(AtomIndex::new(0)),
                StereoCarrier::Atom(AtomIndex::new(2)),
                StereoCarrier::Atom(AtomIndex::new(3)),
                StereoCarrier::ImplicitHydrogen,
            ],
            Some(kekule::stereo::TetrahedralOrientation::Clockwise),
        ),
    ));
    assert_eq!(
        editor.add_stereo_element(element),
        Err(MoleculeError::InvalidStereoReference(
            kekule::stereo::StereoViolation::ImplicitHydrogenCarrierMismatch {
                element: StereoElementId::new(0),
                atom: center,
                implicit_hydrogens: 0,
            }
        ))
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
        explicit.perceive().unwrap();
        explicit.add_hydrogens(Default::default()).unwrap();
        assert_eq!(canonical(&explicit), canonical(&source), "{text}");
        let mut implicit = explicit.clone();
        implicit.perceive().unwrap();
        implicit.remove_hydrogens().unwrap();
        assert_eq!(canonical(&implicit), canonical(&source), "{text}");
    }
}

/// The molecule of `text` with atom `deleted` deleted and its stereo and
/// groups stated again after the edit, so the edit's own check leaves them
/// for cleanup, as input would not.
fn restated_after_deletion(text: &str, deleted: u32) -> Molecule {
    let mut editor = molecule(text).to_editor();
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
    editor.finish().unwrap()
}

#[test]
fn symmetry_cleanup_removes_a_center_an_edit_made_symmetric() {
    // Hexan-3-ol loses its terminal carbon and becomes 3-pentanol: the
    // center stays locally eligible, but its two ethyls are equivalent. The
    // edit's own check prunes it, and cleanup removes the same center stated
    // again after the edit.
    let mut editor = molecule("CCC[C@H](O)CC").to_editor();
    editor.delete_atom(AtomIndex::new(0)).unwrap();
    let asserted = editor.stereo_element_ids().collect::<Vec<_>>();
    assert_eq!(asserted.len(), 1, "graph edits keep the center");
    assert_eq!(editor.take_pruned_stereo_elements(), asserted);

    let mut editor = restated_after_deletion("CCC[C@H](O)CC", 0).to_editor();
    let asserted = editor.stereo_element_ids().collect::<Vec<_>>();
    assert_eq!(asserted.len(), 1);
    let report = kekule::stereo::cleanup::cleanup_stereo(&mut editor, Default::default()).unwrap();

    assert_eq!(report.removed_elements(), asserted);
    assert_eq!(report.unclassified_elements(), []);
    assert_eq!(editor.finish().unwrap().stereo_elements().count(), 0);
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
        let mut editor = source.to_editor();

        let report =
            kekule::stereo::cleanup::cleanup_stereo(&mut editor, Default::default()).unwrap();

        assert_eq!(report.removed_elements().len(), 1, "{tag}");
        let cleaned = editor.finish().unwrap();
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
fn center_element(molecule: &Molecule, center: u32) -> Option<StereoElement> {
    molecule
        .stereo_elements()
        .find(|(_, element)| {
            matches!(&element.kind, StereoElementKind::Tetrahedral(stereo)
                if stereo.center == AtomIndex::new(center))
        })
        .map(|(_, element)| element.clone())
}

fn add_methyl(editor: &mut kekule::molecule::MoleculeEditor, atom: u32) -> AtomIndex {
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
        let mut editor = molecule("CN(CC)CCC").to_editor();
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
                kekule::stereo::TetrahedralStereo::new(
                    AtomIndex::new(1),
                    [
                        StereoCarrier::Atom(AtomIndex::new(0)),
                        StereoCarrier::ImplicitLonePair,
                        StereoCarrier::Atom(AtomIndex::new(2)),
                        StereoCarrier::Atom(AtomIndex::new(4)),
                    ],
                    Some(kekule::stereo::TetrahedralOrientation::Clockwise),
                ),
            )))
            .unwrap();
        editor.finish().unwrap()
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
        type Edit = fn(&mut kekule::molecule::MoleculeEditor, u32);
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
            let mut editor = source.to_editor();
            edit(&mut editor, remote);
            assert_eq!(editor.take_pruned_stereo_elements(), [], "{text}: {name}");
            assert_eq!(
                editor.finish().unwrap().stereo_elements().count(),
                count,
                "{text}: {name}"
            );
        }
    }
}

#[test]
fn edits_prune_a_center_their_symmetry_removes_however_far() {
    type Edit = fn(&mut kekule::molecule::MoleculeEditor);
    let cases: [(&str, &str, Edit); 5] = [
        ("[2H]C[C@H](C)O", "D made protium", |editor| {
            editor.atom_mut(AtomIndex::new(0)).unwrap().set_isotope(None);
        }),
        ("[2H]C[C@H](C)O", "D deleted", |editor| {
            editor.delete_atom(AtomIndex::new(0)).unwrap();
        }),
        ("[2H]C[C@H](C)O", "D replaced by H", |editor| {
            editor
                .replace_atom(
                    AtomIndex::new(0),
                    Atom::new(Element::from_symbol("H").unwrap())
                        .with_hydrogens(kekule::molecule::ImplicitHydrogens::Fixed(0)),
                )
                .unwrap();
        }),
        ("[2H]C/C(C)=C/C", "D made protium", |editor| {
            editor.atom_mut(AtomIndex::new(0)).unwrap().set_isotope(None);
        }),
        ("FC[C@H](C)O", "F made H", |editor| {
            editor
                .replace_atom(
                    AtomIndex::new(0),
                    Atom::new(Element::from_symbol("H").unwrap())
                        .with_hydrogens(kekule::molecule::ImplicitHydrogens::Fixed(0)),
                )
                .unwrap();
        }),
    ];
    for (text, name, edit) in cases {
        let source = molecule(text);
        assert_eq!(source.stereo_elements().count(), 1, "{text}");
        let mut editor = source.to_editor();
        edit(&mut editor);
        assert_eq!(
            editor.take_pruned_stereo_elements(),
            [StereoElementId::new(0)],
            "{text}: {name}"
        );
        assert_eq!(
            editor.finish().unwrap().stereo_elements().count(),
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
        let mut editor = source.to_editor();
        let added = editor
            .add_atom(Atom::new(Element::from_symbol(symbol).unwrap()))
            .unwrap();
        editor.add_bond(AtomIndex::new(center), added, order).unwrap();
        editor
            .atom_mut(AtomIndex::new(center))
            .unwrap()
            .set_formal_charge(charge);
        assert_eq!(editor.take_pruned_stereo_elements(), [], "{text}");
        let after = center_element(&editor.finish().unwrap(), center).unwrap();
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
    let mut editor = source.to_editor();
    let oxygen = editor
        .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
        .unwrap();
    editor
        .add_bond(AtomIndex::new(1), oxygen, BondOrder::Double)
        .unwrap();
    assert_eq!(
        editor.take_pruned_stereo_elements(),
        [StereoElementId::new(0)]
    );
}

#[test]
fn a_conversion_keeps_its_stereo_when_it_is_complete_at_the_check() {
    // A sulfoxide made a sulfonium oxide in one draft: the S=O bond single,
    // then the charges.
    let source = molecule("C[S@](=O)CC");
    let single = |editor: &mut kekule::molecule::MoleculeEditor| {
        let bond = editor.bond_between(AtomIndex::new(1), AtomIndex::new(2)).unwrap();
        editor.set_bond_order(bond, BondOrder::Single).unwrap();
    };
    let mut editor = source.to_editor();
    single(&mut editor);
    editor
        .atom_mut(AtomIndex::new(1))
        .unwrap()
        .set_formal_charge(1);
    editor
        .atom_mut(AtomIndex::new(2))
        .unwrap()
        .set_formal_charge(-1);
    assert_eq!(editor.take_pruned_stereo_elements(), []);
    assert_eq!(canonical(&editor.finish().unwrap()), "CC[S@+](C)[O-]");
    // Published after the bond alone, the sulfur is three-valent and neutral.
    let mut editor = source.to_editor();
    single(&mut editor);
    assert_eq!(
        editor.take_pruned_stereo_elements(),
        [StereoElementId::new(0)]
    );

    // A quaternary carbon made nitrogen, then an ammonium, in one draft.
    let source = molecule("C[C@](CC)(CCC)CCCC");
    let mut editor = source.to_editor();
    set_element(&mut editor, 1, "N");
    editor
        .atom_mut(AtomIndex::new(1))
        .unwrap()
        .set_formal_charge(1);
    assert_eq!(editor.take_pruned_stereo_elements(), []);
    let stepped = editor.finish().unwrap();
    let mut editor = source.to_editor();
    editor
        .replace_atom(
            AtomIndex::new(1),
            Atom::new(Element::from_symbol("N").unwrap()).with_formal_charge(1),
        )
        .unwrap();
    let one_step = editor.finish().unwrap();
    assert_eq!(one_step.stereo_elements().count(), 1);
    assert_eq!(canonical(&stepped), canonical(&one_step));
    // Published as a neutral nitrogen, it has four bonds.
    let mut editor = source.to_editor();
    set_element(&mut editor, 1, "N");
    assert_eq!(editor.finish().unwrap().stereo_elements().count(), 0);
}

#[test]
fn a_deleted_substituent_hands_its_place_to_the_hydrogen_it_leaves() {
    use kekule::molecule::ImplicitHydrogens::{Fixed, Inferred};
    let expected = canonical(&molecule("F[C@H](Cl)CC"));
    let fixed = molecule("F[C@](C)(Cl)CC");
    let inferred = {
        let mut editor = fixed.to_editor();
        editor
            .atom_mut(AtomIndex::new(1))
            .unwrap()
            .set_hydrogens(Inferred);
        editor.finish().unwrap()
    };
    // An inferred count gains the hydrogen; a fixed one is set to it.
    for (name, source, count) in [
        ("inferred", &inferred, None),
        ("fixed", &fixed, Some(Fixed(1))),
    ] {
        let mut editor = source.to_editor();
        editor.delete_atom(AtomIndex::new(2)).unwrap();
        if let Some(count) = count {
            editor
                .atom_mut(AtomIndex::new(1))
                .unwrap()
                .set_hydrogens(count);
        }
        assert_eq!(editor.take_pruned_stereo_elements(), [], "{name}");
        assert_eq!(canonical(&editor.finish().unwrap()), expected, "{name}");
    }
    // A fixed count left at none holds no hydrogen for the place, and a
    // second carrier deleted at the center leaves two hydrogens.
    let mut editor = fixed.to_editor();
    editor.delete_atom(AtomIndex::new(2)).unwrap();
    assert_eq!(
        editor.take_pruned_stereo_elements(),
        [StereoElementId::new(0)]
    );
    let mut editor = inferred.to_editor();
    editor.delete_atom(AtomIndex::new(2)).unwrap();
    editor.delete_atom(AtomIndex::new(3)).unwrap();
    assert_eq!(
        editor.take_pruned_stereo_elements(),
        [StereoElementId::new(0)]
    );
}

#[test]
fn an_element_edit_that_makes_a_biaryl_ring_symmetric_prunes_its_axis() {
    // A tetra-ortho-substituted biaryl, F and Cl on one ring and Br and I
    // on the other: atoms 7 and 8 are the axis ends, atoms 1 and 9 the
    // carriers, and atom 6 the chlorine.
    let mut editor = molecule("Fc1cccc(Cl)c1-c1c(Br)cccc1I").into_editor();
    let axis = editor.bond_between(AtomIndex::new(7), AtomIndex::new(8)).unwrap();
    editor
        .add_stereo_element(StereoElement::new(StereoElementKind::Axis(
            AxisStereo::new(
                axis,
                [
                    StereoCarrier::Atom(AtomIndex::new(1)),
                    StereoCarrier::Atom(AtomIndex::new(9)),
                ],
                Some(kekule::stereo::AxisOrientation::Clockwise),
            ),
        )))
        .unwrap();
    let source = editor.finish().unwrap();
    // Iodine made chlorine keeps the axis: each ring still has two
    // different ortho groups.
    let mut editor = source.to_editor();
    set_element(&mut editor, 15, "Cl");
    assert_eq!(editor.take_pruned_stereo_elements(), []);
    assert_eq!(editor.finish().unwrap().stereo_elements().count(), 1);
    // Chlorine made fluorine gives the first ring two fluorines, so the
    // axis has no configuration left.
    let mut editor = source.to_editor();
    set_element(&mut editor, 6, "F");
    assert_eq!(
        editor.take_pruned_stereo_elements(),
        [StereoElementId::new(0)]
    );
    assert_eq!(editor.finish().unwrap().stereo_elements().count(), 0);
    // An axis bond made double is no axis.
    let mut editor = source.to_editor();
    editor.set_bond_order(axis, BondOrder::Double).unwrap();
    assert_eq!(
        editor.take_pruned_stereo_elements(),
        [StereoElementId::new(0)]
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
        let mut editor = source.to_editor();
        let elements = source.stereo_elements().collect::<Vec<_>>();
        assert_eq!(elements.len(), 1, "{text}");
        let (id, element) = elements[0];
        editor
            .replace_stereo_element(id, element.inverted())
            .unwrap();
        let inverted = editor.finish().unwrap();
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
