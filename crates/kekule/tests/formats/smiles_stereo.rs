use std::collections::BTreeMap;
use std::num::NonZeroU32;

use kekule::{
    molecule::{Molecule, MoleculeEditor, MoleculeError},
    stereo::{
        cleanup::StereoCandidate, DoubleBondOrientation, StereoCarrier, StereoDescriptor,
        StereoElement, StereoElementKind,
    },
};
use kekule::{smiles, stereo};

fn molecule(source: &str) -> Molecule {
    smiles::to_molecules(source).unwrap().pop().unwrap()
}

#[test]
fn every_conjugated_diene_and_triene_configuration_round_trips() {
    for double_bonds in [2, 3] {
        // Include both equivalent global slash gauges for every E/Z combination.
        for pattern in 0..(1 << (double_bonds + 1)) {
            let direction = |index| {
                if pattern & (1 << index) == 0 {
                    '/'
                } else {
                    '\\'
                }
            };
            let mut source = String::from("F");
            for index in 0..double_bonds {
                source.push(direction(index));
                source.push_str("C=C");
            }
            source.push(direction(double_bonds));
            source.push('F');
            for perceive in [false, true] {
                let mut original = molecule(&source);
                if perceive {
                    original.perceive().unwrap();
                }
                let written =
                    smiles::write(&original, smiles::SmilesWriteOptions::isomeric()).unwrap();
                let restored = molecule(&written);
                assert_eq!(
                    original
                        .stereo_elements()
                        .map(|(_, s)| s)
                        .collect::<Vec<_>>(),
                    restored
                        .stereo_elements()
                        .map(|(_, s)| s)
                        .collect::<Vec<_>>(),
                    "{source} -> {written}"
                );
                assert_eq!(restored.stereo_elements().count(), double_bonds);
                assert_eq!(
                    smiles::write(&restored, smiles::SmilesWriteOptions::isomeric()).unwrap(),
                    written
                );
            }
        }
    }
}

fn mapped_polyene(source: &Molecule, reverse: bool) -> Molecule {
    let mut editor = MoleculeEditor::new();
    let mut atom_ids = source.atom_ids().collect::<Vec<_>>();
    let mut bonds = source.bonds().collect::<Vec<_>>();
    if reverse {
        atom_ids.reverse();
        bonds.reverse();
    }
    let atoms = atom_ids
        .into_iter()
        .map(|id| {
            let atom = source
                .atom(id)
                .unwrap()
                .clone()
                .with_atom_map(NonZeroU32::new(id.raw() + 1));
            (id, editor.add_atom(atom).unwrap())
        })
        .collect::<BTreeMap<_, _>>();
    let bonds = bonds
        .into_iter()
        .map(|(id, bond)| {
            let (a, b) = if reverse {
                (bond.b(), bond.a())
            } else {
                bond.endpoints()
            };
            (
                id,
                editor.add_bond(atoms[&a], atoms[&b], bond.order()).unwrap(),
            )
        })
        .collect::<BTreeMap<_, _>>();
    let carrier = |carrier| match carrier {
        StereoCarrier::Atom(id) => StereoCarrier::Atom(atoms[&id]),
        other => other,
    };
    for (_, element) in source.stereo_elements() {
        let StereoElementKind::DoubleBond(mut stereo) = element.kind.clone() else {
            panic!("expected double-bond assertion");
        };
        stereo.bond = bonds[&stereo.bond];
        stereo.left = atoms[&stereo.left];
        stereo.right = atoms[&stereo.right];
        stereo.left_carrier = carrier(stereo.left_carrier);
        stereo.right_carrier = carrier(stereo.right_carrier);
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(stereo)))
            .unwrap();
    }
    editor.finish().unwrap()
}

fn mapped_cip(molecule: &mut Molecule) -> BTreeMap<(u32, u32), StereoDescriptor> {
    molecule.perceive().unwrap();
    stereo::cip::assign_cip_descriptors(molecule, Default::default()).unwrap();
    molecule
        .stereo_elements()
        .map(|(id, element)| {
            let StereoElementKind::DoubleBond(stereo) = &element.kind else {
                panic!("expected double-bond assertion");
            };
            let left = molecule
                .atom(stereo.left)
                .unwrap()
                .atom_map()
                .unwrap()
                .get();
            let right = molecule
                .atom(stereo.right)
                .unwrap()
                .atom_map()
                .unwrap()
                .get();
            (
                (left.min(right), left.max(right)),
                molecule
                    .perception()
                    .cip()
                    .and_then(|cip| cip.cip_descriptor(id))
                    .unwrap(),
            )
        })
        .collect()
}

#[test]
fn conjugated_stereo_export_is_independent_of_atom_bond_and_endpoint_numbering() {
    let source = molecule("F/C=C\\C=C/C=C\\F");
    let mut baseline = mapped_polyene(&source, false);
    let expected = mapped_cip(&mut baseline);
    assert_eq!(expected.len(), 3);
    for reverse in [false, true] {
        let mut original = mapped_polyene(&source, reverse);
        assert_eq!(mapped_cip(&mut original), expected);
        let written = smiles::write(&original, smiles::SmilesWriteOptions::isomeric()).unwrap();
        let mut restored = molecule(&written);
        assert_eq!(mapped_cip(&mut restored), expected, "{written}");
    }
}

#[test]
fn conjugated_stereo_round_trips_with_implicit_hydrogen_carriers() {
    let mut original = mapped_polyene(&molecule("F/C=C\\C=C/C=C\\F"), false);
    let expected = mapped_cip(&mut original);
    for implicit_carriers in 0..64 {
        let mut editor = original.clone().into_editor();
        for (index, (id, element)) in original.stereo_elements().enumerate() {
            let mut replacement = element.clone();
            let StereoElementKind::DoubleBond(stereo) = &mut replacement.kind else {
                panic!("expected double-bond assertion");
            };
            let left_implicit = implicit_carriers & (1 << (index * 2)) != 0;
            let right_implicit = implicit_carriers & (1 << (index * 2 + 1)) != 0;
            if left_implicit {
                stereo.left_carrier = StereoCarrier::ImplicitHydrogen;
            }
            if right_implicit {
                stereo.right_carrier = StereoCarrier::ImplicitHydrogen;
            }
            // Replacing exactly one substituent by the other one reverses the
            // relative assertion while retaining the same E/Z configuration.
            if left_implicit != right_implicit {
                stereo.orientation = Some(match stereo.orientation.unwrap() {
                    DoubleBondOrientation::Together => DoubleBondOrientation::Opposite,
                    DoubleBondOrientation::Opposite => DoubleBondOrientation::Together,
                });
            }
            editor.replace_stereo_element(id, replacement).unwrap();
        }
        let mut source = editor.finish().unwrap();
        assert_eq!(mapped_cip(&mut source), expected);
        let written = smiles::write(&source, smiles::SmilesWriteOptions::isomeric()).unwrap();
        let mut restored = molecule(&written);
        assert_eq!(mapped_cip(&mut restored), expected, "{written}");
    }
}

#[test]
fn contradictory_double_bond_assertions_are_rejected_before_export() {
    let mut original = molecule("F/C=C/F");
    original.perceive().unwrap();
    stereo::cip::assign_cip_descriptors(&mut original, Default::default()).unwrap();
    let (id, element) = original.stereo_elements().next().unwrap();
    let expected = original
        .perception()
        .cip()
        .and_then(|cip| cip.cip_descriptor(id))
        .unwrap();
    let expected_export = smiles::write(&original, smiles::SmilesWriteOptions::isomeric()).unwrap();
    let mut opposite = element.clone();
    let StereoElementKind::DoubleBond(stereo) = &mut opposite.kind else {
        panic!("expected double-bond assertion");
    };
    stereo.orientation = Some(match stereo.orientation.unwrap() {
        DoubleBondOrientation::Together => DoubleBondOrientation::Opposite,
        DoubleBondOrientation::Opposite => DoubleBondOrientation::Together,
    });
    let mut editor = original.into_editor();
    let before = editor.clone();
    assert!(matches!(
        editor.add_stereo_element(opposite),
        Err(MoleculeError::InvalidStereoReference(_))
    ));
    assert_eq!(editor, before);

    let preserved = editor.finish().unwrap();
    assert_eq!(preserved.stereo_elements().count(), 1);
    assert_eq!(
        preserved
            .perception()
            .cip()
            .and_then(|cip| cip.cip_descriptor(id))
            .unwrap(),
        expected
    );
    let written = smiles::write(&preserved, smiles::SmilesWriteOptions::isomeric()).unwrap();
    assert_eq!(written, expected_export);
    let mut restored = molecule(&written);
    restored.perceive().unwrap();
    stereo::cip::assign_cip_descriptors(&mut restored, Default::default()).unwrap();
    let restored_id = restored.stereo_element_ids().next().unwrap();
    assert_eq!(
        restored
            .perception()
            .cip()
            .and_then(|cip| cip.cip_descriptor(restored_id))
            .unwrap(),
        expected
    );
}

#[test]
fn canonical_smiles_keeps_aromaticity_when_explicit_hydrogens_precede_ring_atoms() {
    // Hydrogen suppression renumbers the ring atoms that follow the hydrogen.
    for (explicit, implicit) in [
        ("[H]c1ccccc1", "c1ccccc1"),
        ("[H]c1ccc([H])nc1", "c1cccnc1"),
    ] {
        let mut explicit = molecule(explicit);
        explicit.perceive().unwrap();
        let mut implicit = molecule(implicit);
        implicit.perceive().unwrap();
        assert_eq!(
            smiles::write(&explicit, smiles::SmilesWriteOptions::canonical()).unwrap(),
            smiles::write(&implicit, smiles::SmilesWriteOptions::canonical()).unwrap()
        );
    }
}

#[test]
fn directional_marks_without_a_partner_are_dropped_and_reported() {
    // Each source pairs with the bonds, in source order, whose marks stay
    // unpaired: no double bond, no mark on the other side, a ring too small
    // for E/Z.
    for (source, unpaired) in [
        ("C/C", vec![0]),
        ("C/C=CC", vec![0]),
        ("F/C=C", vec![0]),
        (r"C1/C=C\CCC1", vec![0, 2]),
    ] {
        let document = smiles::parse_str(source, Default::default()).unwrap();
        let interpretation = document
            .interpret(Default::default())
            .unwrap_or_else(|error| panic!("{source}: {error}"));
        let component = &interpretation.components()[0];
        assert_eq!(
            component.molecule().stereo_elements().count(),
            0,
            "{source}"
        );
        let mappings = component.report().bond_mappings();
        let expected = unpaired
            .iter()
            .map(|&index| mappings[index].bond())
            .collect::<Vec<_>>();
        assert_eq!(
            component.report().unpaired_directional_bonds(),
            expected,
            "{source}"
        );
    }
}

#[test]
fn cumulene_cis_trans_marks_are_read() {
    // A butatriene or longer odd cumulene has cis/trans isomers. Marks at both
    // ends state one, and it is kept on the chain's middle bond.
    for (source, elements) in [
        ("C/C=C=C=C/C", 1),
        (r"C/C=C=C=C\C", 1),
        (r"Br\C=C=C=C\Cl", 1),
        ("C/C=C=C=C=C=C/C", 1),
        // The mark after the cumulene is shared with the next alkene.
        ("C/C=C=C=C/C=C/C", 2),
    ] {
        let molecule = molecule(source);
        assert_eq!(molecule.stereo_elements().count(), elements, "{source}");
        let cumulene = molecule
            .stereo_elements()
            .find_map(|(_, element)| match &element.kind {
                StereoElementKind::DoubleBond(stereo) if stereo.left.raw() == 1 => Some(stereo),
                _ => None,
            })
            .unwrap_or_else(|| panic!("{source} keeps no cumulene stereo"));
        let middle = molecule.bond(cumulene.bond).unwrap();
        let ends = [middle.a(), middle.b()];
        assert!(
            !ends.contains(&cumulene.left) && !ends.contains(&cumulene.right),
            "{source}: the element sits on the middle bond, not at the ends"
        );
    }
    // One marked end asserts nothing, an end with two identical terminal
    // ligands has no cis/trans, and an allene's marks give none: all are
    // dropped and reported, the second as a cumulene without E/Z.
    for (source, unpaired, omitted) in [
        ("C/C=C=C=CC", 1, 0),
        ("C/C(C)=C=C=C/C", 0, 1),
        ("C/C=C=C/C", 2, 0),
    ] {
        let interpretation = smiles::parse_str(source, Default::default())
            .unwrap()
            .interpret(Default::default())
            .unwrap_or_else(|error| panic!("{source}: {error}"));
        let component = &interpretation.components()[0];
        assert_eq!(
            component.molecule().stereo_elements().count(),
            0,
            "{source}"
        );
        assert_eq!(
            component.report().unpaired_directional_bonds().len(),
            unpaired,
            "{source}"
        );
        assert_eq!(
            component.report().omitted_double_bond_stereo().len(),
            omitted,
            "{source}"
        );
    }
}

#[test]
fn ring_double_bond_eligibility_depends_on_size_not_carbon_endpoints() {
    for (input, expected) in [
        ("C1=NCCCCC1", 0),
        ("C1=NCCCCCC1", 1),
        ("C1=NNCCCCC1", 1),
        ("N1=NCCCCCC1", 1),
        ("C1=CCCCCCC1", 1),
    ] {
        let mut molecule = molecule(input);
        molecule.perceive().unwrap();
        let doubles = stereo::cleanup::detect_stereo_candidates(&molecule, Default::default())
            .unwrap()
            .into_iter()
            .filter(|candidate| matches!(candidate, StereoCandidate::DoubleBond { .. }))
            .count();
        assert_eq!(doubles, expected, "{input}");
    }
    assert_eq!(molecule(r"C1/N=C\CCCCC1").stereo_elements().count(), 1);
    // A seven-membered ring's double bond has no E/Z, so its marks are
    // dropped.
    assert_eq!(molecule(r"C1/N=C\CCCC1").stereo_elements().count(), 0);
}

#[test]
fn small_ring_directional_marks_have_no_partner() {
    let (cyclohexene, report) = smiles::parse_str(r"C1/C=C\CCC1", Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_parts()
        .unwrap();
    assert_eq!(cyclohexene.stereo_elements().count(), 0);
    assert_eq!(report.unpaired_directional_bonds().len(), 2);

    let (cyclooctene, report) = smiles::parse_str(r"C1/C=C\CCCCC1", Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_parts()
        .unwrap();
    assert_eq!(report.created_stereo_elements().len(), 1);
    let element = cyclooctene
        .stereo_element(report.created_stereo_elements()[0])
        .expect("created stereo element");
    assert!(matches!(element.kind, StereoElementKind::DoubleBond(_)));
}

#[test]
fn nitrogen_configurations_that_invert_or_exchange_are_dropped_and_reported() {
    // Each source pairs with whether its nitrogen keeps the configuration:
    // an open-chain amine inverts and a protonated one exchanges its
    // hydrogen; an aziridine, a bridgehead, a quaternary ammonium and an
    // N-oxide keep theirs.
    for (source, kept) in [
        ("C[N@](CC)CCC", false),
        ("C[N@@](CC)CCC", false),
        ("C[N@H+](CC)CCC", false),
        ("C[N@@+]([H])(CC)CCC", false),
        ("CC[N@H]C(C)C", false),
        ("C[N@]1CC1C", true),
        ("C[N@H+]1CC1(C)C", true),
        ("CC1=CC2=C(C=C1)[N@]1CC3=C(C=CC(C)=C3)[N@](C2)C1", true),
        ("C[N@+](CC)(CCC)Cc1ccccc1", true),
        ("C[N@+]([O-])(CC)CCC", true),
    ] {
        let document = smiles::parse_str(source, Default::default()).unwrap();
        let interpretation = document
            .interpret(Default::default())
            .unwrap_or_else(|error| panic!("{source}: {error}"));
        let component = &interpretation.components()[0];
        let molecule = component.molecule();
        let nitrogens = molecule
            .atom_ids()
            .filter(|&atom| molecule.atom(atom).unwrap().element().symbol() == "N")
            .collect::<Vec<_>>();
        let elements = molecule.stereo_elements().count();
        if kept {
            assert_eq!(elements, nitrogens.len(), "{source}");
            assert!(
                component.report().omitted_tetrahedral_stereo().is_empty(),
                "{source}"
            );
        } else {
            assert_eq!(elements, 0, "{source}");
            assert_eq!(
                component.report().omitted_tetrahedral_stereo(),
                nitrogens,
                "{source}"
            );
            // The written SMILES has no mark at the nitrogen.
            let written = smiles::write(molecule, smiles::SmilesWriteOptions::isomeric()).unwrap();
            assert!(!written.contains('@'), "{source}: {written}");
        }
    }
}

#[test]
fn configurations_at_atoms_that_are_no_stereocenters_are_dropped_and_reported() {
    // Each source pairs with the marks it loses and the configurations it
    // keeps: phosphinic, sulfinic, arsinic and seleninic acids, a cyclic
    // phosphate, the bridgeheads of norbornane and amantadine, the nitrogen
    // of 3-quinuclidinol, the bridgeheads of a chiral
    // bicyclo[2.2.2]octane-2,6-diol, which its two carbinols fix, and a
    // double bond with two equivalent ring branches; sofosbuvir's
    // phosphoramidate, esomeprazole's sulfoxide, a phosphorothioate, the
    // bridgeheads of norbornan-2-ol and the pseudoasymmetric bridgeheads of
    // a meso diol keep theirs.
    for (source, omitted, double_bonds, kept) in [
        ("C[P@@](=O)(O)c1ccccc1", 1, 0, 0),
        ("C[S@](=O)O", 1, 0, 0),
        ("C[As@@](=O)(O)c1ccccc1", 1, 0, 0),
        ("C[Se@](=O)O", 1, 0, 0),
        ("CC[P@](=O)(O[Mg])OC", 1, 0, 0),
        (
            "O[P@]1(=O)OC[C@H]2O[C@@H](n3cnc4c(N)ncnc43)[C@H](O)[C@@H]2O1",
            1,
            0,
            4,
        ),
        ("C1C[C@@H]2CC[C@H]1C2", 2, 0, 0),
        ("NC12C[C@H]3C[C@@H](C[C@H](C3)C1)C2", 3, 0, 0),
        ("O[C@@H]1C[N@@]2CCC1CC2", 1, 0, 1),
        ("O[C@H]1C[C@H]2CC[C@@H]1[C@@H](O)C2", 2, 0, 2),
        ("C/C=C1/CCCCC1", 0, 1, 0),
        (
            "CC(C)OC(=O)[C@H](C)N[P@](=O)(OC[C@@H]1[C@H]([C@@](C)([C@@H](O1)n1ccc(=O)[nH]c1=O)F)O)Oc1ccccc1",
            0,
            0,
            6,
        ),
        ("COc1ccc2[nH]c(nc2c1)[S@@](=O)Cc1ncc(C)c(OC)c1C", 0, 0, 1),
        ("CO[P@@](=S)(O)OCC", 0, 0, 1),
        ("O[C@@H]1C[C@H]2CC[C@@H]1C2", 0, 0, 3),
        ("O[C@H]1C[C@H]2CC[C@@H]1[C@H](O)C2", 0, 0, 4),
    ] {
        let document = smiles::parse_str(source, Default::default()).unwrap();
        let interpretation = document
            .interpret(Default::default())
            .unwrap_or_else(|error| panic!("{source}: {error}"));
        let component = &interpretation.components()[0];
        let report = component.report();
        assert_eq!(
            (
                report.omitted_tetrahedral_stereo().len(),
                report.omitted_double_bond_stereo().len(),
                component.molecule().stereo_elements().count()
            ),
            (omitted, double_bonds, kept),
            "{source}"
        );
    }
}

#[test]
fn one_molecule_has_one_canonical_smiles_whatever_its_phosphate_marks() {
    // ATP as dictionaries write it, with configurations at its phosphates,
    // and without.
    let canonical = |source: &str| {
        let mut molecule = molecule(source);
        molecule.perceive().unwrap();
        smiles::write(&molecule, smiles::SmilesWriteOptions::canonical()).unwrap()
    };
    let plain =
        canonical("Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O");
    for marked in [
        "Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO[P@@](=O)(O)O[P@@](=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O",
        "Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO[P@](=O)(O)O[P@](=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O",
    ] {
        assert_eq!(canonical(marked), plain, "{marked}");
    }
}

#[test]
fn bridgeheads_two_carbinols_fix_do_not_split_one_diol() {
    // The (S,S) bicyclo[2.2.2]octane-2,6-diol is one molecule however its
    // bridgeheads are marked; its enantiomer is another.
    let canonical = |source: &str| {
        let mut molecule = molecule(source);
        molecule.perceive().unwrap();
        smiles::write(&molecule, smiles::SmilesWriteOptions::canonical()).unwrap()
    };
    let chiral = canonical("O[C@H]1CC2CCC1[C@@H](O)C2");
    for marks in ["@", "@@"] {
        for other in ["@", "@@"] {
            let source = format!("O[C@H]1C[C{marks}H]2CC[C{other}H]1[C@@H](O)C2");
            assert_eq!(canonical(&source), chiral, "{source}");
        }
    }
    assert_ne!(canonical("O[C@@H]1CC2CCC1[C@H](O)C2"), chiral);
}

#[test]
fn enhanced_groups_lose_the_centers_that_are_no_stereocenters() {
    let document = smiles::parse_str(
        "C1C[C@@H]2CC[C@H]1C2.C[C@H](N)C(=O)O |&1:2,5,&2:8|",
        Default::default(),
    )
    .unwrap();
    let interpretation = document.interpret(Default::default()).unwrap();
    let components = interpretation.components();
    assert_eq!(components[0].molecule().stereo_elements().count(), 0);
    assert_eq!(components[0].molecule().stereo_groups().count(), 0);
    assert_eq!(components[1].molecule().stereo_elements().count(), 1);
    assert_eq!(components[1].molecule().stereo_groups().count(), 1);
}
