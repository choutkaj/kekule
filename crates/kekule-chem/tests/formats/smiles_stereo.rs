use std::collections::BTreeMap;
use std::num::NonZeroU32;

use kekule_chem::perception::{Perceived, Perception};
use kekule_chem::smiles;
use kekule_chem::stereo::cleanup::StereoCandidate;
use kekule_core::diagnostics::{EditErrorKind, Issue, Severity};
use kekule_core::{
    stereo::{
        DoubleBondOrientation, StereoCarrier, StereoDescriptor, StereoElement, StereoElementKind,
    },
    topology::{AtomIndex, BondIndex, Topology, TopologyEditor},
};

use crate::support::issue_messages;

fn molecule(source: &str) -> Topology {
    smiles::read(source, &Default::default()).unwrap().topology
}

/// Isomeric SMILES of `molecule` with its default perception.
fn perceived_isomeric(molecule: &Topology) -> String {
    let perception = Perception::of(molecule).unwrap();
    smiles::write(
        Perceived::new(molecule, &perception).unwrap(),
        smiles::SmilesWriteOptions::isomeric(),
    )
    .map(|(text, _)| text)
    .unwrap()
}

/// How the issue of a dropped `@` or `@@` at a tetrahedral center begins.
const CENTER: &str = "The chirality mark on atom ";
/// How the issue of dropped directional marks at a double bond begins.
const DOUBLE_BOND: &str = "The directional marks on the double bond between ";
/// How the issue of a dropped directional mark without a partner begins.
const UNPAIRED: &str = "The directional mark on the bond between ";

/// The issues of `report` whose message begins with `kind`, each as the
/// dense indices of its atoms. Every dropped mark is a note.
fn dropped(report: &smiles::SmilesRead, kind: &str) -> Vec<Vec<usize>> {
    (report.issues.iter())
        .filter(|issue| issue.message().starts_with(kind))
        .map(|issue| {
            assert_eq!(issue.severity(), Severity::Note, "{issue}");
            issue.atoms().iter().map(|atom| atom.index()).collect()
        })
        .collect()
}

/// The message of a dropped `@` or `@@` at the atom of dense index `atom`,
/// which is its source index in a one-component record.
fn center_message(atom: usize) -> String {
    format!(
        "The chirality mark on atom {} is not read. The atom is no stereocenter.",
        atom + 1
    )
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
                let original = molecule(&source);
                let written = if perceive {
                    perceived_isomeric(&original)
                } else {
                    smiles::write(&original, smiles::SmilesWriteOptions::isomeric())
                        .map(|(text, _)| text)
                        .unwrap()
                };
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
                    smiles::write(&restored, smiles::SmilesWriteOptions::isomeric())
                        .map(|(text, _)| text)
                        .unwrap(),
                    written
                );
            }
        }
    }
}

fn mapped_polyene(source: &Topology, reverse: bool) -> Topology {
    let mut editor = TopologyEditor::new();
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
    editor.finish().unwrap().0
}

fn mapped_cip(molecule: &Topology) -> BTreeMap<(u32, u32), StereoDescriptor> {
    let mut perception = Perception::of(molecule).unwrap();
    kekule_chem::stereo::cip::assign_cip_descriptors(molecule, &mut perception, Default::default())
        .unwrap();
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
                perception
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
    let baseline = mapped_polyene(&source, false);
    let expected = mapped_cip(&baseline);
    assert_eq!(expected.len(), 3);
    for reverse in [false, true] {
        let original = mapped_polyene(&source, reverse);
        assert_eq!(mapped_cip(&original), expected);
        let written = perceived_isomeric(&original);
        let restored = molecule(&written);
        assert_eq!(mapped_cip(&restored), expected, "{written}");
    }
}

#[test]
fn conjugated_stereo_round_trips_with_implicit_hydrogen_carriers() {
    let original = mapped_polyene(&molecule("F/C=C\\C=C/C=C\\F"), false);
    let expected = mapped_cip(&original);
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
        let (source, _) = editor.finish().unwrap();
        assert_eq!(mapped_cip(&source), expected);
        let written = perceived_isomeric(&source);
        let restored = molecule(&written);
        assert_eq!(mapped_cip(&restored), expected, "{written}");
    }
}

#[test]
fn contradictory_double_bond_assertions_are_rejected_before_export() {
    let original = molecule("F/C=C/F");
    let mut perception = Perception::of(&original).unwrap();
    kekule_chem::stereo::cip::assign_cip_descriptors(
        &original,
        &mut perception,
        Default::default(),
    )
    .unwrap();
    let (id, element) = original.stereo_elements().next().unwrap();
    let expected = perception
        .cip()
        .and_then(|cip| cip.cip_descriptor(id))
        .unwrap();
    let expected_export = smiles::write(
        Perceived::new(&original, &perception).unwrap(),
        smiles::SmilesWriteOptions::isomeric(),
    )
    .map(|(text, _)| text)
    .unwrap();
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
        editor
            .add_stereo_element(opposite)
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::InvalidStereo(_))
    ));
    assert_eq!(editor, before);

    let (preserved, _) = editor.finish().unwrap();
    assert_eq!(preserved.stereo_elements().count(), 1);
    let mut perception = Perception::of(&preserved).unwrap();
    kekule_chem::stereo::cip::assign_cip_descriptors(
        &preserved,
        &mut perception,
        Default::default(),
    )
    .unwrap();
    assert_eq!(
        perception
            .cip()
            .and_then(|cip| cip.cip_descriptor(id))
            .unwrap(),
        expected
    );
    let written = smiles::write(
        Perceived::new(&preserved, &perception).unwrap(),
        smiles::SmilesWriteOptions::isomeric(),
    )
    .map(|(text, _)| text)
    .unwrap();
    assert_eq!(written, expected_export);
    let restored = molecule(&written);
    let mut perception = Perception::of(&restored).unwrap();
    kekule_chem::stereo::cip::assign_cip_descriptors(
        &restored,
        &mut perception,
        Default::default(),
    )
    .unwrap();
    let restored_id = restored.stereo_element_ids().next().unwrap();
    assert_eq!(
        perception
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
        let explicit = molecule(explicit);
        let perception = Perception::of(&explicit).unwrap();
        let explicit = Perceived::new(&explicit, &perception).unwrap();
        let implicit = molecule(implicit);
        let perception = Perception::of(&implicit).unwrap();
        let implicit = Perceived::new(&implicit, &perception).unwrap();
        assert_eq!(
            smiles::write(explicit, smiles::SmilesWriteOptions::canonical())
                .map(|(text, _)| text)
                .unwrap(),
            smiles::write(implicit, smiles::SmilesWriteOptions::canonical())
                .map(|(text, _)| text)
                .unwrap()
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
        let interpretation = smiles::read(source, &Default::default())
            .unwrap_or_else(|error| panic!("{source}: {error}"));
        assert_eq!(
            interpretation.topology.stereo_elements().count(),
            0,
            "{source}"
        );
        assert_eq!(
            interpretation.bond_offsets.len(),
            interpretation.topology.bond_count()
        );
        let ends = unpaired
            .iter()
            .map(|&index| {
                let bond = interpretation
                    .topology
                    .bond(BondIndex::new(index as u32))
                    .unwrap();
                [bond.a().index(), bond.b().index()]
            })
            .collect::<Vec<_>>();
        let messages = (ends.iter())
            .map(|[a, b]| {
                format!(
                    "The directional mark on the bond between atoms {} and {} is not read. It \
                     has no partner across a double bond.",
                    a + 1,
                    b + 1
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(issue_messages(&interpretation.issues), messages, "{source}");
        let atoms = (ends.iter())
            .map(|&[a, b]| vec![a.min(b), a.max(b)])
            .collect::<Vec<_>>();
        assert_eq!(dropped(&interpretation, UNPAIRED), atoms, "{source}");
    }
}

/// The canonical SMILES of `source` and its count of double-bond stereo.
fn canonical_with_double_bonds(source: &str) -> (String, usize) {
    let molecule = molecule(source);
    let perception = Perception::of(&molecule).unwrap();
    let molecule = Perceived::new(&molecule, &perception).unwrap();
    let double_bonds = molecule
        .stereo_elements()
        .filter(|(_, element)| matches!(element.kind, StereoElementKind::DoubleBond(_)))
        .count();
    let canonical = smiles::write(molecule, smiles::SmilesWriteOptions::canonical())
        .map(|(text, _)| text)
        .unwrap();
    (canonical, double_bonds)
}

#[test]
fn ring_bond_marks_state_one_direction_at_either_or_both_ends() {
    // OpenSMILES 3.8.3: the ring bond and the methylene after the double
    // bond both lie above it, so the double bond is Z.
    let z = molecule(r"C/1=C/CCCCCC1");
    let mut perception = Perception::of(&z).unwrap();
    kekule_chem::stereo::cip::assign_cip_descriptors(&z, &mut perception, Default::default())
        .unwrap();
    let id = z.stereo_element_ids().next().unwrap();
    assert_eq!(
        perception.cip().and_then(|cip| cip.cip_descriptor(id)),
        Some(StereoDescriptor::Z)
    );
    for (one_mark, sources) in [
        (
            r"C/1=C/CCCCCC1",
            [
                // Read from the closing atom, the same bond points down.
                r"C1=C/CCCCCC\1",
                // OpenSMILES 6.3 relates each mark to its own atom.
                r"C/1=C/CCCCCC\1",
                r"C\1=C\CCCCCC/1",
                // Equal symbols, the only pair OpenSMILES 3.4 allows, are
                // the bond's one symbol, from the opening atom to the
                // closing one.
                r"C/1=C/CCCCCC/1",
                r"C\1=C\CCCCCC\1",
            ],
        ),
        // The same with the double bond at the closing end.
        (
            r"C1CCCCCC/C=C\1",
            [
                r"C/1CCCCCC/C=C1",
                r"C/1CCCCCC/C=C\1",
                r"C\1CCCCCC\C=C/1",
                r"C/1CCCCCC/C=C/1",
                r"C\1CCCCCC\C=C\1",
            ],
        ),
    ] {
        let expected = canonical_with_double_bonds(one_mark);
        assert_eq!(expected.1, 1, "{one_mark}");
        for source in sources {
            assert_eq!(canonical_with_double_bonds(source), expected, "{source}");
            let original = molecule(source);
            let perception = Perception::of(&original).unwrap();
            let original = Perceived::new(&original, &perception).unwrap();
            for options in [
                smiles::SmilesWriteOptions::isomeric(),
                smiles::SmilesWriteOptions::canonical(),
            ] {
                let written = smiles::write(original, options)
                    .map(|(text, _)| text)
                    .unwrap();
                assert_eq!(
                    canonical_with_double_bonds(&written),
                    expected,
                    "{source} -> {written}"
                );
            }
        }
    }
    assert_ne!(
        canonical_with_double_bonds(r"C\1=C/CCCCCC\1"),
        canonical_with_double_bonds(r"C/1=C/CCCCCC/1"),
        "the E ring is another molecule"
    );
    // Symbols of different orders still contradict each other.
    for source in ["C/1CCCCC=1", "C=1CCCCC\\1", "C-1CCCCC=1"] {
        let error = smiles::read(source, &Default::default()).expect_err(source);
        assert!(
            error.message().contains("different bond symbols"),
            "{source}: {error}"
        );
    }
}

#[test]
fn component_dictionary_ring_marks_agree_with_their_second_smiles() {
    // Chemical Component Dictionary entries, whose CACTVS SMILES repeats the
    // mark at both ends of a ring bond and whose OpenEye SMILES does not:
    // 3XX, EVO, 9UL, F5S, K5Q, OFT and KP9. The double bond is at the opening
    // end, the closing end, or both. The InChI of each entry agrees.
    for (cactvs, openeye, double_bonds) in [
        (r"C\C=C/1OC(=C(O)C/1=O)C", r"C/C=C/1\C(=O)C(=C(O1)C)O", 1),
        (
            r"O=C/1Nc2ccccc2C/1=C/c3cccnc3",
            r"c1ccc2c(c1)/C(=C\c3cccnc3)/C(=O)N2",
            1,
        ),
        (
            r"CN\1CCCC\1=C\2C=Nc3ccccc\23",
            r"CN\1CCC/C1=C\2/C=Nc3c2cccc3",
            1,
        ),
        (
            r"COc1ccc(CO/N=C/2Cc3cc(O)cc(O)c3C(=O)O[C@H](C)C[C@H]4O[C@@H]4/C=C\C=C/2)cc1",
            r"C[C@@H]1C[C@@H]2C(O2)/C=C\C=C\C(=N\OCc3ccc(cc3)OC)\Cc4cc(cc(c4C(=O)O1)O)O",
            3,
        ),
        (
            r"O\N=C\1Cc2ccccc2C\1=C\c3ccc4O[C@@H](CCC(O)=O)COc4c3C(O)=O",
            r"c1ccc\2c(c1)C/C(=N\O)/C2=C/c3ccc4c(c3C(=O)O)OC[C@@H](O4)CCC(=O)O",
            2,
        ),
        (
            r"CCN(CC)[S](=O)(=O)c1ccc2NC(=O)C(=C/3Nc4ccccc4C/3=N/O)/c2c1",
            r"CCN(CC)S(=O)(=O)c1ccc2c(c1)/C(=C/3\C(=N\O)\c4ccccc4N3)/C(=O)N2",
            2,
        ),
        (
            r"CCC/1=C(C)C(=O)NC/1=C/c2[nH]c(/C=C/3N=C(C[C@H]4NC(=O)C(=C4C)C=C)C(=C/3/C=C/C(O)=O)C)c(CCC(O)=O)c2C",
            r"CCC\1=C(C(=O)N/C1=C\c2c(c(c([nH]2)/C=C\3/C(=C(C(=N3)C[C@@H]4C(=C(C(=O)N4)C=C)C)C)/C=C/C(=O)O)CCC(=O)O)C)C",
            3,
        ),
    ] {
        let double_bond_marks = |source: &str| {
            // Without tetrahedral marks: the second SMILES of F5S lacks one.
            let (canonical, count) = canonical_with_double_bonds(&source.replace('@', ""));
            assert_eq!(count, double_bonds, "{source}");
            canonical
        };
        assert_eq!(
            double_bond_marks(cactvs),
            double_bond_marks(openeye),
            "{cactvs}"
        );
    }
}

#[test]
fn marks_on_both_sides_of_a_carbonyl_belong_to_its_neighbors() {
    // Chemical Component Dictionary entries CUR and 1FQ: a dienone whose
    // marks beside the carbonyl put both neighbors on one side of it.
    for (source, openeye, double_bonds) in [
        (
            r"COc1cc(/C=C/C(O)=C/C(=O)\C=C/c2ccc(O)c(OC)c2)ccc1O",
            r"COc1cc(ccc1O)/C=C/C(=C/C(=O)/C=C\c2ccc(c(c2)OC)O)/O",
            3,
        ),
        (
            r"OC(=O)C(/O)=C/C(=O)\C=C\c1[nH]cc(c1)C(=O)c2ccc(F)cc2",
            r"c1cc(ccc1C(=O)c2cc([nH]c2)/C=C/C(=O)/C=C(/C(=O)O)\O)F",
            2,
        ),
    ] {
        let expected = canonical_with_double_bonds(openeye);
        assert_eq!(expected.1, double_bonds, "{openeye}");
        assert_eq!(canonical_with_double_bonds(source), expected, "{source}");
    }
    // At a double bond that has E/Z the marks conflict: the invalid example
    // of OpenSMILES 3.8.3, and the entry LMC.
    for source in [r"C/C(\F)=C/F", r"CN1c2ccccc2C(C)(C)/C1=C\C=C\C(/C)=C/C=O"] {
        let error = smiles::read(source, &Default::default()).expect_err(source);
        assert!(
            crate::support::error_chain(&error).contains("conflicting directional marks"),
            "{source}: {error}"
        );
    }
}

#[test]
fn chirality_at_one_atom_of_a_multiple_bond_is_dropped_and_reported() {
    // Each source pairs with its flat marked atoms and the configurations it
    // keeps: the entries AIM, S02 and 41V of the Chemical Component
    // Dictionary, a carbonyl and an imine.
    for (source, omitted, kept) in [
        ("N[CH]1CC[C@@](CC1)=[C]2C=NC(=N2)N", vec![4], 0),
        (
            "OCCO[CH]1CC[C@@](CC1)=[CH][CH]=[C@@]2CC[CH](CC2)OCCO[P](O)(O)=O",
            vec![7, 12],
            0,
        ),
        (
            r"C[C@H](CCCC(C)(C)O)[C@H]1CC[C@@H]2\C(CCC[C@]12C)=C/[CH]=[C@@]3C[C@@H](O)[CH2][C@H](O)C3",
            vec![21],
            7,
        ),
        ("C[C@](=O)O", vec![1], 0),
        ("CC[N@]=C(C)C", vec![2], 0),
    ] {
        let interpretation = smiles::read(source, &Default::default())
            .unwrap_or_else(|error| panic!("{source}: {error}"));
        assert_eq!(
            dropped(&interpretation, CENTER),
            omitted.iter().map(|&atom| vec![atom]).collect::<Vec<_>>(),
            "{source}"
        );
        let messages = issue_messages(&interpretation.issues);
        for &atom in &omitted {
            assert!(
                messages.contains(&center_message(atom)),
                "{source}: {messages:#?}"
            );
        }
        assert_eq!(
            interpretation.topology.stereo_elements().count(),
            kept,
            "{source}"
        );
    }
    // Marks at both atoms are the cis/trans notation OpenSMILES 6.3 proposes.
    let error = smiles::read("F[C@@H]=[C@H]F", &Default::default()).unwrap_err();
    assert_eq!(
        error.kind(),
        kekule_core::diagnostics::DiagnosticKind::Unsupported
    );
    // A saturated atom with three neighbors lacks one, often its hydrogen.
    assert!(smiles::read("C[C@](F)Cl", &Default::default()).is_err());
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
        let interpretation = smiles::read(source, &Default::default())
            .unwrap_or_else(|error| panic!("{source}: {error}"));
        assert_eq!(
            interpretation.topology.stereo_elements().count(),
            0,
            "{source}"
        );
        assert_eq!(
            dropped(&interpretation, UNPAIRED).len(),
            unpaired,
            "{source}"
        );
        assert_eq!(
            dropped(&interpretation, DOUBLE_BOND).len(),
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
        let molecule = molecule(input);
        let perception = Perception::of(&molecule).unwrap();
        let molecule = Perceived::new(&molecule, &perception).unwrap();
        let doubles =
            kekule_chem::stereo::cleanup::detect_stereo_candidates(&molecule, Default::default())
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
    let report = smiles::read(r"C1/C=C\CCC1", &Default::default()).unwrap();
    assert_eq!(report.topology.stereo_elements().count(), 0);
    assert_eq!(dropped(&report, UNPAIRED).len(), 2);

    let report = smiles::read(r"C1/C=C\CCCCC1", &Default::default()).unwrap();
    assert_eq!(report.created_stereo_elements.len(), 1);
    let element = report
        .topology
        .stereo_element(report.created_stereo_elements[0])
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
        let interpretation = smiles::read(source, &Default::default())
            .unwrap_or_else(|error| panic!("{source}: {error}"));
        let molecule = &interpretation.topology;
        let nitrogens = molecule
            .atom_ids()
            .filter(|&atom| molecule.atom(atom).unwrap().element().symbol() == "N")
            .collect::<Vec<_>>();
        let elements = molecule.stereo_elements().count();
        if kept {
            assert_eq!(elements, nitrogens.len(), "{source}");
            assert!(dropped(&interpretation, CENTER).is_empty(), "{source}");
        } else {
            assert_eq!(elements, 0, "{source}");
            assert_eq!(
                dropped(&interpretation, CENTER),
                (nitrogens.iter())
                    .map(|atom| vec![atom.index()])
                    .collect::<Vec<_>>(),
                "{source}"
            );
            let messages = issue_messages(&interpretation.issues);
            for atom in &nitrogens {
                assert!(
                    messages.contains(&center_message(atom.index())),
                    "{source}: {messages:#?}"
                );
            }
            // The written SMILES has no mark at the nitrogen.
            let written = smiles::write(molecule, smiles::SmilesWriteOptions::isomeric())
                .map(|(text, _)| text)
                .unwrap();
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
        let interpretation = smiles::read(source, &Default::default())
            .unwrap_or_else(|error| panic!("{source}: {error}"));
        let report = &interpretation;
        assert_eq!(
            (
                dropped(report, CENTER).len(),
                dropped(report, DOUBLE_BOND).len(),
                interpretation.topology.stereo_elements().count()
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
        let molecule = molecule(source);
        let perception = Perception::of(&molecule).unwrap();
        let molecule = Perceived::new(&molecule, &perception).unwrap();
        smiles::write(molecule, smiles::SmilesWriteOptions::canonical())
            .map(|(text, _)| text)
            .unwrap()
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
        let molecule = molecule(source);
        let perception = Perception::of(&molecule).unwrap();
        let molecule = Perceived::new(&molecule, &perception).unwrap();
        smiles::write(molecule, smiles::SmilesWriteOptions::canonical())
            .map(|(text, _)| text)
            .unwrap()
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
    let interpretation = smiles::read(
        "C1C[C@@H]2CC[C@H]1C2.C[C@H](N)C(=O)O |&1:2,5,&2:8|",
        &Default::default(),
    )
    .unwrap();
    let topology = &interpretation.topology;
    let [first, second] = [0, 1].map(|index| topology.molecule(index).unwrap().to_topology().0);
    assert_eq!(first.stereo_elements().count(), 0);
    assert_eq!(first.stereo_groups().count(), 0);
    assert_eq!(second.stereo_elements().count(), 1);
    assert_eq!(second.stereo_groups().count(), 1);
    assert_eq!(topology.stereo_elements().count(), 1);
    assert_eq!(topology.stereo_groups().count(), 1);
}

#[test]
fn cxsmiles_stereo_groups_name_source_atoms_and_may_span_molecules() {
    let source = "F(.O)[C@H:17](Cl)Br |o1:2|";
    let topology = molecule(source);
    let groups = topology.stereo_groups().collect::<Vec<_>>();
    assert_eq!(groups.len(), 1);
    let StereoElementKind::Tetrahedral(stereo) = &topology
        .stereo_element(groups[0].1.members[0])
        .unwrap()
        .kind
    else {
        panic!("tetrahedral member")
    };
    assert_eq!(stereo.center.index(), 2);
    assert_eq!(
        topology.atom(stereo.center).unwrap().atom_map(),
        NonZeroU32::new(17)
    );
    // Atom 2 follows the water in source order, yet is the fluorine's.
    assert!(topology.molecule(0).unwrap().contains(stereo.center));

    let base = "F[C@H](Cl)Br.F[C@H](Cl)I";
    for (field, kind) in [
        ("a:1,5", kekule_core::stereo::StereoGroupKind::Absolute),
        ("&1:1,5", kekule_core::stereo::StereoGroupKind::And),
        ("o1:1,5", kekule_core::stereo::StereoGroupKind::Or),
        ("r", kekule_core::stereo::StereoGroupKind::Relative),
    ] {
        let topology = molecule(&format!("{base} |{field}|"));
        assert_eq!(topology.molecule_count(), 2, "{field}");
        // One group holds the centers of both molecules.
        let groups = topology.stereo_groups().collect::<Vec<_>>();
        assert_eq!(groups.len(), 1, "{field}");
        assert_eq!(groups[0].1.kind, kind, "{field}");
        assert_eq!(groups[0].1.members.len(), 2, "{field}");
        // The writer states it as one group, and it reads back as one.
        let (written, _) =
            smiles::write(&topology, smiles::SmilesWriteOptions::isomeric()).unwrap();
        assert_eq!(written, format!("{base} |{field}|"));
        let again = molecule(&written);
        let groups = again.stereo_groups().collect::<Vec<_>>();
        assert_eq!(groups.len(), 1, "{field}");
        assert_eq!(groups[0].1.members.len(), 2, "{field}");
    }
    // Groups confined to one molecule each stay apart.
    let topology = molecule(&format!("{base} |&1:1,o1:5|"));
    assert_eq!(topology.stereo_groups().count(), 2);
    let (written, _) = smiles::write(&topology, smiles::SmilesWriteOptions::isomeric()).unwrap();
    assert_eq!(written, format!("{base} |o1:5,&1:1|"));
}

#[test]
fn smiles_writers_keep_each_center_in_its_group_when_another_group_empties() {
    // The AND group spans both molecules; marking center 1 unknown leaves
    // it center 8 alone, and the copies written then renumber their groups.
    let mut topology = molecule("F[C@H](Cl)C[C@H](Cl)Br.F[C@H](Cl)I |&1:1,8,o1:4|");
    let mut edit = topology.edit();
    let (id, mut element) = topology
        .stereo_elements()
        .find(|(_, element)| {
            matches!(&element.kind, StereoElementKind::Tetrahedral(s) if s.center.index() == 1)
        })
        .map(|(id, element)| (id, element.clone()))
        .unwrap();
    let StereoElementKind::Tetrahedral(stereo) = &mut element.kind else {
        unreachable!()
    };
    stereo.orientation = None;
    edit.replace_stereo_element(id, element).unwrap();
    topology = edit.finish().unwrap().0;
    let (written, _) = smiles::write(&topology, smiles::SmilesWriteOptions::isomeric()).unwrap();
    assert_eq!(written, "F[CH](Cl)C[C@H](Cl)Br.F[C@H](Cl)I |o1:4,&1:8|");
    let perception = Perception::of(&topology).unwrap();
    let (written, _) = smiles::write(
        Perceived::new(&topology, &perception).unwrap(),
        smiles::SmilesWriteOptions::canonical(),
    )
    .unwrap();
    let again = molecule(&written);
    let kinds = again
        .stereo_groups()
        .map(|(_, group)| (group.kind, group.members.len()))
        .collect::<Vec<_>>();
    assert_eq!(
        kinds.len(),
        2,
        "{written} keeps the OR and the AND group apart"
    );
    // The OR center shares a molecule with chlorine and bromine, the AND
    // center with iodine.
    for (_, group) in again.stereo_groups() {
        let StereoElementKind::Tetrahedral(stereo) =
            &again.stereo_element(group.members[0]).unwrap().kind
        else {
            panic!("tetrahedral member")
        };
        let has_iodine = again
            .molecule_of(stereo.center)
            .unwrap()
            .atoms()
            .iter()
            .any(|&atom| again.atom(atom).unwrap().element().atomic_number() == 53);
        assert_eq!(
            has_iodine,
            group.kind == kekule_core::stereo::StereoGroupKind::And,
            "{written}"
        );
    }
}

#[test]
fn canonical_smiles_refuses_inverted_groups_across_molecules() {
    let message = "Cannot write the SMILES output. Canonical SMILES cannot state an AND, OR, or relative stereo group that spans molecules.";
    let canonical = |text: &str| {
        let topology = molecule(text);
        let perception = Perception::of(&topology).unwrap();
        let topology = Perceived::new(&topology, &perception).unwrap();
        smiles::write(topology, smiles::SmilesWriteOptions::canonical()).map(|(text, _)| text)
    };
    // Three equal molecules, two of them in one AND group: whichever two
    // they are, canonical SMILES cannot say so independently of input order.
    for field in ["&1:1,9,&2:5", "&1:1,5,&2:9", "&1:5,9,&2:1", "o1:1,5"] {
        let error =
            canonical(&format!("F[C@H](Cl)Br.F[C@H](Cl)Br.F[C@H](Cl)Br |{field}|")).unwrap_err();
        assert_eq!(error.to_string(), message, "{field}");
    }
    // Each component inverts its own share of a group to normalize it, so
    // a group across molecules would lose their relative configuration:
    // these diastereomers would read the same.
    for field in ["r", "&1:1,5", "o1:1,5"] {
        for second in ["F[C@H](Cl)I", "F[C@@H](Cl)I"] {
            let error = canonical(&format!("F[C@H](Cl)Br.{second} |{field}|")).unwrap_err();
            assert_eq!(error.to_string(), message, "{field} {second}");
        }
    }
    // An absolute group is never inverted and names no number, so it keeps
    // the configurations and cannot show input order.
    assert_ne!(
        canonical("F[C@H](Cl)Br.F[C@H](Cl)I |a:1,5|").unwrap(),
        canonical("F[C@H](Cl)Br.F[C@@H](Cl)I |a:1,5|").unwrap()
    );
    let written = ["a:1,5", "a:5,9"].map(|field| {
        canonical(&format!("F[C@H](Cl)Br.F[C@H](Cl)Br.F[C@H](Cl)Br |{field}|")).unwrap()
    });
    assert_eq!(written[0], written[1]);
}

#[test]
fn smiles_drops_configurations_only_symmetry_shows_are_no_stereo() {
    // The ethyls and the methyls are equivalent.
    for source in ["C/C=C(/CC)CC", "C[C@H](C)CC"] {
        let report = smiles::read(source, &Default::default()).unwrap();
        let molecule = &report.topology;
        assert_eq!(molecule.stereo_elements().count(), 0, "{source}");
        assert_eq!(report.issues.len(), 1, "{source}: {:?}", report.issues);
        assert!(
            report.issues[0].message().ends_with("is no stereocenter.")
                || report.issues[0].message().ends_with("cannot have E/Z."),
            "{source}: {}",
            report.issues[0]
        );
        let written = smiles::write(molecule, smiles::SmilesWriteOptions::isomeric())
            .map(|(text, _)| text)
            .unwrap();
        assert!(!written.contains(['@', '/', '\\']), "{written}");
    }
}

/// The stereo element kinds of a SMILES record, with its
/// read and the double bonds whose directional marks it does not read.
fn smiles_stereo(source: &str) -> (Vec<StereoElementKind>, smiles::SmilesRead, Vec<BondIndex>) {
    let report = smiles::read(source, &Default::default()).unwrap();
    let kinds = report
        .topology
        .stereo_elements()
        .map(|(_, element)| element.kind.clone())
        .collect();
    let omitted = omitted_double_bonds(&report.topology, &report.issues);
    (kinds, report, omitted)
}

/// The double bonds whose directional marks `issues` say are not read.
fn omitted_double_bonds(molecule: &Topology, issues: &[Issue]) -> Vec<BondIndex> {
    issues
        .iter()
        .filter(|issue| issue.message().ends_with("The bond cannot have E/Z."))
        .map(|issue| {
            let [a, b] = issue.atoms() else {
                panic!("the issue names the bond's atoms: {issue:?}");
            };
            molecule
                .bond_between(AtomIndex::new(a.raw()), AtomIndex::new(b.raw()))
                .expect("the atoms are bonded")
        })
        .collect()
}

#[test]
fn smiles_keeps_e_z_at_double_bonds_with_e_z() {
    for (source, orientation) in [
        ("C/C=C/C", DoubleBondOrientation::Opposite),
        ("C/C=C\\C", DoubleBondOrientation::Together),
        ("C/C(Cl)=C/C", DoubleBondOrientation::Opposite),
        ("[2H]/C([H])=C/C", DoubleBondOrientation::Opposite),
        ("c1ccccc1/C=C/C", DoubleBondOrientation::Opposite),
        ("CC(C)/C=C/C", DoubleBondOrientation::Opposite),
    ] {
        let (kinds, report, omitted) = smiles_stereo(source);
        assert!(omitted.is_empty(), "{source}");
        assert_eq!(report.created_stereo_elements.len(), 1, "{source}");
        let [StereoElementKind::DoubleBond(stereo)] = kinds.as_slice() else {
            panic!("{source}: expected one double-bond element, found {kinds:?}");
        };
        assert_eq!(stereo.orientation, Some(orientation), "{source}");
    }
    // An omitted assertion in one component leaves the others' E/Z alone.
    let components = smiles::read("F/C=C(/F)F.C/C=C/C", &Default::default()).unwrap();
    let topology = &components.topology;
    let omitted = topology
        .molecules()
        .map(|molecule| {
            (components.issues.iter())
                .filter(|issue| issue.message().ends_with("The bond cannot have E/Z."))
                .filter(|issue| {
                    !issue.atoms().is_empty()
                        && issue.atoms().iter().all(|&atom| molecule.contains(atom))
                })
                .count()
        })
        .collect::<Vec<_>>();
    let elements = topology
        .molecules()
        .map(|molecule| {
            topology
                .stereo_elements()
                .filter(|(_, element)| match &element.kind {
                    StereoElementKind::DoubleBond(stereo) => molecule.contains(stereo.left),
                    _ => false,
                })
                .count()
        })
        .collect::<Vec<_>>();
    assert_eq!((omitted, elements), (vec![1, 0], vec![0, 1]));
}
