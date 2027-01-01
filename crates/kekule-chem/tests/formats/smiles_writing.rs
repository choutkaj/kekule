//! SMILES reading and writing of edge cases.

use kekule_chem::perception::Perception;
use kekule_chem::smiles as smiles_api;
use kekule_core::molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens};
use kekule_core::stereo::{
    DoubleBondOrientation, StereoCarrier, StereoDescriptor, StereoElementKind, StereoGroupKind,
    TetrahedralOrientation,
};
use kekule_core::topology::{AtomIndex, Topology, TopologyEditor};

use crate::support::{aromatic_bond, canonical_smiles_round_trip};
use crate::support::{carbon, perceive, read_smiles};
use kekule_chem::perception::Perceived;
use kekule_core::diagnostics::Issue;
use kekule_core::stereo::{StereoElement, TetrahedralStereo};
use kekule_core::topology::BondIndex;
use std::num::NonZeroU16;

fn assigned_descriptors(molecule: &Topology, perception: &mut Perception) -> Vec<StereoDescriptor> {
    kekule_chem::stereo::cip::assign_cip_descriptors(molecule, perception)
        .unwrap()
        .assigned
        .into_iter()
        .map(|assignment| assignment.descriptor)
        .collect()
}

#[test]
fn smiles_accepts_zero_counts_and_explicit_tetrahedral_classes() {
    for (source, equivalent) in [
        ("[0CH0+0]", "[C]"),
        ("[C@TH1H](F)(Cl)Br", "[C@H](F)(Cl)Br"),
        ("[C@TH2H](F)(Cl)Br", "[C@@H](F)(Cl)Br"),
    ] {
        let left = read_smiles(source).unwrap();
        let right = read_smiles(equivalent).unwrap();
        assert_eq!(
            left.atoms().map(|(_, atom)| atom).collect::<Vec<_>>(),
            right.atoms().map(|(_, atom)| atom).collect::<Vec<_>>()
        );
        assert_eq!(
            left.stereo_elements()
                .map(|(_, value)| value)
                .collect::<Vec<_>>(),
            right
                .stereo_elements()
                .map(|(_, value)| value)
                .collect::<Vec<_>>()
        );
    }
    // OpenSMILES gives an atom without a class the class 0, so `:0` is no map.
    let unmapped = read_smiles("[CH4:0]").unwrap();
    assert_eq!(unmapped.atoms().next().unwrap().1.atom_map(), None);
    assert_eq!(
        smiles_api::write_with(&unmapped, &smiles_api::SmilesWriteOptions::isomeric()).unwrap(),
        "[CH4]"
    );
}

#[test]
fn smiles_quadruple_bonds_round_trip_without_loss() {
    let molecule = read_smiles("[Mo]$[Mo]").unwrap();
    for written in [
        smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::ordinary()).unwrap(),
        smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::isomeric()).unwrap(),
        smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::canonical()).unwrap(),
    ] {
        assert_eq!(
            read_smiles(&written)
                .unwrap()
                .bonds()
                .next()
                .unwrap()
                .1
                .order(),
            BondOrder::Quadruple
        );
    }
}

#[test]
fn phosphine_smiles_preserve_bracket_hydrogen_and_lone_pair() {
    for (source, expected) in [
        ("C[P@H]C1CCCCC1", StereoDescriptor::R),
        ("C[P@@H]C1CCCCC1", StereoDescriptor::S),
        ("[P@H](C)C1CCCCC1", StereoDescriptor::R),
        ("[P@@H](C)C1CCCCC1", StereoDescriptor::S),
    ] {
        let molecule = read_smiles(source).expect("bracket-H phosphine interprets");
        let element = molecule.stereo_elements().next().unwrap().1;
        let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
            panic!("expected tetrahedral phosphine")
        };
        assert!(stereo.carriers.contains(&StereoCarrier::ImplicitHydrogen));
        assert!(stereo.carriers.contains(&StereoCarrier::ImplicitLonePair));
        let mut perception = perceive(&molecule).unwrap();
        let assigned =
            kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception).unwrap();
        assert_eq!(assigned.assigned[0].descriptor, expected, "{source}");

        let written = smiles_api::write_with(
            (&molecule, &perception),
            &smiles_api::SmilesWriteOptions::isomeric(),
        )
        .expect("phosphine writes");
        let reparsed = read_smiles(&written).expect("phosphine output interprets");
        let mut reparsed_perception = perceive(&reparsed).unwrap();
        let assigned =
            kekule_chem::stereo::cip::assign_cip_descriptors(&reparsed, &mut reparsed_perception)
                .unwrap();
        assert_eq!(assigned.assigned[0].descriptor, expected, "{written}");
    }
}

fn inferred_hydrogens(perception: &Perception, atom: AtomIndex) -> Option<u8> {
    perception
        .valence()
        .and_then(|valence| valence.inferred_hydrogen_count(atom))
}

#[test]
fn cxsmiles_enhanced_groups_preserve_members_and_legacy_relative_configuration() {
    let base = "F[C@H](Cl)[C@@H](Br)I";
    for (fields, kinds, centers) in [
        ("a:1,3", vec![StereoGroupKind::Absolute], vec![vec![1, 3]]),
        ("&17:1,3,r", vec![StereoGroupKind::And], vec![vec![1, 3]]),
        ("r,o17:1,3", vec![StereoGroupKind::Or], vec![vec![1, 3]]),
        ("&1:1,&1:3", vec![StereoGroupKind::And], vec![vec![1, 3]]),
        (
            "&1:1,o1:3",
            vec![StereoGroupKind::And, StereoGroupKind::Or],
            vec![vec![1], vec![3]],
        ),
        ("r", vec![StereoGroupKind::Relative], vec![vec![1, 3]]),
        (
            "a:1,r",
            vec![StereoGroupKind::Absolute, StereoGroupKind::Relative],
            vec![vec![1], vec![3]],
        ),
    ] {
        let source = format!("{base} |{fields}|");
        let molecule = read_smiles(&source).unwrap();
        let groups = molecule.stereo_groups().collect::<Vec<_>>();
        assert_eq!(groups.len(), kinds.len(), "{source}");
        for (((group_id, group), kind), expected_centers) in
            groups.into_iter().zip(kinds).zip(centers)
        {
            assert_eq!(group.kind, kind, "{source}");
            let actual_centers = group
                .members
                .iter()
                .map(|id| {
                    let element = molecule.stereo_element(*id).unwrap();
                    assert_eq!(element.group(), Some(group_id));
                    let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
                        panic!("tetrahedral member")
                    };
                    stereo.center.raw()
                })
                .collect::<Vec<_>>();
            assert_eq!(actual_centers, expected_centers, "{source}");
        }
        let written =
            smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::isomeric()).unwrap();
        let restored = read_smiles(&written).unwrap();
        assert_eq!(
            restored.stereo_groups().count(),
            molecule.stereo_groups().count()
        );
        assert!(
            smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::ordinary()).is_err(),
            "ordinary mode rejects represented stereo"
        );
    }
    let molecule = read_smiles("F/C=C/F |r|").unwrap();
    assert_eq!(molecule.stereo_elements().count(), 1);
    assert_eq!(
        molecule.stereo_groups().count(),
        0,
        "relative chirality does not invert alkene geometry"
    );
}

#[test]
fn metal_bound_organic_subset_atoms_rely_on_valence_hydrogens() {
    let aryl_mercury = read_smiles("c1ccccc1[Hg]").expect("aryl mercury should parse");
    let aryl_mercury_perception = perceive(&aryl_mercury).expect("aryl mercury should perceive");
    let aryl_mercury_carbon = aryl_mercury
        .atoms()
        .find_map(|(id, atom)| {
            (atom.element().symbol() == "C"
                && aryl_mercury.incident_bonds(id).is_some_and(|bonds| {
                    bonds.into_iter().any(|(_, bond)| {
                        aryl_mercury
                            .atom(bond.other_atom(id).expect("the bond joins the atom"))
                            .is_some_and(|neighbor| neighbor.element().symbol() == "Hg")
                    })
                }))
            .then_some((id, atom))
        })
        .expect("aryl carbon bound to mercury");
    assert!(aryl_mercury_carbon.1.hydrogens().is_inferred());
    assert_eq!(
        inferred_hydrogens(&aryl_mercury_perception, aryl_mercury_carbon.0),
        Some(0)
    );

    let methyl_sodium = read_smiles("C[Na]").expect("methyl sodium should parse");
    let carbon = methyl_sodium
        .atoms()
        .find_map(|(id, atom)| (atom.element().symbol() == "C").then_some((id, atom)))
        .expect("carbon atom");
    assert!(carbon.1.hydrogens().is_inferred());
    assert_eq!(
        inferred_hydrogens(&Perception::empty(&methyl_sodium), carbon.0),
        None
    );
}

#[test]
fn canonical_smiles_preserves_stereo_and_isotopes() {
    for source in [
        "N[C@H](O)C",
        "[11CH3]OC",
        "C1=CC=[14CH]C=C1",
        "[H]C([3H])(F)Cl",
        "[H][C@](F)(Cl)Br",
        "C/C=C\\C",
    ] {
        let molecule = read_smiles(source).unwrap();
        let mut perception = perceive(&molecule).unwrap();
        let before = assigned_descriptors(&molecule, &mut perception);
        let isotopes = molecule
            .atoms()
            .filter_map(|(_, atom)| atom.isotope())
            .collect::<Vec<_>>();
        let written = smiles_api::write_with(
            (&molecule, &perception),
            &smiles_api::SmilesWriteOptions::canonical(),
        )
        .unwrap();
        let restored = read_smiles(&written).unwrap();
        let mut restored_perception = perceive(&restored).unwrap();
        assert_eq!(
            assigned_descriptors(&restored, &mut restored_perception),
            before,
            "{source} -> {written}"
        );
        assert_eq!(
            restored
                .atoms()
                .filter_map(|(_, atom)| atom.isotope())
                .collect::<Vec<_>>(),
            isotopes
        );
        assert_eq!(
            smiles_api::write_with(
                (&restored, &restored_perception),
                &smiles_api::SmilesWriteOptions::canonical()
            )
            .unwrap(),
            written
        );
    }
    let canonical = |source| {
        let mol = read_smiles(source).unwrap();
        let perception = perceive(&mol).unwrap();
        smiles_api::write_with(
            (&mol, &perception),
            &smiles_api::SmilesWriteOptions::canonical(),
        )
        .unwrap()
    };
    assert_ne!(canonical("N[C@H](O)C"), canonical("N[C@@H](O)C"));
    assert_ne!(canonical("[11CH3]OC"), canonical("COC"));
}

#[test]
fn source_order_smiles_retains_branch_order_and_omits_kekule_single_bonds() {
    // Independently checked with RDKit 2026.03.3, canonical=False.
    for source in [
        "CC(CCC)O",
        "N[C@](CCC)(F)Cl",
        "CC(=O)OC1=CC=CC=C1C(=O)O",
        "C1(O)C(O)C(O)C(OP(=O)(O)O)C(O)C1O",
        "C12(CCCCC1)CCCCC2",
    ] {
        let molecule = read_smiles(source).unwrap();
        let perception = perceive(&molecule).unwrap();
        let written = smiles_api::write_with(
            (&molecule, &perception),
            &smiles_api::SmilesWriteOptions::isomeric(),
        )
        .unwrap();
        assert_eq!(written, source);
        let round_trip = read_smiles(&written).unwrap();
        let round_trip_perception = perceive(&round_trip).unwrap();
        assert_eq!(
            smiles_api::write_with(
                (&round_trip, &round_trip_perception),
                &smiles_api::SmilesWriteOptions::canonical()
            )
            .unwrap(),
            smiles_api::write_with(
                (&molecule, &perception),
                &smiles_api::SmilesWriteOptions::canonical()
            )
            .unwrap()
        );
    }
    let branched = read_smiles("CC(CCC)O").unwrap();
    let branched_perception = perceive(&branched).unwrap();
    assert_eq!(
        smiles_api::write_with(
            (&branched, &branched_perception),
            &smiles_api::SmilesWriteOptions::ordinary()
        )
        .unwrap(),
        "CC(CCC)O"
    );
    // Aromatic spelling still needs the explicit single bond between rings.
    let biphenyl = read_smiles("c1ccccc1-c1ccccc1").unwrap();
    let biphenyl_perception = perceive(&biphenyl).unwrap();
    assert!(smiles_api::write_with(
        (&biphenyl, &biphenyl_perception),
        &smiles_api::SmilesWriteOptions::ordinary()
    )
    .unwrap()
    .contains('-'));
    assert!(!smiles_api::write_with(
        (&biphenyl, &biphenyl_perception),
        &smiles_api::SmilesWriteOptions::isomeric()
    )
    .unwrap()
    .contains('-'));
}

#[test]
fn canonical_smiles_prefers_clean_simple_ring_closure() {
    // RDKit 2026.03.3 writes 1,3-cyclohexadiene as `C1=CCCC=C1`.
    let molecule = read_smiles("C1=CC=CCC1").expect("cyclohexadiene parses");
    let perception = perceive(&molecule).expect("cyclohexadiene perceives");

    let written = smiles_api::write_with(
        (&molecule, &perception),
        &smiles_api::SmilesWriteOptions::canonical(),
    )
    .expect("canonical SMILES should write");

    assert_eq!(written, "C1=CCCC=C1");
}

#[test]
fn canonical_smiles_converges_after_aromaticity_perception() {
    let aromatic = read_smiles("c1ccccc1").expect("aromatic benzene parses");
    let kekule = read_smiles("C1=CC=CC=C1").expect("Kekule benzene parses");
    let aromatic_perception = perceive(&aromatic).expect("aromatic benzene perceives");
    let kekule_perception = perceive(&kekule).expect("Kekule benzene perceives");

    let aromatic_written = smiles_api::write_with(
        (&aromatic, &aromatic_perception),
        &smiles_api::SmilesWriteOptions::canonical(),
    )
    .expect("aromatic benzene canonicalizes");
    let kekule_written = smiles_api::write_with(
        (&kekule, &kekule_perception),
        &smiles_api::SmilesWriteOptions::canonical(),
    )
    .expect("perceived Kekule benzene canonicalizes");

    assert_eq!(aromatic_written, kekule_written);
    assert_eq!(aromatic_written, "c1ccccc1");
}

#[test]
fn all_smiles_writers_round_trip_lossless_hydrogen_declarations() {
    for (source, expected) in [
        ("C", ImplicitHydrogens::Inferred),
        ("[C]", ImplicitHydrogens::Fixed(0)),
        ("[CH]", ImplicitHydrogens::Fixed(1)),
        ("[NH4+]", ImplicitHydrogens::Fixed(4)),
    ] {
        let molecule = read_smiles(source).unwrap_or_else(|error| panic!("{source}: {error}"));
        for (writer, written) in [
            (
                "regular",
                smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::ordinary()),
            ),
            (
                "canonical",
                smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::canonical()),
            ),
            (
                "isomeric",
                smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::isomeric()),
            ),
        ] {
            let written = written
                .unwrap_or_else(|error| panic!("{writer} writer rejected {source}: {error}"));
            let reparsed = read_smiles(&written).unwrap_or_else(|error| {
                panic!("{writer} output for {source} did not parse ({written}): {error}")
            });
            assert_eq!(
                reparsed
                    .atom(AtomIndex::new(0))
                    .expect("single atom")
                    .hydrogens(),
                expected,
                "{writer} writer changed {source} through {written}"
            );
        }
    }
}

#[test]
fn all_smiles_writers_preserve_implicit_hydrogen_counts() {
    for (symbol, hydrogens, total) in [
        ("C", ImplicitHydrogens::Inferred, 4),
        ("C", ImplicitHydrogens::Fixed(4), 4),
        ("N", ImplicitHydrogens::Inferred, 3),
        ("N", ImplicitHydrogens::Fixed(3), 3),
        ("O", ImplicitHydrogens::Inferred, 2),
        ("O", ImplicitHydrogens::Fixed(2), 2),
    ] {
        let mut atom = Atom::new(Element::from_symbol(symbol).unwrap());
        atom = atom.with_hydrogens(hydrogens);
        let mut editor = TopologyEditor::new();
        let id = editor.add_atom(atom).unwrap();
        let (molecule, _) = editor.finish().unwrap();
        let perception = perceive(&molecule).unwrap();
        assert_eq!(perception.implicit_hydrogens(id), Some(total));
        let before = molecule.clone();
        for written in [
            smiles_api::write_with(
                (&molecule, &perception),
                &smiles_api::SmilesWriteOptions::ordinary(),
            ),
            smiles_api::write_with(
                (&molecule, &perception),
                &smiles_api::SmilesWriteOptions::isomeric(),
            ),
            smiles_api::write_with(
                (&molecule, &perception),
                &smiles_api::SmilesWriteOptions::canonical(),
            ),
        ] {
            let written = written.unwrap();
            let reparsed = read_smiles(&written).unwrap();
            let reparsed_perception = perceive(&reparsed).unwrap();
            let (id, atom) = reparsed.atoms().next().unwrap();
            assert_eq!(
                reparsed_perception.implicit_hydrogens(id),
                Some(total),
                "{symbol}: {written}"
            );
            assert_eq!(atom.element().symbol(), symbol);
            assert_eq!(atom.formal_charge(), 0);
            assert_eq!(atom.radical(), None);
            assert_eq!(molecule, before);
        }
    }
}

#[test]
fn smiles_writers_round_trip_bracket_radical_electrons_and_unspecified_spin() {
    for source in [
        "[C]", "[CH]", "[CH2]", "[CH3]", "[13CH3]", "[CH2-]", "[NH2]", "[OH]", "[Co]",
    ] {
        let molecule = read_smiles(source).unwrap();
        let before = molecule.clone();
        let original = molecule.atoms().next().unwrap();
        assert!(original.1.radical().is_some(), "{source}");
        for written in [
            smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::ordinary()),
            smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::isomeric()),
            smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::canonical()),
        ] {
            let written = written.unwrap();
            let reparsed = read_smiles(&written).unwrap();
            let atom = reparsed.atoms().next().unwrap();
            assert_eq!(atom, original, "{source} -> {written}");
            assert_eq!(molecule, before);
        }
    }
}

#[test]
fn bracket_radicals_are_consistent_across_aromatic_and_localized_notation() {
    for (aromatic, localized) in [
        ("[c]1ccccc1", "[C]1=CC=CC=C1"),
        ("[c]1ccncc1", "[C]1=CC=NC=C1"),
    ] {
        let mut canonical = Vec::new();
        for source in [aromatic, localized] {
            let molecule = read_smiles(source).unwrap();
            let perception = perceive(&molecule).unwrap();
            assert_eq!(
                molecule.atom(AtomIndex::new(0)).unwrap().radical(),
                AtomRadical::new(1, None),
                "{source}"
            );
            let expected = smiles_api::write_with(
                (&molecule, &perception),
                &smiles_api::SmilesWriteOptions::canonical(),
            )
            .unwrap();
            for written in [
                smiles_api::write_with(
                    (&molecule, &perception),
                    &smiles_api::SmilesWriteOptions::ordinary(),
                )
                .unwrap(),
                smiles_api::write_with(
                    (&molecule, &perception),
                    &smiles_api::SmilesWriteOptions::isomeric(),
                )
                .unwrap(),
                expected.clone(),
            ] {
                let restored = read_smiles(&written).unwrap();
                let restored_perception = perceive(&restored).unwrap();
                assert_eq!(
                    smiles_api::write_with(
                        (&restored, &restored_perception),
                        &smiles_api::SmilesWriteOptions::canonical()
                    )
                    .unwrap(),
                    expected,
                    "{source} -> {written}"
                );
                let radicals = restored
                    .atoms()
                    .filter_map(|(_, atom)| atom.radical())
                    .collect::<Vec<_>>();
                assert_eq!(radicals, vec![AtomRadical::new(1, None).unwrap()]);
            }
            canonical.push(expected);
        }
        assert_eq!(canonical[0], canonical[1]);
    }
}

#[test]
fn smiles_writers_reject_brackets_that_would_change_radical_occupancy() {
    for (hydrogens, radical) in [(0, None), (2, AtomRadical::new(1, None))] {
        let mut atom = carbon();
        atom = atom.with_hydrogens(ImplicitHydrogens::Fixed(hydrogens));
        atom = atom.with_radical(radical);
        let mut editor = TopologyEditor::new();
        editor.add_atom(atom).unwrap();
        let (molecule, _) = editor.finish().unwrap();
        for result in [
            smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::ordinary()),
            smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::isomeric()),
            smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::canonical()),
        ] {
            assert!(result
                .unwrap_err()
                .message()
                .contains("radical electrons or spin"));
        }
    }
}

#[test]
fn isomeric_smiles_writes_tetrahedral_elements_from_stereo_model() {
    let molecule = read_smiles("F[C@H](Cl)Br").expect("tetrahedral SMILES should parse");
    assert_eq!(
        molecule
            .atom(AtomIndex::new(1))
            .expect("stereo center")
            .hydrogens(),
        ImplicitHydrogens::Fixed(1)
    );

    let written = smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::isomeric())
        .expect("tetrahedral stereo should write");

    assert_eq!(written, "F[C@H](Cl)Br");
    let reparsed = read_smiles(&written).expect("isomeric output should parse");
    assert_eq!(
        reparsed
            .atom(AtomIndex::new(1))
            .expect("reparsed stereo center")
            .hydrogens(),
        ImplicitHydrogens::Fixed(1)
    );
    let stereo = reparsed
        .stereo_elements()
        .map(|(_, element)| element)
        .collect::<Vec<_>>();
    assert_eq!(stereo.len(), 1);
    match &stereo[0].kind {
        StereoElementKind::Tetrahedral(tetrahedral) => {
            assert_eq!(tetrahedral.center, AtomIndex::new(1));
            assert_eq!(
                tetrahedral.orientation,
                Some(TetrahedralOrientation::Clockwise)
            );
            assert_eq!(
                tetrahedral.carriers,
                [
                    StereoCarrier::Atom(AtomIndex::new(0)),
                    StereoCarrier::Atom(AtomIndex::new(2)),
                    StereoCarrier::Atom(AtomIndex::new(3)),
                    StereoCarrier::ImplicitHydrogen,
                ]
            );
        }
        other => panic!("expected tetrahedral stereo, found {other:?}"),
    }
}

#[test]
fn isomeric_smiles_writes_directional_double_bond_elements() {
    for (input, expected_output, expected_orientation) in [
        ("C/C=C\\C", "C/C=C\\C", DoubleBondOrientation::Together),
        ("C/C=C/C", "C/C=C/C", DoubleBondOrientation::Opposite),
    ] {
        let molecule = read_smiles(input).expect("directional alkene should parse");
        let perception = perceive(&molecule).expect("directional alkene should perceive");

        let written = smiles_api::write_with(
            (&molecule, &perception),
            &smiles_api::SmilesWriteOptions::isomeric(),
        )
        .expect("double-bond stereo should write");

        assert_eq!(written, expected_output);
        let reparsed = read_smiles(&written).expect("isomeric alkene output should parse");
        perceive(&reparsed).expect("isomeric alkene output should perceive");
        let stereo = reparsed
            .stereo_elements()
            .filter_map(|(_, element)| match &element.kind {
                StereoElementKind::DoubleBond(stereo) => Some(stereo),
                StereoElementKind::Tetrahedral(_)
                | StereoElementKind::Allene(_)
                | StereoElementKind::Axis(_) => None,
            })
            .collect::<Vec<_>>();
        assert_eq!(stereo.len(), 1);
        assert_eq!(stereo[0].orientation, Some(expected_orientation));
    }
}

#[test]
fn isomeric_smiles_preserves_pubchem_fused_quaternary_center() {
    let molecule = read_smiles("C[C@]12CCCC(C1CCC3=CC(=C(C=C23)C(=O)OC)C(=O)OC)(C)C")
        .expect("fused quaternary center should parse");
    let mut perception = perceive(&molecule).expect("fused quaternary center should perceive");
    let report = kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
        .expect("CIP assignment should succeed");
    assert_eq!(report.assigned[0].descriptor, StereoDescriptor::S);

    let written = smiles_api::write_with(
        (&molecule, &perception),
        &smiles_api::SmilesWriteOptions::isomeric(),
    )
    .expect("fused quaternary center should write");
    let reparsed = read_smiles(&written).expect("isomeric fused center output should parse");
    let mut reparsed_perception =
        perceive(&reparsed).expect("isomeric fused center output should perceive");
    let report =
        kekule_chem::stereo::cip::assign_cip_descriptors(&reparsed, &mut reparsed_perception)
            .expect("CIP reassignment should succeed");

    assert_eq!(report.assigned[0].descriptor, StereoDescriptor::S);
}

#[test]
fn smiles_directional_carrier_search_preserves_partial_branched_polyene_stereo() {
    let molecule = read_smiles("F/C=C(C=C(C)/C=C/F)/C").unwrap();
    let mut perception = perceive(&molecule).unwrap();
    assert_eq!(molecule.stereo_elements().count(), 2);
    let expected = assigned_descriptors(&molecule, &mut perception);
    for written in [
        smiles_api::write_with(
            (&molecule, &perception),
            &smiles_api::SmilesWriteOptions::isomeric(),
        )
        .unwrap(),
        smiles_api::write_with(
            (&molecule, &perception),
            &smiles_api::SmilesWriteOptions::canonical(),
        )
        .unwrap(),
    ] {
        let restored = read_smiles(&written).unwrap();
        let mut restored_perception = perceive(&restored).unwrap();
        assert_eq!(restored.stereo_elements().count(), 2, "{written}");
        let mut actual = assigned_descriptors(&restored, &mut restored_perception);
        let mut expected = expected.clone();
        actual.sort_by_key(|value| format!("{value:?}"));
        expected.sort_by_key(|value| format!("{value:?}"));
        assert_eq!(actual, expected, "{written}");
    }
}

#[test]
fn canonical_smiles_preserves_aromatic_high_order_bonds() {
    let molecule = read_smiles("C1=CC#CC=C1").expect("cyclohexyne parses");
    let perception = perceive(&molecule).expect("cyclohexyne perceives");

    let (written, reparsed, reparsed_perception) =
        canonical_smiles_round_trip(Perceived::new(&molecule, &perception).unwrap());
    assert!(written.contains('#'), "{written}");
    assert!(reparsed
        .bonds()
        .any(|(bond_id, bond)| bond.order() == BondOrder::Triple
            && aromatic_bond(&reparsed_perception, bond_id)));
}

#[test]
fn canonical_smiles_brackets_atoms_whose_hydrogens_are_not_inferred() {
    // Atoms bonded to metals and hypervalent or heavy main-group atoms keep
    // explicit hydrogen counts. Every expected string matches RDKit 2026.09.1
    // canonical SMILES for the same input.
    for (source, expected) in [
        ("c1ccccc1[Hg]", "[Hg][c]1ccccc1"),
        (
            "C1=CC=C(C(=C1)[N+](=O)[O-])[Hg]",
            "O=[N+]([O-])c1cccc[c]1[Hg]",
        ),
        ("CC[Hg+]", "C[CH2][Hg+]"),
        ("C[Tl](C)C", "[CH3][Tl]([CH3])[CH3]"),
        ("C[Sb](C)C", "[CH3][Sb]([CH3])[CH3]"),
        ("C[Na]", "[CH3][Na]"),
        ("Br[Pt+2]Br", "[Br][Pt+2][Br]"),
        ("Cl[Cr]Cl", "[Cl][Cr][Cl]"),
        ("OP(=O)O", "O=[PH](O)O"),
        (
            "C1=CC=C(C=C1)[Ge](Cl)(Cl)Cl",
            "[Cl][Ge]([Cl])([Cl])[c]1ccccc1",
        ),
        (
            "C1=CC=C(C=C1)[SnH](C2=CC=CC=C2)Cl",
            "[Cl][SnH]([c]1ccccc1)[c]1ccccc1",
        ),
        ("C1=C[Te]C=C1", "c1cc[te]c1"),
        (
            "CCOC(=O)C1=C(C(=C(N1)C)C(=O)OC(C)(C)C)C",
            "CCOC(=O)c1[nH]c(C)c(C(=O)OC(C)(C)C)c1C",
        ),
    ] {
        let molecule = read_smiles(source).unwrap();
        let perception = perceive(&molecule).unwrap();
        let (written, _, _) =
            canonical_smiles_round_trip(Perceived::new(&molecule, &perception).unwrap());
        assert_eq!(written, expected, "{source}");
    }
}

#[test]
fn smiles_writer_rejects_lossy_bonds_and_stereo() {
    let mut molecule = TopologyEditor::new();
    let a = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let b = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let bond = molecule.add_bond(a, b, BondOrder::Dative).expect("bond");
    let mut molecule = molecule.into_unchecked();
    assert!(
        smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::ordinary())
            .expect_err("dative bond should be rejected")
            .message()
            .contains("cannot state zero-order or dative bonds")
    );

    crate::support::edit(&mut molecule, |editor| {
        editor
            .set_bond_order(bond, BondOrder::Single)
            .expect("bond");
    });
    let c = crate::support::edit(&mut molecule, |editor| {
        editor.add_atom(carbon()).expect("third atom")
    });
    let d = crate::support::edit(&mut molecule, |editor| {
        editor.add_atom(carbon()).expect("fourth atom")
    });
    crate::support::edit(&mut molecule, |editor| {
        editor
            .add_bond_unpruned(a, c, BondOrder::Single)
            .expect("bond");
    });
    crate::support::edit(&mut molecule, |editor| {
        editor
            .add_bond_unpruned(a, d, BondOrder::Single)
            .expect("bond");
    });
    crate::support::edit(&mut molecule, |editor| {
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
                TetrahedralStereo {
                    center: a,
                    carriers: [
                        StereoCarrier::Atom(b),
                        StereoCarrier::Atom(c),
                        StereoCarrier::Atom(d),
                        StereoCarrier::ImplicitHydrogen,
                    ],
                    orientation: Some(TetrahedralOrientation::Clockwise),
                },
            )))
            .expect("atom stereo");
    });
    assert!(
        smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::ordinary())
            .expect_err("atom chirality should be rejected")
            .message()
            .contains("stereochemistry")
    );

    let element = molecule
        .stereo_element_ids()
        .next()
        .expect("stereo element");
    crate::support::edit(&mut molecule, |editor| {
        editor
            .remove_stereo_element(element)
            .expect("remove atom stereo");
    });
    crate::support::edit(&mut molecule, |editor| {
        let mut atom = editor.atom_mut(a).expect("atom");
        atom.set_radical(AtomRadical::new(2, Some(3)));
        atom.set_hydrogens(ImplicitHydrogens::Fixed(1));
    });
    assert!(
        smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::ordinary())
            .expect_err("ordinary SMILES cannot preserve an explicit spin assertion")
            .message()
            .contains("spin multiplicity")
    );

    crate::support::edit(&mut molecule, |editor| {
        let mut atom = editor.atom_mut(a).expect("atom");
        atom.set_radical(AtomRadical::new(1, None));
        atom.set_hydrogens(ImplicitHydrogens::Fixed(0));
    });
    let written = smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::ordinary())
        .expect("no-implicit-hydrogen atom should write");
    assert!(written.contains("[C]"));
    let reparsed = read_smiles(&written).expect("writer output should parse");
    assert!(reparsed
        .atoms()
        .any(|(_, atom)| !atom.hydrogens().is_inferred()));
}

#[test]
fn a_supplied_perception_without_valence_fails_and_none_is_perceived() {
    // The isotope forces a bracket, which must spell out the inferred count.
    let mut atom = carbon();
    atom = atom.with_isotope(NonZeroU16::new(13));
    let mut graph = TopologyEditor::new();
    graph.add_atom(atom).expect("carbon");
    let (molecule, _) = graph.finish().expect("single atom molecule");

    let empty = Perception::empty(&molecule);
    let unperceived = Perceived::new(&molecule, &empty).unwrap();
    for (writer, result) in [
        (
            "regular",
            smiles_api::write_with(
                (unperceived.topology(), unperceived.perception()),
                &smiles_api::SmilesWriteOptions::ordinary(),
            ),
        ),
        (
            "canonical",
            smiles_api::write_with(
                (unperceived.topology(), unperceived.perception()),
                &smiles_api::SmilesWriteOptions::canonical(),
            ),
        ),
        (
            "isomeric",
            smiles_api::write_with(
                (unperceived.topology(), unperceived.perception()),
                &smiles_api::SmilesWriteOptions::isomeric(),
            ),
        ),
    ] {
        let error = match result {
            Err(error) => error,
            Ok(written) => {
                panic!("{writer} writer must not guess an unperceived inferred count: {written}")
            }
        };
        assert_eq!(
            error.kind(),
            kekule_core::diagnostics::DiagnosticKind::MissingPerception,
            "{writer}: {error}"
        );
    }
    for options in [
        smiles_api::SmilesWriteOptions::ordinary(),
        smiles_api::SmilesWriteOptions::isomeric(),
        smiles_api::SmilesWriteOptions::canonical(),
    ] {
        assert_eq!(
            smiles_api::write_with(&molecule, &options).unwrap(),
            "[13CH4]"
        );
    }
}

#[test]
fn isomeric_smiles_materializes_required_tetrahedral_hydrogen_without_mutating_source() {
    let mut molecule = read_smiles("FC(Cl)Br").expect("tetrahedral graph should parse");
    let perception = perceive(&molecule).expect("tetrahedral graph should perceive");
    let center = AtomIndex::new(1);
    assert_eq!(
        molecule.atom(center).expect("center").hydrogens(),
        ImplicitHydrogens::Inferred
    );
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(center)),
        Some(1)
    );
    crate::support::edit(&mut molecule, |editor| {
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
                TetrahedralStereo {
                    center,
                    carriers: [
                        StereoCarrier::Atom(AtomIndex::new(0)),
                        StereoCarrier::Atom(AtomIndex::new(2)),
                        StereoCarrier::Atom(AtomIndex::new(3)),
                        StereoCarrier::ImplicitHydrogen,
                    ],
                    orientation: Some(TetrahedralOrientation::Clockwise),
                },
            )))
            .expect("canonical tetrahedral element");
    });
    let mut perception = perceive(&molecule).expect("tetrahedral graph should perceive");

    let before = assigned_descriptors(&molecule, &mut perception);
    for written in [
        smiles_api::write_with(
            (&molecule, &perception),
            &smiles_api::SmilesWriteOptions::isomeric(),
        )
        .unwrap(),
        smiles_api::write_with(
            (&molecule, &perception),
            &smiles_api::SmilesWriteOptions::canonical(),
        )
        .unwrap(),
    ] {
        let restored = read_smiles(&written).unwrap();
        let mut restored_perception = perceive(&restored).unwrap();
        assert_eq!(
            assigned_descriptors(&restored, &mut restored_perception),
            before
        );
        assert!(written.contains("@H"), "{written}");
    }
    assert_eq!(
        molecule.atom(center).expect("center").hydrogens(),
        ImplicitHydrogens::Inferred
    );
}

#[test]
fn isomeric_smiles_flips_tetrahedral_marker_for_odd_writer_carrier_order() {
    let mut molecule = read_smiles("F[C@H](Cl)Br").expect("tetrahedral SMILES should parse");
    let element = molecule
        .stereo_element_ids()
        .next()
        .expect("stereo element");
    crate::support::edit(&mut molecule, |editor| {
        editor
            .remove_stereo_element(element)
            .expect("remove parsed stereo");
    });
    crate::support::edit(&mut molecule, |editor| {
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
                TetrahedralStereo {
                    center: AtomIndex::new(1),
                    carriers: [
                        StereoCarrier::Atom(AtomIndex::new(0)),
                        StereoCarrier::ImplicitHydrogen,
                        StereoCarrier::Atom(AtomIndex::new(3)),
                        StereoCarrier::Atom(AtomIndex::new(2)),
                    ],
                    orientation: Some(TetrahedralOrientation::Clockwise),
                },
            )))
            .expect("replacement stereo element");
    });

    let written = smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::isomeric())
        .expect("tetrahedral stereo should write");

    assert_eq!(written, "F[C@@H](Cl)Br");
}

#[test]
fn isomeric_smiles_accepts_interpreted_source_stereo_and_leaves_unknown_stereo_unmarked() {
    let directional = read_smiles("C/C=C\\C").expect("directional bond markers should parse");
    let written = smiles_api::write_with(&directional, &smiles_api::SmilesWriteOptions::isomeric())
        .expect("interpreted directional stereo should write without perception");
    assert!(written.contains('/') || written.contains('\\'));

    // SMILES has no notation for an explicitly unknown configuration. Like
    // RDKit 2026.03.3, whose canonical SMILES for the unmarked molecules are
    // FC(Cl)Br and CC=CC, the writers leave it unmarked.
    for (source, isomeric, canonical) in [
        ("F[C@H](Cl)Br", "F[CH](Cl)Br", "FC(Cl)Br"),
        ("C/C=C/C", "CC=CC", "CC=CC"),
    ] {
        let mut unknown = read_smiles(source).expect("stereo SMILES should parse");
        let element = unknown.stereo_element_ids().next().expect("stereo element");
        let mut replacement = unknown
            .stereo_element(element)
            .expect("stereo element")
            .clone();
        match &mut replacement.kind {
            StereoElementKind::Tetrahedral(stereo) => stereo.orientation = None,
            StereoElementKind::DoubleBond(stereo) => stereo.orientation = None,
            other => panic!("expected tetrahedral or double-bond stereo, found {other:?}"),
        }
        crate::support::edit(&mut unknown, |editor| {
            editor
                .replace_stereo_element(element, replacement)
                .expect("valid replacement");
        });
        let unknown_perception = perceive(&unknown).expect("molecule perceives");
        assert_eq!(
            smiles_api::write_with(
                (&unknown, &unknown_perception),
                &smiles_api::SmilesWriteOptions::isomeric()
            )
            .unwrap(),
            isomeric
        );
        assert_eq!(
            smiles_api::write_with(
                (&unknown, &unknown_perception),
                &smiles_api::SmilesWriteOptions::canonical()
            )
            .unwrap(),
            canonical
        );
        assert!(unknown
            .stereo_elements()
            .next()
            .is_some_and(|(_, element)| !element.is_specified()));
    }
}

#[test]
fn smiles_writer_reuses_ring_labels_after_closure() {
    let mut molecule = TopologyEditor::new();
    let atoms = (0..16)
        .map(|_| {
            molecule
                .add_atom(carbon())
                .expect("atom identifier capacity")
        })
        .collect::<Vec<_>>();
    for left in 0..atoms.len() {
        for right in (left + 1)..atoms.len() {
            molecule
                .add_bond(atoms[left], atoms[right], BondOrder::Single)
                .expect("complete graph bond should be valid");
        }
    }

    let molecule = molecule.into_unchecked();
    let written =
        smiles_api::write_with(&molecule, &smiles_api::SmilesWriteOptions::ordinary()).unwrap();
    let restored = read_smiles(&written).unwrap();
    assert_eq!(restored.atom_count(), molecule.atom_count());
    assert_eq!(restored.bond_count(), molecule.bond_count());
}

#[test]
fn smiles_aromatic_arsenic_round_trip() {
    let molecule = read_smiles("[as]1ccccc1").unwrap();
    let perception = perceive(&molecule).unwrap();
    for written in [
        smiles_api::write_with(
            (&molecule, &perception),
            &smiles_api::SmilesWriteOptions::isomeric(),
        )
        .unwrap(),
        smiles_api::write_with(
            (&molecule, &perception),
            &smiles_api::SmilesWriteOptions::canonical(),
        )
        .unwrap(),
    ] {
        let restored = read_smiles(&written).unwrap();
        let restored_perception = perceive(&restored).unwrap();
        assert_eq!(restored.atom_count(), 6);
        let hydrogens = |mol: Perceived<'_>| {
            mol.atoms()
                .map(|(id, atom)| {
                    usize::from(atom.hydrogens().represented_count())
                        + usize::from(
                            mol.perception()
                                .valence()
                                .and_then(|valence| valence.inferred_hydrogen_count(id))
                                .unwrap_or(0),
                        )
                })
                .sum::<usize>()
        };
        assert_eq!(
            hydrogens(Perceived::new(&restored, &restored_perception).unwrap()),
            hydrogens(Perceived::new(&molecule, &perception).unwrap())
        );
    }
}

/// The stereo element kinds of a SMILES record, with its
/// read and the double bonds whose directional marks it does not read.
fn smiles_stereo(
    source: &str,
) -> (
    Vec<StereoElementKind>,
    smiles_api::SmilesRead,
    Vec<BondIndex>,
) {
    let report = smiles_api::read_record(source).unwrap();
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
fn smiles_omits_e_z_at_double_bonds_without_e_z() {
    // Directional marks at a double bond that is aromatic, or whose endpoint
    // bears two identical terminal ligands, assert a configuration the bond
    // cannot have; the first two inputs are GEOM-drugs SMILES.
    for (source, bonds, tetrahedral) in [
        ("C/C(C)=C\\CN1CCN(CC#Cc2ccccc2)C[C@H]1CCO", vec![2], 1),
        ("C/C(C)=C/[C@H]1[C@H](C(=O)O)C1(C)C", vec![2], 2),
        ("F/C=C(/F)F", vec![1], 0),
        ("[H]/C([H])=C/C", vec![2], 0),
        ("[2H]/C([2H])=C/C", vec![2], 0),
        ("C/N=C(/N)N", vec![1], 0),
        // [18]annulene: every double bond is aromatic.
        (
            "C1=C/C=C/C=C/C=C/C=C/C=C/C=C/C=C/C=C/1",
            (0..9).map(|bond| 2 * bond).collect(),
            0,
        ),
    ] {
        let (kinds, report, omitted) = smiles_stereo(source);
        assert_eq!(
            omitted,
            bonds.into_iter().map(BondIndex::new).collect::<Vec<_>>(),
            "{source}"
        );
        assert!(
            kinds
                .iter()
                .all(|kind| matches!(kind, StereoElementKind::Tetrahedral(_))),
            "{source}: {kinds:?}"
        );
        assert_eq!(kinds.len(), tetrahedral, "{source}");
        assert_eq!(report.created_stereo_elements.len(), 0, "{source}");
    }
}
