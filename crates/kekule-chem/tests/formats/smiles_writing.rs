//! SMILES reading and writing of edge cases.

use kekule_chem::perception::Perception;
use kekule_chem::smiles as smiles_api;
use kekule_core::molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens};
use kekule_core::stereo::{
    DoubleBondOrientation, StereoCarrier, StereoDescriptor, StereoElementKind, StereoGroupKind,
    TetrahedralOrientation,
};
use kekule_core::topology::{AtomIndex, Topology, TopologyEditor};

use crate::support::{carbon, perceive, read_smiles};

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
