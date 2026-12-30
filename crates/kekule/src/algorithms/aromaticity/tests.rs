use super::*;

#[test]
fn huckel_electron_count_does_not_narrow_large_candidate_systems() {
    let donors = vec![AromaticElectronDonorType::One; 130];

    assert_eq!(huckel_electron_count_for_donors(&donors), Some(130));
}

#[test]
fn fused_ten_electron_system_marks_its_explicit_single_fusion_bond_aromatic() {
    let source = "On2c1-c(ccc2)ccn1";
    let document = crate::smiles::parse_str(source, Default::default()).expect("parses");
    let (molecule, report) = document
        .interpret(Default::default())
        .expect("interprets")
        .into_parts();
    let explicit_single_offset = source.find('-').expect("explicit single marker") + 1;
    let fusion_single = report
        .bond_mappings()
        .iter()
        .find(|mapping| mapping.source_offset() == explicit_single_offset)
        .map(|mapping| mapping.bond())
        .expect("explicit fusion single mapping");
    assert_eq!(
        molecule.bond(fusion_single).unwrap().order,
        BondOrder::Single
    );
    let mut perception = Perception::empty(&molecule);
    let valence = perceive_valence(
        &molecule,
        &mut perception,
        ValenceModel::RdkitLike,
        Default::default(),
    );
    assert!(valence.is_ok(), "{valence:#?}");
    perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default()).expect("rings");

    perceive_aromaticity(
        &molecule,
        &mut perception,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("fused aromaticity");

    let fusion = molecule.bond(fusion_single).expect("fusion bond");
    // Represented chemistry keeps the single bond; the rings are aromatic
    // only together, and the fusion bond is aromatic with them.
    assert_eq!(fusion.order, BondOrder::Single);
    assert_eq!(
        perception
            .aromaticity()
            .map(|aromaticity| aromaticity.bond_is_aromatic(fusion_single)),
        Some(true)
    );
    assert_eq!(
        molecule
            .atoms()
            .filter(|(atom_id, atom)| {
                atom.element.symbol() != "O"
                    && perception
                        .aromaticity()
                        .map(|aromaticity| aromaticity.atom_is_aromatic(*atom_id))
                        == Some(true)
            })
            .count(),
        9
    );
}

#[test]
fn canonical_localized_dye_assigns_nitrogen_hydrogens_before_aromaticity() {
    let input = "N2c1c(Nc3c2c6c(OS(=O)(=O)[O-])c7c(cccc7)c(OS(=O)(=O)[O-])c6cc3Cl)c4c(OS(=O)(=O)[O-])c5c(cccc5)c(OS(=O)(=O)[O-])c4cc1Cl";
    let molecule = crate::test_fixtures::read_smiles(input).expect("dye parses");
    let mut perception = Perception::empty(&molecule);
    let valence = perceive_valence(
        &molecule,
        &mut perception,
        ValenceModel::RdkitLike,
        Default::default(),
    );
    assert!(valence.is_ok(), "{valence:#?}");
    let valence_nitrogens = molecule
        .atoms()
        .filter(|(_, atom)| atom.element.symbol() == "N")
        .map(|(atom_id, _)| perception.implicit_hydrogens(&molecule, atom_id))
        .collect::<Vec<_>>();
    assert_eq!(valence_nitrogens, vec![Some(1), Some(1)]);
    assert!(perception.aromaticity().is_none());
    perceive_aromaticity(
        &molecule,
        &mut perception,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("aromaticity");

    let nitrogens = molecule
        .atoms()
        .filter(|(_, atom)| atom.element.symbol() == "N")
        .map(|(atom_id, _)| {
            (
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(atom_id)),
                perception.implicit_hydrogens(&molecule, atom_id),
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(
        nitrogens,
        vec![(Some(false), Some(1)), (Some(false), Some(1))]
    );
}

#[test]
fn neutral_carbon_radical_can_complete_an_aromatic_sextet() {
    let mut molecule =
        crate::test_fixtures::read_smiles("C1=CC(=CC=[C]1)N").expect("aminophenyl radical parses");
    crate::test_fixtures::edit(&mut molecule, |editor| {
        editor
            .atom_mut(AtomIndex::new(5))
            .expect("source-selected radical carbon")
            .set_radical(AtomRadical::new(1, Some(2)));
    });
    let mut perception = Perception::empty(&molecule);
    let valence = perceive_valence(
        &molecule,
        &mut perception,
        ValenceModel::RdkitLike,
        Default::default(),
    );
    assert!(valence.is_ok(), "{valence:#?}");
    perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default())
        .expect("ring perception");
    let radical = molecule
        .atoms()
        .find_map(|(id, atom)| atom.radical.is_some().then_some(id))
        .expect("radical carbon");
    let radical_atom = molecule.atom(radical).expect("radical atom");
    let donor = rdkit_localized_atom_donor_type(
        Perceived::new(&molecule, &perception).unwrap(),
        radical,
        radical_atom,
    );
    assert_eq!(donor, AromaticElectronDonorType::One);
    assert!(atom_is_rdkit_aromatic_candidate_for_donor(
        Perceived::new(&molecule, &perception).unwrap(),
        radical,
        radical_atom,
        donor,
    ));

    perceive_aromaticity(
        &molecule,
        &mut perception,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("aromaticity perception");

    assert_eq!(
        molecule
            .atoms()
            .filter(|(atom_id, atom)| {
                atom.element.symbol() == "C"
                    && perception
                        .aromaticity()
                        .map(|aromaticity| aromaticity.atom_is_aromatic(*atom_id))
                        == Some(true)
            })
            .count(),
        6
    );
}

#[test]
fn charge_adjusted_candidate_valence_does_not_change_carbocation_electron_count() {
    for smiles in ["C1=C[C+]=CC(=C1)N", "C1=C[C+]=CC(=C1)C=O"] {
        let molecule = crate::test_fixtures::read_smiles(smiles).expect("carbocation parses");
        let perception = Perception::of(&molecule).expect("carbocation perceives");
        assert!(
            molecule.atom_ids().all(|atom_id| {
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(atom_id))
                    == Some(false)
            }),
            "{smiles}"
        );
    }
}

#[test]
fn rdkit_candidate_elements_include_light_main_group_and_heavy_chalcogens() {
    // Full atom/bond masks checked against RDKit 2026.03.3 MolFromSmiles.
    for (source, aromatic) in [
        ("[Be-]1=CC=CC=C1", true),
        ("[Mg-]1=CC=CC=C1", true),
        ("[Al]1=CC=CC=C1", true),
        ("[SiH]1=CC=CC=C1", true),
        ("[SiH-]1C=CC=C1", true),
        ("[PH]1C=CC=C1", true),
        ("[Se]1C=CC=C1", true),
        ("[Te]1C=CC=C1", true),
        ("[GeH]1=CC=CC=C1", false),
        ("[AsH]1C=CC=C1", false),
    ] {
        let molecule = crate::test_fixtures::read_smiles(source).expect(source);
        let perception = Perception::of(&molecule).expect(source);
        assert!(
            molecule.atom_ids().all(|atom| {
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
                    == Some(aromatic)
            }),
            "atom mask for {source}"
        );
        assert!(
            molecule.bond_ids().all(|bond| {
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
                    == Some(aromatic)
            }),
            "bond mask for {source}"
        );
    }
}

#[test]
fn exocyclic_electron_withdrawal_uses_all_neighbor_elements() {
    // Exocyclic halogens and transition metals participate in RDKit's
    // outer-electron electronegativity comparison despite not being ring
    // candidates. An equally or less electronegative neighbor does not
    // remove the carbon's electron.
    for (source, aromatic) in [
        ("C1(=[Cl+])C=CC=CC=C1", true),
        ("C1(=[I+])C=CC=CC=C1", true),
        ("C1(=[Fe])C=CC=CC=C1", true),
        ("C1(=[Se])C=CC=CC=C1", true),
        ("C1(=O)C=CC=CC=C1", true),
        ("C1(=C)C=CC=CC=C1", false),
        ("C1(=[SiH2])C=CC=CC=C1", false),
    ] {
        let molecule = crate::test_fixtures::read_smiles(source).expect(source);
        let perception = Perception::of(&molecule).expect(source);
        for atom in molecule.atom_ids() {
            assert_eq!(
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(atom)),
                Some(aromatic && atom.index() != 1),
                "{source}: {atom}"
            );
        }
        for (bond_id, bond) in molecule.bonds() {
            let (left, right) = bond.endpoints();
            assert_eq!(
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.bond_is_aromatic(bond_id)),
                Some(aromatic && left.index() != 1 && right.index() != 1),
                "{source}: {bond_id}"
            );
        }
    }
}

#[test]
fn zero_electron_carbon_with_exocyclic_multiple_bond_is_vacant() {
    let mut molecule = crate::test_fixtures::read_smiles("C1(=O)C=CC=CC=C1").expect("tropone");
    crate::test_fixtures::edit(&mut molecule, |editor| {
        editor
            .atom_mut(AtomIndex::new(0))
            .unwrap()
            .set_radical(AtomRadical::new(1, Some(2)));
    });
    let mut perception = Perception::empty(&molecule);
    perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default()).expect("rings");
    let atom = molecule.atom(AtomIndex::new(0)).unwrap();
    assert_eq!(
        count_rdkit_like_atom_pi_electrons(
            Perceived::new(&molecule, &perception).unwrap(),
            AtomIndex::new(0),
            atom
        ),
        Some(0)
    );
    assert_eq!(
        rdkit_localized_atom_donor_type(
            Perceived::new(&molecule, &perception).unwrap(),
            AtomIndex::new(0),
            atom
        ),
        AromaticElectronDonorType::Vacant
    );

    // Matches Kekulize(clearAromaticFlags=True), setting atom zero's
    // radical count to one, then SetAromaticity in RDKit 2026.03.3.
    perceive_aromaticity(
        &molecule,
        &mut perception,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("aromaticity");
    for atom in molecule.atom_ids() {
        assert_eq!(
            perception
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(atom)),
            Some(atom.index() != 1)
        );
    }
    for (bond_id, bond) in molecule.bonds() {
        let (left, right) = bond.endpoints();
        assert_eq!(
            perception
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(bond_id)),
            Some(left.index() != 1 && right.index() != 1)
        );
    }
}

#[test]
fn zero_bond_contributes_to_rdkit_unsaturation_degree() {
    let mut molecule = crate::test_fixtures::read_smiles("C1=C=CC=C1").expect("cyclic allene");
    let (helium, zero) = crate::test_fixtures::edit(&mut molecule, |editor| {
        let helium = editor
            .add_atom(Atom::new(Element::from_symbol("He").unwrap()))
            .unwrap();
        let zero = editor
            .add_bond_unpruned(AtomIndex::new(1), helium, BondOrder::Zero)
            .unwrap();
        (helium, zero)
    });
    let perception = Perception::of(&molecule).expect("zero bond model");

    // RDKit's raw graph degree includes the zero-order bond. The resulting
    // explicit-valence-minus-degree is one, so the two double bonds do not
    // trigger the multiple-unsaturation exclusion and donate two electrons.
    for atom in molecule.atom_ids() {
        assert_eq!(
            perception
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(atom)),
            Some(atom != helium)
        );
    }
    for bond in molecule.bond_ids() {
        assert_eq!(
            perception
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(bond)),
            Some(bond != zero)
        );
    }
}

#[test]
fn aromaticity_reperceives_a_ring_basis_of_another_revision() {
    let molecule = crate::test_fixtures::read_smiles("c1ccc2ccccc2c1").expect("parses");
    let mut perception = Perception::empty(&molecule);
    let options = RingPerceptionOptions::for_molecule(&molecule);
    perceive_rings(&molecule, &mut perception, options).expect("rings perceive");
    perception
        .rings
        .as_mut()
        .and_then(|rings| rings.basis.as_mut())
        .expect("basis installed")
        .revision = 0;

    perceive_aromaticity(
        &molecule,
        &mut perception,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("aromaticity perceives");

    let basis = perception
        .rings()
        .and_then(RingPerception::basis)
        .expect("basis installed");
    assert_eq!(
        basis.revision(),
        RingBasisModel::FiguerasSssrLike.revision()
    );
    assert_eq!(perception.aromaticity().map(|a| a.atoms().len()), Some(10));
}

mod fused;
