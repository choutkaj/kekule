use crate::io::{
    canonicalize_molecule_for_publication, NormalizationError, SourceStereoBondMark,
    SourceStereoBondMarkKind, SourceStereoNormalizationError, SourceStereoNormalizationIssue,
};
use crate::math::Point3;
use crate::molecule::{AromaticityModel, BondOrder, Molecule, Perception, ValenceModel};
use crate::topology::TopologyEditor;
use crate::topology::{AtomIndex, BondIndex};
use crate::perception::{aromaticity as aromaticity_api, valence as valence_api};
use crate::properties::{PropertyKey, PropertyValue};
use crate::test_fixtures::{
    assert_all_stale, carbon, chain_text, element_atom, mark_all_fresh, oxygen, read_smiles,
    read_smiles_with_report, CanonicalizeFixture,
};

fn oxo_halide(oxo_count: usize) -> (TopologyEditor, AtomIndex, Vec<AtomIndex>, Vec<BondIndex>) {
    let mut molecule = crate::molecule::TopologyEditor::new();
    let chlorine = molecule
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let hydroxyl = molecule
        .add_atom(oxygen())
        .expect("atom identifier capacity");
    molecule
        .add_bond(chlorine, hydroxyl, BondOrder::Single)
        .expect("hydroxyl bond");

    let mut oxygens = Vec::with_capacity(oxo_count);
    let mut bonds = Vec::with_capacity(oxo_count);
    for _ in 0..oxo_count {
        let oxygen = molecule
            .add_atom(oxygen())
            .expect("atom identifier capacity");
        let bond = molecule
            .add_bond(chlorine, oxygen, BondOrder::Double)
            .expect("oxo bond");
        oxygens.push(oxygen);
        bonds.push(bond);
    }
    (molecule, chlorine, oxygens, bonds)
}

#[test]
fn normalization_rewrites_hypervalent_oxo_halide_representation() {
    let (mut molecule, chlorine, oxygens, bonds) = oxo_halide(2);

    canonicalize_molecule_for_publication(&mut molecule, None, &[])
        .expect("normalization should succeed");

    assert_eq!(molecule.atom(chlorine).unwrap().formal_charge, 2);
    for oxygen in oxygens {
        assert_eq!(molecule.atom(oxygen).unwrap().formal_charge, -1);
    }
    for bond in bonds {
        assert_eq!(molecule.bond(bond).unwrap().order, BondOrder::Single);
    }
    assert_eq!(molecule.formal_charge(), 0);
}

#[test]
fn normalization_is_idempotent() {
    let (mut molecule, ..) = oxo_halide(2);

    molecule
        .canonicalize_fixture()
        .expect("first normalization should succeed");
    let once = molecule.clone();
    molecule
        .canonicalize_fixture()
        .expect("second normalization should succeed");

    assert_eq!(molecule, once);
}

#[test]
fn oxohalogen_cleanup_matches_rdkit_for_ester_and_declared_hydrogen_forms() {
    // Full represented charges and bond orders verified against RDKit 2026.03.3;
    // the periodate, chlorate and iodous acid rows against RDKit 2026.09.1.
    for (source, charges, inferred_hydrogens) in [
        (
            "CC(C)(C)OCl(=O)(=O)=O",
            vec![0, 0, 0, 0, 0, 3, -1, -1, -1],
            vec![3, 0, 3, 3, 0, 0, 0, 0, 0],
        ),
        ("[IH]=O", vec![1, -1], vec![0, 0]),
        ("[O-]=I(O)", vec![-1, 1, 0], vec![0, 0, 1]),
        (
            "[O-]I(=O)(=O)=O",
            vec![-1, 3, -1, -1, -1],
            vec![0, 0, 0, 0, 0],
        ),
        ("[O-]Cl(=O)=O", vec![-1, 2, -1, -1], vec![0, 0, 0, 0]),
        ("OI=O", vec![0, 1, -1], vec![1, 0, 0]),
    ] {
        let mut molecule = read_smiles(source).expect(source);
        assert_eq!(
            molecule
                .atoms()
                .map(|(_, atom)| atom.formal_charge)
                .collect::<Vec<_>>(),
            charges,
            "{source}"
        );
        assert!(molecule
            .bonds()
            .all(|(_, bond)| bond.order == BondOrder::Single));
        assert_eq!(molecule.perception(), &Perception::default());
        let represented = molecule.clone();
        molecule.perceive().expect(source);
        assert_eq!(
            molecule
                .atom_ids()
                .map(|atom| molecule
                    .perception()
                    .valence()
                    .and_then(|valence| valence.inferred_hydrogen_count(atom))
                    .unwrap())
                .collect::<Vec<_>>(),
            inferred_hydrogens,
            "{source}"
        );
        assert_eq!(molecule, represented, "perception must preserve {source}");
        assert_eq!(
            molecule.to_editor().finish().unwrap(),
            represented,
            "idempotent {source}"
        );
    }
}

#[test]
fn oxohalogen_cleanup_requires_only_oxygen_neighbors_and_odd_modeled_valence() {
    // RDKit 2026.09.1 likewise keeps CI(=O)=O and COI(=O)(N)C uncharged.
    for (source, double_bonds) in [
        ("OI(=O)(C)C", 1),
        ("OI(=O)O", 1),
        ("CI(=O)=O", 2),
        ("COI(=O)(N)C", 1),
    ] {
        let mut molecule = read_smiles(source).expect(source);
        assert!(
            molecule.atoms().all(|(_, atom)| atom.formal_charge == 0),
            "{source}"
        );
        assert_eq!(
            molecule
                .bonds()
                .filter(|(_, bond)| bond.order == BondOrder::Double)
                .count(),
            double_bonds,
            "{source}"
        );
        molecule.perceive().expect(source);
    }
}

#[test]
fn source_stereo_is_canonicalized_once_during_interpretation() {
    let (mut molecule, interpretation) =
        read_smiles_with_report("C/C=C\\F").expect("directional SMILES should interpret");

    assert_eq!(interpretation.created_stereo_elements().len(), 1);
    let once = molecule.clone();

    let second = molecule
        .canonicalize_fixture()
        .expect("second source-stereo normalization should succeed");
    assert!(second.created_stereo_elements.is_empty());
    assert!(second.warnings.is_empty());
    assert_eq!(molecule, once);
}

#[test]
fn direct_smiles_tetrahedral_stereo_is_preserved_without_duplication() {
    for smiles in ["F[C@](Cl)(Br)I", "F[C@@](Cl)(Br)I"] {
        let mut molecule = read_smiles(smiles).expect("tetrahedral SMILES should parse");
        assert_eq!(molecule.stereo_elements().count(), 1);

        let report = molecule
            .canonicalize_fixture()
            .expect("direct stereo should normalize");

        assert!(report.created_stereo_elements.is_empty());
        assert_eq!(molecule.stereo_elements().count(), 1);
    }
}

#[test]
fn publication_canonicalization_clears_preinstalled_perception() {
    let mut empty_state = read_smiles("C/C=C\\F").expect("directional SMILES should parse");
    let mut installed_state = empty_state.clone();
    mark_all_fresh(&mut installed_state);
    assert_ne!(installed_state.perception(), &Perception::default());

    let empty_report = empty_state
        .canonicalize_fixture()
        .expect("empty-state normalization should succeed");
    let installed_report = installed_state
        .canonicalize_fixture()
        .expect("installed-state normalization should succeed");

    assert_eq!(installed_report, empty_report);
    assert_eq!(
        installed_state
            .stereo_elements()
            .map(|(_, element)| element.clone())
            .collect::<Vec<_>>(),
        empty_state
            .stereo_elements()
            .map(|(_, element)| element.clone())
            .collect::<Vec<_>>()
    );
    assert_eq!(installed_state.perception(), &Perception::default());
}

#[test]
fn ambiguous_directional_source_marks_return_a_structured_publication_error() {
    let mut graph = crate::molecule::TopologyEditor::new();
    let left = graph.add_atom(carbon()).expect("left endpoint");
    let right = graph.add_atom(carbon()).expect("right endpoint");
    let left_a = graph.add_atom(carbon()).expect("left carrier");
    let left_b = graph.add_atom(element_atom("F")).expect("left carrier");
    let right_a = graph.add_atom(element_atom("Cl")).expect("right carrier");
    let double_bond = graph
        .add_bond(left, right, BondOrder::Double)
        .expect("double bond");
    let left_mark_a = graph
        .add_bond(left, left_a, BondOrder::Single)
        .expect("left carrier bond");
    let left_mark_b = graph
        .add_bond(left, left_b, BondOrder::Single)
        .expect("left carrier bond");
    let right_mark = graph
        .add_bond(right, right_a, BondOrder::Single)
        .expect("right carrier bond");
    let source_stereo = [
        (left_mark_a, left),
        (left_mark_b, left),
        (right_mark, right),
    ]
    .into_iter()
    .map(|(bond, from)| SourceStereoBondMark {
        bond,
        from,
        kind: SourceStereoBondMarkKind::DirectionalUp,
    })
    .collect::<Vec<_>>();
    let mut graph = graph.into_unchecked();
    mark_all_fresh(&mut graph);
    let mut molecule = graph;
    let error = molecule
        .canonicalize_fixture_with_source_stereo(&source_stereo)
        .expect_err("same-direction marks on both left carriers are ambiguous");

    assert!(matches!(
        error,
        NormalizationError::SourceStereo(SourceStereoNormalizationError { issues })
            if issues.contains(&SourceStereoNormalizationIssue::AmbiguousDirectionalBondMarks {
                double_bond,
                endpoint: left,
                mark_count: 2,
            })
    ));
    // This is interpreter-owned staging: its documented failure contract is
    // discard-on-error, and arbitrary perception is cleared before decoding.
    assert_eq!(molecule.perception(), &Perception::default());
}

#[test]
fn aromatic_smiles_is_localized_during_interpretation_then_perceived() {
    let mut molecule = read_smiles("c1ccccc1").expect("benzene should parse");
    assert!(molecule.perception().aromaticity().is_none());
    assert!(molecule
        .bonds()
        .all(|(_, bond)| matches!(bond.order, BondOrder::Single | BondOrder::Double)));
    assert_eq!(
        molecule
            .bonds()
            .filter(|(_, bond)| bond.order == BondOrder::Double)
            .count(),
        3
    );
    let localized = molecule.clone();

    molecule
        .canonicalize_fixture()
        .expect("benzene should normalize");

    assert_eq!(molecule.perception(), &Perception::default());
    assert_eq!(molecule, localized);
    assert_eq!(
        molecule
            .bonds()
            .filter(|(_, bond)| bond.order == BondOrder::Double)
            .count(),
        3
    );

    valence_api::perceive_valence(&mut molecule, ValenceModel::RdkitLike, Default::default())
        .expect("localized valence should be perceived");
    aromaticity_api::perceive_aromaticity(
        &mut molecule,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("localized aromaticity should be perceived");

    assert_eq!(
        molecule
            .perception()
            .aromaticity()
            .map(|aromaticity| aromaticity.model()),
        Some(AromaticityModel::RdkitLike)
    );
    assert!(molecule.atom_ids().all(|atom| molecule
        .perception()
        .aromaticity()
        .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
        == Some(true)));
    assert!(molecule.bond_ids().all(|bond| molecule
        .perception()
        .aromaticity()
        .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
        == Some(true)));
}

#[test]
fn normalization_preserves_already_localized_aromatic_input() {
    let mut molecule = read_smiles("c1ccc2ccccc2c1").expect("naphthalene should parse");

    molecule
        .canonicalize_fixture()
        .expect("first normalization should succeed");
    let once = molecule.clone();
    molecule
        .canonicalize_fixture()
        .expect("second normalization should succeed");

    assert_eq!(molecule, once);
    assert!(molecule
        .bonds()
        .all(|(_, bond)| { matches!(bond.order, BondOrder::Single | BondOrder::Double) }));
}

#[test]
fn invalid_aromatic_localization_fails_during_interpretation() {
    let error = read_smiles("c1cccc1")
        .expect_err("unlocalizable aromatic source must not publish a molecule");

    assert!(chain_text(&*error).contains("cannot be localized"));
}

#[test]
fn aromaticity_perception_preserves_complete_primary_representation() {
    let mut molecule =
        read_smiles("C1=CC=CC=C1[C@H](F)C/C=C/Cl").expect("localized stereo fixture should parse");
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("source").unwrap(),
            PropertyValue::String("fixture".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .atoms_mut()
        .set_value(
            PropertyKey::new("label").unwrap(),
            AtomIndex::new(0),
            Some(PropertyValue::Int(7)),
        )
        .unwrap();
    let first_bond = molecule.bond_ids().next().expect("first bond");
    molecule
        .properties_mut()
        .bonds_mut()
        .set_value(
            PropertyKey::new("source").unwrap(),
            first_bond,
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    let positions = crate::structure::Positions::from_angstrom(
        molecule
            .atom_ids()
            .map(|atom_id| Point3::new(atom_id.index() as f64, 0.0, 0.0))
            .collect::<Vec<_>>(),
    )
    .expect("valid positions");
    assert!(molecule.stereo_elements().next().is_some());
    assert_eq!(positions.len(), molecule.atom_count());
    valence_api::perceive_valence(&mut molecule, ValenceModel::RdkitLike, Default::default())
        .expect("valence perception");

    let mut represented_before = molecule.clone();
    clear_test_derived_state(&mut represented_before);
    aromaticity_api::perceive_aromaticity(
        &mut molecule,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("aromaticity perception");
    let mut represented_after = molecule.clone();
    clear_test_derived_state(&mut represented_after);

    assert_eq!(represented_after, represented_before);
    assert!(molecule.perception().aromaticity().is_some());
}

fn clear_test_derived_state(molecule: &mut Molecule) {
    molecule
        .install_perception(Perception::default())
        .expect("empty perception state should install");
}

#[test]
fn successful_normalization_clears_installed_perception() {
    let mut molecule = read_smiles("CCO").expect("ethanol should parse");
    mark_all_fresh(&mut molecule);
    assert_ne!(molecule.perception(), &Perception::default());

    molecule
        .canonicalize_fixture()
        .expect("normalization should succeed");

    assert_eq!(molecule.perception(), &Perception::default());
    assert_all_stale(&molecule);
}

#[test]
fn normalization_does_not_invent_large_oxohalogen_charges() {
    for oxo_count in [4, 128] {
        let (mut molecule, chlorine, oxygens, bonds) = oxo_halide(oxo_count);
        molecule
            .canonicalize_fixture()
            .expect("out-of-model chemistry is preserved");
        assert_eq!(molecule.atom(chlorine).unwrap().formal_charge, 0);
        assert!(oxygens
            .iter()
            .all(|&oxygen| molecule.atom(oxygen).unwrap().formal_charge == 0));
        assert!(bonds
            .iter()
            .all(|&bond| molecule.bond(bond).unwrap().order == BondOrder::Double));
        let mut molecule = molecule.into_unchecked();
        assert!(valence_api::perceive_valence(
            &mut molecule,
            ValenceModel::RdkitLike,
            Default::default()
        )
        .is_err());
    }
}
