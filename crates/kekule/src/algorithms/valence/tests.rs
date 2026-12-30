use crate::molecule::{
    AromaticityModel, Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens, Perceived,
    Perception, RingMembership, ValenceModel, ValenceValidation,
};
use crate::perception::{
    aromaticity as aromaticity_api, rings as rings_api, rings::RingPerceptionOptions,
    valence as valence_api, valence::ValenceOptions,
};
use crate::smiles as smiles_api;
use crate::test_fixtures::{read_smiles, represented_molecule_snapshot, CanonicalizeFixture};
use crate::topology::AtomIndex;
use crate::topology::Topology;
use crate::topology::TopologyEditor;

#[test]
fn quadruple_bonds_contribute_four_to_both_endpoint_valences() {
    // RDKit 2026.03.3 UpdatePropertyCache(strict=True) assigns explicit valence
    // four and zero implicit H to both carbons connected by a QUADRUPLE bond.
    let mut editor = TopologyEditor::new();
    let carbon = Atom::new(Element::from_symbol("C").unwrap());
    let left = editor.add_atom(carbon.clone()).unwrap();
    let right = editor.add_atom(carbon).unwrap();
    let bond = editor.add_bond(left, right, BondOrder::Quadruple).unwrap();
    let molecule = editor.finish().unwrap().0;
    let mut perception = Perception::empty(&molecule);
    let represented = represented_molecule_snapshot(&molecule);

    valence_api::perceive_valence(
        &molecule,
        &mut perception,
        ValenceModel::RdkitLike,
        Default::default(),
    )
    .expect("RDKit accepts valence four at each endpoint");

    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(left)),
        Some(0)
    );
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(right)),
        Some(0)
    );
    assert_eq!(
        perception.valence().map(|valence| valence.validation()),
        Some(crate::molecule::ValenceValidation::Strict)
    );
    assert_eq!(molecule.bond(bond).unwrap().order, BondOrder::Quadruple);
    assert_eq!(represented_molecule_snapshot(&molecule), represented);
}

fn isolated_valence_state(
    symbol: &str,
    formal_charge: i8,
    radical: Option<AtomRadical>,
    hydrogens: ImplicitHydrogens,
) -> (Topology, AtomIndex) {
    let mut editor = TopologyEditor::new();
    let mut atom = Atom::new(Element::from_symbol(symbol).unwrap());
    atom.formal_charge = formal_charge;
    atom.radical = radical;
    atom.hydrogens = hydrogens;
    let id = editor.add_atom(atom).unwrap();
    (editor.finish().unwrap().0, id)
}

/// Builds an inference-enabled center whose hydrogens are `graph_hydrogens`
/// separate graph atoms, so they occupy valence without fixing its count.
fn valence_state_with_graph_hydrogens(
    symbol: &str,
    formal_charge: i8,
    radical: Option<AtomRadical>,
    graph_hydrogens: usize,
) -> (Topology, AtomIndex) {
    let mut editor = TopologyEditor::new();
    let mut atom = Atom::new(Element::from_symbol(symbol).unwrap());
    atom.formal_charge = formal_charge;
    atom.radical = radical;
    let id = editor.add_atom(atom).unwrap();
    for _ in 0..graph_hydrogens {
        let hydrogen = editor
            .add_atom(Atom::new(Element::from_symbol("H").unwrap()))
            .unwrap();
        editor.add_bond(id, hydrogen, BondOrder::Single).unwrap();
    }
    (editor.finish().unwrap().0, id)
}

#[test]
fn singlet_and_triplet_two_electron_centers_have_the_same_valence_occupancy() {
    for radical in [
        AtomRadical::new(2, Some(1)),
        AtomRadical::new(2, Some(3)),
        AtomRadical::new(2, None),
    ] {
        let (molecule, atom) = isolated_valence_state("C", 0, radical, ImplicitHydrogens::Inferred);
        let mut perception = Perception::empty(&molecule);
        valence_api::perceive_valence(
            &molecule,
            &mut perception,
            ValenceModel::RdkitLike,
            Default::default(),
        )
        .unwrap();
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            Some(2)
        );
        assert_eq!(molecule.atom(atom).unwrap().radical, radical);
    }
}

#[test]
fn original_unrestricted_and_noble_gas_valences_do_not_gain_radical_limits() {
    for (symbol, radical) in [("Li", None), ("He", AtomRadical::new(1, Some(2)))] {
        let (molecule, atom) = valence_state_with_graph_hydrogens(symbol, 1, radical, 1);
        let mut perception = Perception::empty(&molecule);
        valence_api::perceive_valence(
            &molecule,
            &mut perception,
            ValenceModel::RdkitLike,
            Default::default(),
        )
        .expect("RDKit preserves the original-element implicit-valence exemption");
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            Some(0)
        );
    }
}

#[test]
fn hypervalent_anions_mapping_to_unrestricted_elements_do_not_infer_hydrogen() {
    for symbol in ["S", "Se"] {
        let (molecule, atom) =
            isolated_valence_state(symbol, -5, None, ImplicitHydrogens::Inferred);
        let mut perception = Perception::empty(&molecule);
        valence_api::perceive_valence(
            &molecule,
            &mut perception,
            ValenceModel::RdkitLike,
            Default::default(),
        )
        .unwrap();
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            Some(0)
        );
    }
}

#[test]
fn extreme_charge_adjustments_are_bounded_without_overflow() {
    for charge in [i8::MIN, i8::MAX] {
        let (molecule, atom) =
            isolated_valence_state("C", charge, None, ImplicitHydrogens::Inferred);
        let mut perception = Perception::empty(&molecule);
        valence_api::perceive_valence(
            &molecule,
            &mut perception,
            ValenceModel::RdkitLike,
            Default::default(),
        )
        .unwrap();
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            Some(0)
        );
    }
}

#[test]
fn hydride_explicit_valence_compatibility_does_not_override_implicit_valence_rules() {
    for ((molecule, atom), succeeds) in [
        (
            isolated_valence_state("H", -1, None, ImplicitHydrogens::Fixed(2)),
            true,
        ),
        (valence_state_with_graph_hydrogens("H", -1, None, 2), false),
    ] {
        let mut perception = Perception::empty(&molecule);
        let result = valence_api::perceive_valence(
            &molecule,
            &mut perception,
            ValenceModel::RdkitLike,
            Default::default(),
        );
        assert_eq!(result.is_ok(), succeeds);
        valence_api::perceive_valence(
            &molecule,
            &mut perception,
            ValenceModel::RdkitLike,
            ValenceOptions::default()
                .with_validation(crate::molecule::ValenceValidation::Permissive),
        )
        .unwrap();
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            Some(0)
        );
    }
}

#[test]
fn valence_accepts_aromatic_input_localized_during_interpretation() {
    let molecule = read_smiles("c1ccccc1").expect("benzene should interpret");
    let mut perception = Perception::empty(&molecule);
    assert_eq!(
        molecule
            .bonds()
            .filter(|(_, bond)| bond.order == BondOrder::Double)
            .count(),
        3
    );
    assert_eq!(
        molecule
            .bonds()
            .filter(|(_, bond)| bond.order == BondOrder::Single)
            .count(),
        3
    );

    valence_api::perceive_valence(
        &molecule,
        &mut perception,
        ValenceModel::RdkitLike,
        Default::default(),
    )
    .expect("localized benzene valence should succeed");
    assert!(molecule.atom_ids().all(|atom| perception
        .valence()
        .and_then(|valence| valence.inferred_hydrogen_count(atom))
        == Some(1)));
}

#[test]
fn localized_aromatic_valence_replaces_previous_valence_transactionally() {
    let molecule = read_smiles("c1ccccc1").expect("benzene should interpret");
    let mut perception = Perception::empty(&molecule);
    let atom_ids = molecule.atom_ids().collect::<Vec<_>>();
    let bond_ids = molecule.bond_ids().collect::<Vec<_>>();
    perception.install_valence(
        ValenceModel::RdkitLike,
        ValenceValidation::Strict,
        atom_ids.iter().copied().map(|atom| (atom, 2)).collect(),
    );
    perception.install_ring_membership(RingMembership::from_flags(
        vec![true; atom_ids.len()],
        vec![true; bond_ids.len()],
    ));
    perception.begin_aromaticity(AromaticityModel::RdkitLike);
    for &atom in &atom_ids {
        perception.set_atom_aromatic(atom, true);
    }
    for bond in bond_ids {
        perception.set_bond_aromatic(bond, true);
    }
    valence_api::perceive_valence(
        &molecule,
        &mut perception,
        ValenceModel::RdkitLike,
        ValenceOptions::default().with_validation(crate::molecule::ValenceValidation::Permissive),
    )
    .expect("localized aromatic valence can be recomputed");

    assert!(molecule.atom_ids().all(|atom| perception
        .valence()
        .and_then(|valence| valence.inferred_hydrogen_count(atom))
        == Some(1)));
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_none());
}

fn assert_aromatic_valence_pipeline(
    smiles: &str,
    expected_inferred_hydrogens: &[u8],
    expected_aromatic_atoms: usize,
) {
    let molecule = read_smiles(smiles)
        .unwrap_or_else(|error| panic!("aromatic fixture should parse: {smiles}: {error}"));
    assert_aromatic_valence_pipeline_for_molecule(
        smiles,
        molecule,
        expected_inferred_hydrogens,
        expected_aromatic_atoms,
    );
}

fn assert_aromatic_valence_pipeline_for_molecule(
    label: &str,
    mut molecule: Topology,
    expected_inferred_hydrogens: &[u8],
    expected_aromatic_atoms: usize,
) {
    let smiles = label;

    molecule
        .canonicalize_fixture()
        .unwrap_or_else(|error| panic!("aromatic fixture should normalize: {smiles}: {error}"));
    assert!(molecule
        .bonds()
        .all(|(_, bond)| matches!(bond.order, BondOrder::Single | BondOrder::Double)));
    let mut perception = Perception::empty(&molecule);

    valence_api::perceive_valence(
        &molecule,
        &mut perception,
        ValenceModel::RdkitLike,
        Default::default(),
    )
    .unwrap_or_else(|error| panic!("localized valence should succeed: {smiles}: {error}"));
    assert!(perception.valence().is_some(), "{smiles}");
    assert!(perception.rings().is_none(), "{smiles}");
    assert!(perception.aromaticity().is_none(), "{smiles}");
    assert_eq!(
        molecule
            .atom_ids()
            .map(|atom| {
                perception
                    .valence()
                    .and_then(|valence| valence.inferred_hydrogen_count(atom))
                    .expect("complete valence assignment")
            })
            .collect::<Vec<_>>(),
        expected_inferred_hydrogens,
        "{smiles}"
    );

    rings_api::perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default())
        .unwrap_or_else(|error| panic!("ring perception should succeed: {smiles}: {error}"));
    aromaticity_api::perceive_aromaticity(
        &molecule,
        &mut perception,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .unwrap_or_else(|error| panic!("aromaticity perception should succeed: {smiles}: {error}"));
    assert_eq!(
        molecule
            .atom_ids()
            .filter(|atom| perception
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(*atom))
                == Some(true))
            .count(),
        expected_aromatic_atoms,
        "{smiles}"
    );
}

#[test]
fn normalized_aromatic_systems_perceive_valence_before_rings_and_aromaticity() {
    for (smiles, inferred_hydrogens, aromatic_atoms) in [
        ("c1ccccc1", &[1, 1, 1, 1, 1, 1][..], 6),
        ("n1ccccc1", &[0, 1, 1, 1, 1, 1][..], 6),
        ("[nH]1cccc1", &[0, 1, 1, 1, 1][..], 5),
        ("c1ccoc1", &[1, 1, 1, 0, 1][..], 5),
        ("c1ccsc1", &[1, 1, 1, 0, 1][..], 5),
        ("C[n+]1ccccc1", &[3, 0, 1, 1, 1, 1, 1][..], 6),
        ("c1[n-]cnn1", &[1, 0, 1, 0, 0][..], 5),
    ] {
        assert_aromatic_valence_pipeline(smiles, inferred_hydrogens, aromatic_atoms);
    }

    let mut radical = read_smiles("c1ccccc1").expect("radical fixture syntax should interpret");
    crate::test_fixtures::edit(&mut radical, |editor| {
        let mut radical_carbon = editor.atom_mut(AtomIndex::new(0)).expect("radical carbon");
        radical_carbon.set_radical(AtomRadical::new(1, Some(2)));
        radical_carbon.set_hydrogens(ImplicitHydrogens::Fixed(0));
    });
    assert_aromatic_valence_pipeline_for_molecule(
        "explicitly represented phenyl radical",
        radical,
        &[0, 1, 1, 1, 1, 1],
        6,
    );
}

#[test]
fn normalized_pyrrole_retains_represented_hydrogen_before_valence() {
    let mut molecule = read_smiles("[nH]1cccc1").expect("pyrrole should parse");
    molecule
        .canonicalize_fixture()
        .expect("pyrrole should normalize");
    let represented = represented_molecule_snapshot(&molecule);
    let mut perception = Perception::empty(&molecule);
    let represented_nitrogen = molecule
        .atom(AtomIndex::new(0))
        .expect("pyrrole nitrogen")
        .clone();

    valence_api::perceive_valence(
        &molecule,
        &mut perception,
        ValenceModel::RdkitLike,
        Default::default(),
    )
    .expect("pyrrole valence should succeed without aromaticity");

    let nitrogen = molecule.atom(AtomIndex::new(0)).expect("pyrrole nitrogen");
    assert_eq!(nitrogen.hydrogens, ImplicitHydrogens::Fixed(1));
    assert_eq!(nitrogen.hydrogens, represented_nitrogen.hydrogens);
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(AtomIndex::new(0))),
        Some(0)
    );
    assert!(perception.aromaticity().is_none());
    assert_eq!(represented_molecule_snapshot(&molecule), represented);

    rings_api::perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default())
        .expect("pyrrole ring perception");
    aromaticity_api::perceive_aromaticity(
        &molecule,
        &mut perception,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("pyrrole aromaticity perception");

    assert_eq!(represented_molecule_snapshot(&molecule), represented);
    assert_eq!(
        molecule
            .atom_ids()
            .filter(|atom| perception
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(*atom))
                == Some(true))
            .count(),
        5
    );
    let total_hydrogens = molecule
        .atoms()
        .map(|(atom_id, atom)| {
            usize::from(atom.hydrogens.represented_count())
                + usize::from(
                    perception
                        .valence()
                        .and_then(|valence| valence.inferred_hydrogen_count(atom_id))
                        .expect("complete valence assignment"),
                )
        })
        .sum::<usize>();
    assert_eq!(total_hydrogens, 5);

    let written = smiles_api::write(
        Perceived::new(&molecule, &perception).expect("perception fits"),
        smiles_api::SmilesWriteOptions::default(),
    )
    .map(|(text, _)| text)
    .expect("perceived pyrrole should write");
    assert!(written.contains("[nH]"), "{written}");
}

#[test]
fn valence_ignores_preinstalled_semantic_aromaticity() {
    let mut without_aromaticity = read_smiles("c1ccccc1").expect("benzene should parse");
    without_aromaticity
        .canonicalize_fixture()
        .expect("benzene should normalize");
    let with_aromaticity = without_aromaticity.clone();
    let mut without_perception = Perception::empty(&without_aromaticity);
    let aromatic_atoms = with_aromaticity.atom_ids().collect::<Vec<_>>();
    let aromatic_bonds = with_aromaticity.bond_ids().collect::<Vec<_>>();
    let mut with_perception = Perception {
        aromaticity: Some(crate::molecule::AromaticityPerception {
            model: AromaticityModel::RdkitLike,
            revision: AromaticityModel::RdkitLike.revision(),
            atoms: aromatic_atoms.into_iter().collect(),
            bonds: aromatic_bonds.into_iter().collect(),
        }),
        ..Perception::empty(&with_aromaticity)
    };

    valence_api::perceive_valence(
        &without_aromaticity,
        &mut without_perception,
        ValenceModel::RdkitLike,
        Default::default(),
    )
    .expect("valence without aromaticity");
    valence_api::perceive_valence(
        &with_aromaticity,
        &mut with_perception,
        ValenceModel::RdkitLike,
        Default::default(),
    )
    .expect("valence with preinstalled aromaticity");

    let without = without_aromaticity
        .atom_ids()
        .map(|atom| {
            without_perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom))
        })
        .collect::<Vec<_>>();
    let with = with_aromaticity
        .atom_ids()
        .map(|atom| {
            with_perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom))
        })
        .collect::<Vec<_>>();
    assert_eq!(with, without);
    assert_eq!(with, vec![Some(1); 6]);
}

#[test]
fn fused_aromatic_valence_comes_from_localized_bond_orders() {
    let mut molecule = read_smiles("c1ccc2ccccc2c1").expect("naphthalene should parse");
    molecule
        .canonicalize_fixture()
        .expect("naphthalene should normalize");
    let mut perception = Perception::empty(&molecule);

    valence_api::perceive_valence(
        &molecule,
        &mut perception,
        ValenceModel::RdkitLike,
        Default::default(),
    )
    .expect("naphthalene valence should run first");

    let mut peripheral = 0;
    let mut fused = 0;
    for atom_id in molecule.atom_ids() {
        let degree = molecule
            .incident_bonds(atom_id)
            .expect("live atom")
            .filter(|(_, bond)| !matches!(bond.order, BondOrder::Zero | BondOrder::Dative))
            .count();
        let implicit = perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(atom_id))
            .expect("complete valence assignment");
        match degree {
            2 => {
                peripheral += 1;
                assert_eq!(implicit, 1);
            }
            3 => {
                fused += 1;
                assert_eq!(implicit, 0);
            }
            _ => panic!("unexpected naphthalene atom degree {degree}"),
        }
    }
    assert_eq!((peripheral, fused), (8, 2));

    rings_api::perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default())
        .expect("naphthalene rings");
    aromaticity_api::perceive_aromaticity(
        &molecule,
        &mut perception,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("naphthalene aromaticity");
    assert_eq!(
        molecule
            .atom_ids()
            .filter(|atom| perception
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(*atom))
                == Some(true))
            .count(),
        10
    );
}

#[test]
fn explicit_valence_counts_localized_bonds_and_no_dative_ones() {
    let molecule = crate::smiles::to_topology("C[CH2]O").unwrap();
    assert_eq!(
        super::explicit_valence(molecule.graph(), AtomIndex::new(0)),
        1
    );
    assert_eq!(
        super::explicit_valence(molecule.graph(), AtomIndex::new(1)),
        2
    );
    assert_eq!(
        super::explicit_valence(molecule.graph(), AtomIndex::new(2)),
        1
    );
    let mut editor = TopologyEditor::new();
    let mut nitrogen = Atom::new(Element::from_symbol("N").unwrap());
    nitrogen.hydrogens = ImplicitHydrogens::Fixed(3);
    let left = editor.add_atom(nitrogen).unwrap();
    let right = editor
        .add_atom(Atom::new(Element::from_symbol("Cu").unwrap()))
        .unwrap();
    editor.add_bond(left, right, BondOrder::Dative).unwrap();
    let molecule = editor.finish().unwrap().0;
    assert_eq!(
        super::explicit_valence(molecule.graph(), AtomIndex::new(0)),
        0
    );
    assert_eq!(
        super::explicit_valence(molecule.graph(), AtomIndex::new(1)),
        0
    );
}
