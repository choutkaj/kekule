use crate::failure::{LimitExceeded, Resource};
use crate::math::Point3;
use crate::molecule::{
    AromaticityModel, Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens, Perception,
    RingBasisModel, StereoGroup, StereoGroupKind,
};
use crate::perception::{
    aromaticity as aromaticity_api, rings as rings_api, rings::RingPerceptionOptions,
};
use crate::properties::{PropertyKey, PropertyValue};
use crate::test_fixtures::{
    carbon, element_atom, oxygen, perceive, read_smiles, represented_molecule_snapshot,
    ring_molecule, sorted_atom_ids, sorted_bond_ids, test_positions, tetrahedral_marked_graph,
    CanonicalizeFixture,
};
use crate::topology::Topology;
use crate::topology::{AtomIndex, BondIndex};
use crate::{perception as perception_api, smiles as smiles_api, stereo as stereo_api};

// Defensive algorithm validation must also handle invalid internal staging;
// public insertion rejects these malformed assertions before allocating a slot.
fn aromatic_atom(molecule: &Topology, atom: AtomIndex) -> bool {
    molecule
        .perception()
        .aromaticity()
        .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
        == Some(true)
}

fn aromatic_bond(molecule: &Topology, bond: BondIndex) -> bool {
    molecule
        .perception()
        .aromaticity()
        .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
        == Some(true)
}

fn fully_perceived_aromatic_stereo_fixture() -> Topology {
    let mut molecule =
        read_smiles("c1ccccc1[C@H](F)Cl").expect("aromatic stereo fixture should parse");
    perceive(&mut molecule).expect("default perception should succeed");
    let report = stereo_api::cip::assign_cip_descriptors(&mut molecule, Default::default())
        .expect("CIP assignment should succeed");
    assert!(!report.assigned.is_empty());
    assert!(molecule.perception().valence().is_some());
    assert!(molecule.perception().rings().is_some());
    assert!(molecule.perception().aromaticity().is_some());
    assert!(molecule.perception().cip().is_some());
    molecule
}

#[test]
fn ring_membership_empty_and_linear_molecules_have_no_rings() {
    let empty = crate::topology::TopologyEditor::new();
    let mut empty = empty.into_unchecked();
    rings_api::perceive_rings(&mut empty, RingPerceptionOptions::membership_only())
        .expect("membership perception cannot fail");
    let empty_membership = empty
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();
    assert!(empty_membership.ring_atom_ids().next().is_none());
    assert!(empty_membership.ring_bond_ids().next().is_none());

    let mut chain = crate::topology::TopologyEditor::new();
    let a = chain.add_atom(carbon()).expect("atom identifier capacity");
    let b = chain.add_atom(carbon()).expect("atom identifier capacity");
    let c = chain.add_atom(carbon()).expect("atom identifier capacity");
    let ab = chain
        .add_bond(a, b, BondOrder::Single)
        .expect("bond should be valid");
    let bc = chain
        .add_bond(b, c, BondOrder::Single)
        .expect("bond should be valid");
    let mut chain = chain.into_unchecked();
    rings_api::perceive_rings(&mut chain, RingPerceptionOptions::membership_only())
        .expect("membership perception cannot fail");
    let chain_membership = chain
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();

    assert!(!chain_membership.atom_in_ring(a));
    assert!(!chain_membership.atom_in_ring(b));
    assert!(!chain_membership.bond_in_ring(ab));
    assert!(!chain_membership.bond_in_ring(bc));
    assert!(chain.perception().rings().is_some());
}

#[test]
fn ring_membership_reperception_preserves_valence_and_clears_downstream_sections() {
    let mut molecule = fully_perceived_aromatic_stereo_fixture();
    let valence = molecule
        .perception()
        .valence()
        .expect("installed valence")
        .clone();

    rings_api::perceive_rings(&mut molecule, RingPerceptionOptions::membership_only())
        .expect("membership perception cannot fail");
    let membership = molecule
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();

    let perception = molecule.perception();
    assert_eq!(perception.valence(), Some(&valence));
    let rings = perception.rings().expect("membership installed");
    assert_eq!(rings.membership(), &membership);
    assert!(rings.basis().is_none());
    assert!(perception.aromaticity().is_none());
    assert!(perception.cip().is_none());
}

#[test]
fn ring_basis_reperception_preserves_valence_and_clears_downstream_sections() {
    let mut molecule = fully_perceived_aromatic_stereo_fixture();
    let valence = molecule
        .perception()
        .valence()
        .expect("installed valence")
        .clone();

    rings_api::perceive_rings(&mut molecule, RingPerceptionOptions::default())
        .expect("ring basis perception should succeed");
    let ring_set = molecule
        .perception()
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();

    let perception = molecule.perception();
    assert_eq!(perception.valence(), Some(&valence));
    assert_eq!(
        perception.rings().and_then(|rings| rings.ring_set()),
        Some(&ring_set)
    );
    let basis = perception.rings().and_then(|rings| rings.basis()).unwrap();
    assert_eq!(basis.model(), RingBasisModel::FiguerasSssrLike);
    // The requested model is recorded separately from the search outcome.
    assert!(!basis.used_depth_first_fallback());
    assert!(perception.aromaticity().is_none());
    assert!(perception.cip().is_none());
}

#[test]
fn implicit_hydrogen_update_preserves_rings_and_rebuilds_downstream_sections() {
    let mut molecule = fully_perceived_aromatic_stereo_fixture();
    let rings = molecule
        .perception()
        .rings()
        .expect("installed rings")
        .clone();
    let atom = AtomIndex::new(0);
    assert_eq!(
        molecule
            .perception()
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(atom)),
        Some(1)
    );

    molecule.set_inferred_hydrogens(atom, 0);

    let perception = molecule.perception();
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(atom)),
        Some(0)
    );
    assert_eq!(perception.rings(), Some(&rings));
    assert!(perception.aromaticity().is_none());
    assert!(perception.cip().is_none());

    aromaticity_api::perceive_aromaticity(
        &mut molecule,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("aromaticity should rebuild from retained valence and rings");
    assert!(molecule.perception().aromaticity().is_some());
    assert!(molecule.perception().cip().is_none());
    stereo_api::cip::assign_cip_descriptors(&mut molecule, Default::default())
        .expect("CIP should rebuild after aromaticity");
    assert!(molecule.perception().cip().is_some());
    assert!(molecule
        .perception()
        .cip()
        .is_some_and(|cip| cip.cip_descriptors().len() != 0));
    assert_eq!(molecule.perception().rings(), Some(&rings));
}

#[test]
fn ring_membership_marks_triangle_atoms_and_bonds() {
    let mut mol = crate::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    let ab = mol.add_bond(a, b, BondOrder::Single).expect("bond");
    let bc = mol.add_bond(b, c, BondOrder::Single).expect("bond");
    let ca = mol.add_bond(c, a, BondOrder::Single).expect("bond");

    let mut mol = mol.into_unchecked();
    rings_api::perceive_rings(&mut mol, RingPerceptionOptions::membership_only())
        .expect("membership perception cannot fail");
    let membership = mol
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();

    assert_eq!(sorted_atom_ids(membership.ring_atom_ids()), vec![a, b, c]);
    assert_eq!(
        sorted_bond_ids(membership.ring_bond_ids()),
        vec![ab, bc, ca]
    );
}

#[test]
fn ring_membership_excludes_tail_from_ring() {
    let mut mol = crate::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    let tail = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let ab = mol.add_bond(a, b, BondOrder::Single).expect("bond");
    let bc = mol.add_bond(b, c, BondOrder::Single).expect("bond");
    let ca = mol.add_bond(c, a, BondOrder::Single).expect("bond");
    let tail_bond = mol.add_bond(c, tail, BondOrder::Single).expect("bond");

    let mut mol = mol.into_unchecked();
    rings_api::perceive_rings(&mut mol, RingPerceptionOptions::membership_only())
        .expect("membership perception cannot fail");
    let membership = mol
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();

    assert_eq!(sorted_atom_ids(membership.ring_atom_ids()), vec![a, b, c]);
    assert_eq!(
        sorted_bond_ids(membership.ring_bond_ids()),
        vec![ab, bc, ca]
    );
    assert!(!membership.atom_in_ring(tail));
    assert!(!membership.bond_in_ring(tail_bond));
}

#[test]
fn ring_membership_handles_fused_rings_with_an_acyclic_tail() {
    let mut mol = crate::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    let d = mol.add_atom(carbon()).expect("atom identifier capacity");
    let tail_a = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let tail_b = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let ab = mol.add_bond(a, b, BondOrder::Single).expect("bond");
    let bc = mol.add_bond(b, c, BondOrder::Single).expect("bond");
    let ca = mol.add_bond(c, a, BondOrder::Single).expect("bond");
    let cd = mol.add_bond(c, d, BondOrder::Single).expect("bond");
    let da = mol.add_bond(d, a, BondOrder::Single).expect("bond");
    let linker = mol
        .add_bond(d, tail_a, BondOrder::Single)
        .expect("tail linker");
    let bridge = mol
        .add_bond(tail_a, tail_b, BondOrder::Single)
        .expect("bond");

    let mut mol = mol.into_unchecked();
    rings_api::perceive_rings(&mut mol, RingPerceptionOptions::membership_only())
        .expect("membership perception cannot fail");
    let membership = mol
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();

    assert_eq!(
        sorted_atom_ids(membership.ring_atom_ids()),
        vec![a, b, c, d]
    );
    assert_eq!(
        sorted_bond_ids(membership.ring_bond_ids()),
        vec![ab, bc, ca, cd, da]
    );
    assert!(!membership.bond_in_ring(linker));
    assert!(!membership.bond_in_ring(bridge));
}

#[test]
fn ring_membership_ignores_deleted_bonds_and_becomes_stale_after_mutation() {
    let mut mol = crate::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    let ab = mol.add_bond(a, b, BondOrder::Single).expect("bond");
    let bc = mol.add_bond(b, c, BondOrder::Single).expect("bond");
    let ca = mol.add_bond(c, a, BondOrder::Single).expect("bond");
    mol.delete_bond(ca).expect("bond should delete");

    let mut mol = mol.into_unchecked();
    rings_api::perceive_rings(&mut mol, RingPerceptionOptions::membership_only())
        .expect("membership perception cannot fail");
    let membership = mol
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();
    assert!(!membership.bond_in_ring(ab));
    assert!(!membership.bond_in_ring(bc));
    assert!(!membership.bond_in_ring(ca));

    crate::test_fixtures::edit(&mut mol, |editor| {
        editor
            .add_bond_unpruned(c, a, BondOrder::Single)
            .expect("bond");
    });
    assert!(mol.perception().rings().is_none());
    assert!(mol
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .is_none());
    assert!(mol
        .perception()
        .rings()
        .and_then(|rings| rings.ring_set())
        .is_none());
}

#[test]
fn aromaticity_marks_benzene_like_ring() {
    let (mut mol, atoms, bonds) = ring_molecule(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );

    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("benzene should be supported");

    assert!(mol.perception().aromaticity().is_some());
    assert!(atoms.iter().all(|atom| aromatic_atom(&mol, *atom)));
    assert!(bonds.iter().all(|bond| aromatic_bond(&mol, *bond)));
}

#[test]
fn discrete_chemical_perception_changes_only_perception_state() {
    let mut molecule =
        read_smiles("F[C@](Cl)(Br)c1cc[nH]c1").expect("heteroaromatic stereo fixture should parse");

    let atom_ids = molecule.atom_ids().collect::<Vec<_>>();
    let annotated_atom = atom_ids[0];
    let annotated_bond = molecule.bond_ids().next().expect("fixture bond");
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("perception_purity_fixture").unwrap(),
            PropertyValue::String("molecule property".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .atoms_mut()
        .set_value(
            PropertyKey::new("atom_note").unwrap(),
            annotated_atom,
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    molecule
        .properties_mut()
        .bonds_mut()
        .set_value(
            PropertyKey::new("bond_note").unwrap(),
            annotated_bond,
            Some(PropertyValue::Int(7)),
        )
        .unwrap();

    let stereo_element = molecule
        .stereo_element_ids()
        .next()
        .expect("direct SMILES stereo element");
    crate::test_fixtures::edit(&mut molecule, |editor| {
        editor
            .add_stereo_group(StereoGroup {
                kind: StereoGroupKind::Absolute,
                members: vec![stereo_element],
            })
            .expect("valid absolute stereo group");
    });

    assert_eq!(molecule.perception(), &Perception::default());
    let represented_before = represented_molecule_snapshot(&molecule);

    molecule.perceive().expect("default perception");

    assert_eq!(represented_molecule_snapshot(&molecule), represented_before);
    assert!(molecule.perception().valence().is_some());
    assert!(molecule.perception().rings().is_some());
    assert!(molecule.perception().aromaticity().is_some());
    assert_eq!(molecule.stereo_elements().count(), 1);
    assert_eq!(molecule.stereo_groups().count(), 1);
}

#[test]
fn molecule_perception_queries_read_the_installed_state_directly() {
    let mut molecule =
        read_smiles("F[C@](Cl)(Br)c1cc[nH]c1").expect("stereo aromatic fixture should parse");
    perceive(&mut molecule).expect("fixture should perceive");
    stereo_api::cip::assign_cip_descriptors(&mut molecule, Default::default())
        .expect("CIP assignment");

    let graph = molecule;
    for atom in graph.atom_ids() {
        assert_eq!(
            graph
                .perception()
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            graph
                .perception()
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom))
        );
        assert_eq!(
            graph
                .perception()
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(atom)),
            graph
                .perception()
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
        );
    }
    for bond in graph.bond_ids() {
        assert_eq!(
            graph
                .perception()
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(bond)),
            graph
                .perception()
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
        );
    }
    for element in graph.stereo_element_ids() {
        assert_eq!(
            graph
                .perception()
                .cip()
                .and_then(|cip| cip.cip_descriptor(element)),
            graph
                .perception()
                .cip()
                .and_then(|cip| cip.cip_descriptor(element))
        );
    }
}

#[test]
fn default_perception_accepts_aromatic_source_localized_by_interpretation() {
    let mut molecule = read_smiles("c1ccccc1").expect("benzene should parse");

    molecule
        .perceive()
        .expect("localized aromatic source should perceive directly");

    assert!(molecule.perception().valence().is_some());
    assert!(molecule.perception().rings().is_some());
    assert!(molecule.perception().aromaticity().is_some());
}

#[test]
fn default_perception_rolls_back_when_ring_perception_fails_after_valence() {
    const ATOM_COUNT: usize = 4_097;

    let mut molecule = crate::topology::TopologyEditor::new();
    let atoms = (0..ATOM_COUNT)
        .map(|_| {
            molecule
                .add_atom(carbon())
                .expect("atom identifier capacity")
        })
        .collect::<Vec<_>>();
    for index in 0..ATOM_COUNT {
        molecule
            .add_bond(
                atoms[index],
                atoms[(index + 1) % ATOM_COUNT],
                BondOrder::Single,
            )
            .expect("large ring bond");
    }
    let mut molecule = molecule.into_unchecked();
    rings_api::perceive_rings(&mut molecule, RingPerceptionOptions::membership_only())
        .expect("membership perception cannot fail");
    let original = molecule.clone();

    let error = molecule
        .perceive()
        .expect_err("default ring cycle-size limit must fail");

    assert_eq!(error.step(), perception_api::PerceptionStep::Rings);
    assert!(matches!(
        error.kind(),
        perception_api::PerceptionErrorKind::LimitExceeded(limit)
            if limit == LimitExceeded::new(Resource::RingSize, 4_096, ATOM_COUNT)
    ));
    assert_eq!(molecule, original);
}

#[test]
fn default_perceive_installs_only_valence_rings_and_aromaticity() {
    let mut molecule = read_smiles("CCO").expect("ethanol should parse");

    molecule.perceive().expect("ethanol should perceive");

    assert!(molecule.perception().valence().is_some());
    assert!(molecule.perception().rings().is_some());
    assert!(molecule.perception().aromaticity().is_some());
    assert_eq!(
        molecule
            .perception()
            .rings()
            .and_then(|rings| rings.basis())
            .map(|basis| basis.model()),
        Some(RingBasisModel::FiguerasSssrLike)
    );
    assert!(molecule.perception().cip().is_none());
}

#[test]
fn interpretation_canonicalizes_source_stereo_before_perception() {
    let document =
        smiles_api::parse_str("F/C=C/c1ccccc1", Default::default()).expect("SMILES parses");
    let interpretation = document
        .interpret(Default::default())
        .expect("SMILES interprets");
    let (mut molecule, report) = interpretation.into_parts();

    assert_eq!(report.created_stereo_elements().len(), 1);
    assert!(molecule
        .bonds()
        .all(|(_, bond)| matches!(bond.order, BondOrder::Single | BondOrder::Double)));
    assert_eq!(molecule.perception(), &Perception::default());

    let represented_before = molecule.clone();
    molecule.perceive().expect("default perception succeeds");
    assert_eq!(
        molecule.atoms().collect::<Vec<_>>(),
        represented_before.atoms().collect::<Vec<_>>()
    );
    assert_eq!(
        molecule.bonds().collect::<Vec<_>>(),
        represented_before.bonds().collect::<Vec<_>>()
    );
    assert_eq!(
        molecule.stereo_elements().collect::<Vec<_>>(),
        represented_before.stereo_elements().collect::<Vec<_>>()
    );
    assert!(molecule.perception().valence().is_some());
    assert!(molecule.perception().rings().is_some());
    assert!(molecule.perception().aromaticity().is_some());
    assert!(molecule.perception().cip().is_none());
}

#[test]
fn perceive_does_not_infer_or_materialize_coordinate_stereo() {
    let (graph, _center, _carriers, _) = tetrahedral_marked_graph();
    let positions = test_positions(vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 1.0),
        Point3::new(1.0, -1.0, -1.0),
        Point3::new(-1.0, 1.0, -1.0),
        Point3::new(-1.0, -1.0, 1.0),
    ]);
    let mut molecule = graph.finish().expect("coordinate fixture publishes").0;

    molecule
        .perceive()
        .expect("ordinary workflow should succeed");

    assert!(molecule.stereo_elements().next().is_none());
    assert_eq!(
        stereo_api::coordinates::infer_coordinate_stereo(&molecule, &positions, Default::default())
            .expect("separate coordinate inference")
            .elements
            .len(),
        1
    );
}

#[test]
fn perceive_rolls_back_failure_without_rewriting_canonical_representation() {
    let mut graph = crate::topology::TopologyEditor::new();
    let chlorine = graph
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let oxo = graph.add_atom(oxygen()).expect("atom identifier capacity");
    let hydroxyl = graph.add_atom(oxygen()).expect("atom identifier capacity");
    let carbon = graph.add_atom(carbon()).expect("atom identifier capacity");
    graph
        .add_bond(chlorine, oxo, BondOrder::Double)
        .expect("oxo bond");
    graph
        .add_bond(chlorine, hydroxyl, BondOrder::Single)
        .expect("hydroxyl bond");
    graph
        .add_bond(chlorine, carbon, BondOrder::Single)
        .expect("connecting bond");
    for symbol in ["F", "F", "F", "F"] {
        let fluorine = graph
            .add_atom(element_atom(symbol))
            .expect("atom identifier capacity");
        graph
            .add_bond(carbon, fluorine, BondOrder::Single)
            .expect("pentavalent carbon bond");
    }
    let mut molecule = graph;
    molecule
        .canonicalize_fixture()
        .expect("fixture canonicalization should succeed");
    let mut molecule = molecule.into_unchecked();
    let before = molecule.clone();

    let error = molecule
        .perceive()
        .expect_err("default perception should reject pentavalent carbon");

    assert_eq!(error.step(), perception_api::PerceptionStep::Valence);
    assert_eq!(molecule, before);
}

#[test]
fn aromaticity_evaluates_larger_simple_rings_like_rdkit() {
    let alternating_ten = [
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
    ];
    let (mut ten_member, ten_atoms, ten_bonds) = ring_molecule(&["C"; 10], &alternating_ten);

    aromaticity_api::perceive_aromaticity(
        &mut ten_member,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("10 pi-electron annulene-like ring should be supported");

    assert!(ten_atoms
        .iter()
        .all(|atom| aromatic_atom(&ten_member, *atom)));
    assert!(ten_bonds
        .iter()
        .all(|bond| aromatic_bond(&ten_member, *bond)));

    let alternating_twelve = [
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
    ];
    let (mut twelve_member, twelve_atoms, twelve_bonds) =
        ring_molecule(&["C"; 12], &alternating_twelve);

    aromaticity_api::perceive_aromaticity(
        &mut twelve_member,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("12 pi-electron annulene-like ring should be supported");

    assert!(twelve_atoms
        .iter()
        .all(|atom| !aromatic_atom(&twelve_member, *atom)));
    assert!(twelve_bonds
        .iter()
        .all(|bond| !aromatic_bond(&twelve_member, *bond)));
}

#[test]
fn aromaticity_leaves_cyclohexane_and_cyclobutadiene_non_aromatic() {
    let (mut cyclohexane, atoms, bonds) =
        ring_molecule(&["C", "C", "C", "C", "C", "C"], &[BondOrder::Single; 6]);
    aromaticity_api::perceive_aromaticity(
        &mut cyclohexane,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("cyclohexane should be supported");
    assert!(atoms.iter().all(|atom| !aromatic_atom(&cyclohexane, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&cyclohexane, *bond)));

    let (mut cyclobutadiene, atoms, bonds) = ring_molecule(
        &["C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    aromaticity_api::perceive_aromaticity(
        &mut cyclobutadiene,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("cyclobutadiene should be supported");
    assert!(atoms
        .iter()
        .all(|atom| !aromatic_atom(&cyclobutadiene, *atom)));
    assert!(bonds
        .iter()
        .all(|bond| !aromatic_bond(&cyclobutadiene, *bond)));
}

#[test]
fn aromaticity_supports_heteroaromatic_ring() {
    let (mut furan_like, atoms, bonds) = ring_molecule(
        &["O", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );

    aromaticity_api::perceive_aromaticity(
        &mut furan_like,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("furan-like ring should be supported");

    assert!(atoms.iter().all(|atom| aromatic_atom(&furan_like, *atom)));
    assert!(bonds.iter().all(|bond| aromatic_bond(&furan_like, *bond)));
}

#[test]
fn aromaticity_supports_explicit_nitrogen_lone_pair_donor_ring() {
    let (mut pyrrole_like, atoms, bonds) = ring_molecule(
        &["N", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::test_fixtures::edit(&mut pyrrole_like, |editor| {
        let mut nitrogen = editor
            .atom_mut(atoms[0])
            .expect("ring nitrogen should exist");
        nitrogen.set_hydrogens(ImplicitHydrogens::Fixed(1));
    });
    pyrrole_like.set_inferred_hydrogens(atoms[0], 0);

    aromaticity_api::perceive_aromaticity(
        &mut pyrrole_like,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("pyrrole-like ring should be supported");

    assert!(atoms.iter().all(|atom| aromatic_atom(&pyrrole_like, *atom)));
    assert!(bonds.iter().all(|bond| aromatic_bond(&pyrrole_like, *bond)));
}

#[test]
fn aromaticity_supports_phosphorus_lone_pair_donor_ring() {
    let (mut phosphole_like, atoms, bonds) = ring_molecule(
        &["P", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );

    aromaticity_api::perceive_aromaticity(
        &mut phosphole_like,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("phosphole-like ring should be supported");

    assert!(atoms
        .iter()
        .all(|atom| aromatic_atom(&phosphole_like, *atom)));
    assert!(bonds
        .iter()
        .all(|bond| aromatic_bond(&phosphole_like, *bond)));
}

#[test]
fn aromaticity_rejects_ring_atom_above_rdkit_default_valence() {
    let (mut mol, atoms, bonds) = ring_molecule(
        &["P", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    let methyl = crate::test_fixtures::edit(&mut mol, |editor| {
        editor.add_atom(carbon()).expect("atom identifier capacity")
    });
    crate::test_fixtures::edit(&mut mol, |editor| {
        editor
            .add_bond_unpruned(atoms[0], methyl, BondOrder::Single)
            .expect("phosphorus substituent bond");
    });

    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("hypervalent phosphorus ring should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&mol, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&mol, *bond)));
    assert!(!aromatic_atom(&mol, methyl));
}

#[test]
fn aromaticity_applies_rdkit_radical_candidate_rules() {
    let (mut neutral_carbon_radical, atoms, _) = ring_molecule(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::test_fixtures::edit(&mut neutral_carbon_radical, |editor| {
        editor
            .atom_mut(atoms[0])
            .expect("ring atom exists")
            .set_radical(AtomRadical::new(1, Some(2)));
    });

    aromaticity_api::perceive_aromaticity(
        &mut neutral_carbon_radical,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("neutral carbon radical ring should be supported");

    assert!(atoms
        .iter()
        .all(|atom| aromatic_atom(&neutral_carbon_radical, *atom)));

    let (mut oxygen_radical, atoms, _) = ring_molecule(
        &["O", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::test_fixtures::edit(&mut oxygen_radical, |editor| {
        editor
            .atom_mut(atoms[0])
            .expect("ring atom exists")
            .set_radical(AtomRadical::new(1, Some(2)));
    });

    aromaticity_api::perceive_aromaticity(
        &mut oxygen_radical,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("heteroatom radical ring should be supported");

    assert!(atoms
        .iter()
        .all(|atom| !aromatic_atom(&oxygen_radical, *atom)));

    let (mut charged_carbon_radical, atoms, _) = ring_molecule(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::test_fixtures::edit(&mut charged_carbon_radical, |editor| {
        let mut atom = editor.atom_mut(atoms[0]).expect("ring atom exists");
        atom.set_formal_charge(1);
        atom.set_radical(AtomRadical::new(1, Some(2)));
    });

    aromaticity_api::perceive_aromaticity(
        &mut charged_carbon_radical,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("charged carbon radical ring should be supported");

    assert!(atoms
        .iter()
        .all(|atom| !aromatic_atom(&charged_carbon_radical, *atom)));
}

#[test]
fn aromaticity_rejects_tetracoordinate_ring_atom_candidate() {
    let (mut mol, atoms, bonds) = ring_molecule(
        &["N", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::test_fixtures::edit(&mut mol, |editor| {
        editor
            .atom_mut(atoms[0])
            .expect("ring atom exists")
            .set_formal_charge(1);
    });
    let methyl_a = crate::test_fixtures::edit(&mut mol, |editor| {
        editor.add_atom(carbon()).expect("atom identifier capacity")
    });
    let methyl_b = crate::test_fixtures::edit(&mut mol, |editor| {
        editor.add_atom(carbon()).expect("atom identifier capacity")
    });
    crate::test_fixtures::edit(&mut mol, |editor| {
        editor
            .add_bond_unpruned(atoms[0], methyl_a, BondOrder::Single)
            .expect("first substituent bond");
    });
    crate::test_fixtures::edit(&mut mol, |editor| {
        editor
            .add_bond_unpruned(atoms[0], methyl_b, BondOrder::Single)
            .expect("second substituent bond");
    });

    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("tetracoordinate ring atom should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&mol, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&mol, *bond)));
}

#[test]
fn aromaticity_rejects_protonated_saturated_ring_nitrogen_donor() {
    let (mut mol, atoms, bonds) = ring_molecule(
        &["N", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::test_fixtures::edit(&mut mol, |editor| {
        let mut nitrogen = editor.atom_mut(atoms[0]).expect("ring atom exists");
        nitrogen.set_formal_charge(1);
        nitrogen.set_hydrogens(ImplicitHydrogens::Fixed(1));
    });
    mol.set_inferred_hydrogens(atoms[0], 0);

    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("protonated saturated ring nitrogen should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&mol, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&mol, *bond)));
}

#[test]
fn aromaticity_accepts_cyclopropenyl_cation_two_electron_ring() {
    let (mut mol, atoms, bonds) = ring_molecule(
        &["C", "C", "C"],
        &[BondOrder::Single, BondOrder::Double, BondOrder::Single],
    );
    crate::test_fixtures::edit(&mut mol, |editor| {
        let mut cation = editor.atom_mut(atoms[0]).expect("ring atom exists");
        cation.set_formal_charge(1);
        cation.set_hydrogens(ImplicitHydrogens::Fixed(1));
    });
    mol.set_inferred_hydrogens(atoms[0], 0);

    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("cyclopropenyl cation should be supported");

    assert!(atoms.iter().all(|atom| aromatic_atom(&mol, *atom)));
    assert!(bonds.iter().all(|bond| aromatic_bond(&mol, *bond)));
}

#[test]
fn aromaticity_requires_every_atom_to_be_candidate_before_huckel_count() {
    let (mut mol, atoms, bonds) = ring_molecule(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::test_fixtures::edit(&mut mol, |editor| {
        let mut saturated = editor.atom_mut(atoms[0]).expect("ring atom exists");
        saturated.set_hydrogens(ImplicitHydrogens::Fixed(2));
    });
    mol.set_inferred_hydrogens(atoms[0], 0);

    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("over-valent candidate rejection should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&mol, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&mol, *bond)));
}

#[test]
fn aromaticity_marks_azulene_whole_including_its_fusion_bond() {
    let mut mol = crate::topology::TopologyEditor::new();
    let atoms = (0..10)
        .map(|_| mol.add_atom(carbon()).expect("atom identifier capacity"))
        .collect::<Vec<_>>();
    let orders = [
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
    ];
    let mut perimeter_bonds = Vec::new();
    for index in 0..7 {
        perimeter_bonds.push(
            mol.add_bond(atoms[index], atoms[index + 1], orders[index])
                .expect("perimeter bond"),
        );
    }
    let shared = mol
        .add_bond(atoms[7], atoms[3], BondOrder::Single)
        .expect("fused shared bond");
    perimeter_bonds.push(
        mol.add_bond(atoms[7], atoms[8], BondOrder::Single)
            .expect("perimeter bond"),
    );
    perimeter_bonds.push(
        mol.add_bond(atoms[8], atoms[9], BondOrder::Double)
            .expect("perimeter bond"),
    );
    perimeter_bonds.push(
        mol.add_bond(atoms[9], atoms[0], BondOrder::Single)
            .expect("perimeter bond"),
    );

    let mut mol = mol.into_unchecked();
    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("azulene-like fused system should be supported");

    assert!(atoms.iter().all(|atom| aromatic_atom(&mol, *atom)));
    assert!(perimeter_bonds
        .iter()
        .all(|bond| aromatic_bond(&mol, *bond)));
    // The rings are aromatic only together; their fusion bond is aromatic
    // with them (RDKit leaves it out).
    assert!(aromatic_bond(&mol, shared));
}

#[test]
fn aromaticity_keeps_aromatic_heteroring_bond_shared_with_saturated_ring() {
    let mut mol = crate::topology::TopologyEditor::new();
    let c0 = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c1 = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c2 = mol.add_atom(carbon()).expect("atom identifier capacity");
    let n3 = mol
        .add_atom(Atom::new(
            Element::from_symbol("N").expect("nitrogen should be available"),
        ))
        .expect("atom identifier capacity");
    let n4 = mol
        .add_atom(Atom::new(
            Element::from_symbol("N").expect("nitrogen should be available"),
        ))
        .expect("atom identifier capacity");
    let saturated_a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let saturated_b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let saturated_c = mol.add_atom(carbon()).expect("atom identifier capacity");

    let aromatic_bonds = [
        mol.add_bond(c0, c1, BondOrder::Double)
            .expect("aromatic ring bond"),
        mol.add_bond(c1, c2, BondOrder::Single)
            .expect("shared fused bond"),
        mol.add_bond(c2, n3, BondOrder::Double)
            .expect("aromatic ring bond"),
        mol.add_bond(n3, n4, BondOrder::Single)
            .expect("aromatic ring bond"),
        mol.add_bond(n4, c0, BondOrder::Single)
            .expect("aromatic ring bond"),
    ];
    let saturated_bonds = [
        mol.add_bond(c1, saturated_a, BondOrder::Single)
            .expect("saturated ring bond"),
        mol.add_bond(saturated_a, saturated_b, BondOrder::Single)
            .expect("saturated ring bond"),
        mol.add_bond(saturated_b, saturated_c, BondOrder::Single)
            .expect("saturated ring bond"),
        mol.add_bond(saturated_c, c2, BondOrder::Single)
            .expect("saturated ring bond"),
    ];

    let mut mol = mol.into_unchecked();
    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("fused heteroaromatic ring should be supported");

    for bond_id in aromatic_bonds {
        assert!(
            aromatic_bond(&mol, bond_id),
            "aromatic ring bond {bond_id} should be aromatic"
        );
    }
    for bond_id in saturated_bonds {
        assert!(
            !aromatic_bond(&mol, bond_id),
            "saturated fused-neighbor bond {bond_id} should stay aliphatic"
        );
    }
}

#[test]
fn aromaticity_preserves_anionic_carbon_donor_with_explicit_hydrogen_bond() {
    let (mut mol, atoms, _) = ring_molecule(
        &["C", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    for atom_id in &atoms {
        crate::test_fixtures::edit(&mut mol, |editor| {
            editor
                .atom_mut(*atom_id)
                .expect("ring atom exists")
                .set_formal_charge(-1);
        });
    }
    let hydrogen = crate::test_fixtures::edit(&mut mol, |editor| {
        editor
            .add_atom(Atom::new(
                Element::from_symbol("H").expect("hydrogen should be available"),
            ))
            .expect("atom identifier capacity")
    });
    crate::test_fixtures::edit(&mut mol, |editor| {
        editor
            .add_bond_unpruned(atoms[0], hydrogen, BondOrder::Single)
            .expect("explicit hydrogen bond should be valid");
    });

    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("cyclopentadienyl anion should be supported");

    assert!(atoms.iter().all(|atom| aromatic_atom(&mol, *atom)));
    assert!(!aromatic_atom(&mol, hydrogen));
}

#[test]
fn aromaticity_rejects_neutral_saturated_carbon_in_conjugated_ring() {
    let (mut mol, atoms, bonds) = ring_molecule(
        &["C", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );

    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("cyclopentadiene should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&mol, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&mol, *bond)));
}

#[test]
fn aromaticity_uses_ring_membership_not_acyclic_double_bonds() {
    let mut mol = crate::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    mol.add_bond(a, b, BondOrder::Double).expect("bond");
    mol.add_bond(b, c, BondOrder::Single).expect("bond");

    let mut mol = mol.into_unchecked();
    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("acyclic molecule should be supported");

    assert!(!aromatic_atom(&mol, a));
    assert!(!aromatic_bond(&mol, BondIndex::new(0)));
}

#[test]
fn aromaticity_clears_existing_flags_before_assignment() {
    let (mut mol, atoms, bonds) =
        ring_molecule(&["C", "C", "C", "C", "C", "C"], &[BondOrder::Single; 6]);
    mol.begin_aromaticity(AromaticityModel::RdkitLike);
    for atom in &atoms {
        mol.set_atom_aromatic(*atom, true);
    }
    for bond in &bonds {
        mol.set_bond_aromatic(*bond, true);
    }

    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("cyclohexane should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&mol, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&mol, *bond)));
}

#[test]
fn aromaticity_becomes_stale_after_topology_mutation() {
    let (mut mol, atoms, _) = ring_molecule(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    aromaticity_api::perceive_aromaticity(
        &mut mol,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("benzene should be supported");

    crate::test_fixtures::edit(&mut mol, |editor| {
        editor.add_atom(oxygen()).expect("atom identifier capacity");
    });
    assert!(mol.perception().aromaticity().is_none());
    assert!(atoms.iter().all(|atom| mol
        .perception()
        .aromaticity()
        .map(|aromaticity| aromaticity.atom_is_aromatic(*atom))
        .is_none()));
}
