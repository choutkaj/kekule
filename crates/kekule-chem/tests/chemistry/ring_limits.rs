//! Work limits of ring perception.

use crate::support::CanonicalizeFixture;
use kekule_chem::perception::aromaticity::AromaticityOptions;
use kekule_chem::perception::rings::RingPerceptionOptions;
use kekule_chem::perception::{
    aromaticity as aromaticity_api, rings as rings_api, valence as valence_api, Perception,
};

use crate::support::carbon;
use crate::support::read_smiles;
use kekule_chem::diagnostics::ChemistryErrorKind;
use kekule_chem::smiles as smiles_api;
use kekule_core::diagnostics::Resource;
use kekule_core::molecule::BondOrder;

#[test]
fn standalone_aromaticity_reuses_an_installed_ring_set() {
    let molecule = read_smiles("C1=CC=CC=C1").expect("benzene should parse");
    let mut perception = Perception::empty(&molecule);
    valence_api::perceive_valence(&molecule, &mut perception, &Default::default())
        .expect("valence perception");
    let ring_options = RingPerceptionOptions::for_molecule(&molecule);
    rings_api::perceive_rings(&molecule, &mut perception, &ring_options)
        .expect("ring perception should succeed");
    let installed = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();

    aromaticity_api::perceive_aromaticity(
        &molecule,
        &mut perception,
        &AromaticityOptions {
            ring_options: RingPerceptionOptions {
                max_atoms: 0,
                ..RingPerceptionOptions::default()
            },
            ..AromaticityOptions::default()
        },
    )
    .expect("installed rings should bypass the impossible ring limit");

    assert_eq!(
        perception.rings().and_then(|rings| rings.ring_set()),
        Some(&installed)
    );
    assert!(perception.aromaticity().is_some());
}

#[test]
fn standalone_aromaticity_computes_a_missing_ring_set() {
    let baseline = read_smiles("C1=CC=CC=C1").expect("benzene should parse");
    let mut baseline_perception = Perception::empty(&baseline);
    valence_api::perceive_valence(&baseline, &mut baseline_perception, &Default::default())
        .expect("valence perception");

    for membership_only in [false, true] {
        let molecule = baseline.clone();
        let mut molecule_perception = baseline_perception.clone();
        if membership_only {
            rings_api::perceive_rings(
                &molecule,
                &mut molecule_perception,
                &RingPerceptionOptions::membership_only(),
            )
            .expect("membership perception cannot fail");
            assert!(molecule_perception
                .rings()
                .map(|rings| rings.membership())
                .is_some());
            assert!(molecule_perception
                .rings()
                .and_then(|rings| rings.ring_set())
                .is_none());
        }

        aromaticity_api::perceive_aromaticity(
            &molecule,
            &mut molecule_perception,
            &AromaticityOptions::default(),
        )
        .expect("aromaticity should compute a missing ring basis");

        assert_eq!(
            molecule_perception
                .rings()
                .and_then(|rings| rings.ring_set())
                .expect("computed ring basis")
                .len(),
            1
        );
        assert!(molecule_perception.aromaticity().is_some());
    }
}

#[test]
fn long_chain_ring_and_smiles_traversals_are_stack_safe() {
    let mut molecule = kekule_core::topology::TopologyEditor::new();
    let mut previous = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    for _ in 1..20_000 {
        let atom = molecule
            .add_atom(carbon())
            .expect("atom identifier capacity");
        molecule
            .add_bond(previous, atom, BondOrder::Single)
            .expect("chain bond should be valid");
        previous = atom;
    }

    let molecule = molecule.into_unchecked();
    let ring_options = RingPerceptionOptions::for_molecule(&molecule);
    let mut perception = Perception::empty(&molecule);
    rings_api::perceive_rings(&molecule, &mut perception, &ring_options)
        .expect("long chain should perceive rings");
    let ring_set = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();
    assert!(ring_set.is_empty());

    let written = smiles_api::write_with(
        (&molecule, &perception),
        &smiles_api::SmilesWriteOptions::ordinary(),
    )
    .expect("long chain should write");
    assert_eq!(written.matches('C').count(), 20_000);
}

#[test]
fn symmetric_cage_returns_named_candidate_limit_error() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let left = (0..4)
        .map(|_| mol.add_atom(carbon()).expect("atom identifier capacity"))
        .collect::<Vec<_>>();
    let right = (0..4)
        .map(|_| mol.add_atom(carbon()).expect("atom identifier capacity"))
        .collect::<Vec<_>>();
    for a in &left {
        for b in &right {
            mol.add_bond(*a, *b, BondOrder::Single)
                .expect("cage bond should be valid");
        }
    }
    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    let error = rings_api::perceive_rings(
        &mol,
        &mut perception,
        &RingPerceptionOptions {
            max_candidates: 2,
            ..RingPerceptionOptions::default()
        },
    )
    .expect_err("symmetric cage should hit candidate limit");
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::Limit(limit)
            if limit.resource() == Resource::CandidateCycles && limit.observed() > limit.limit()
    ));
    assert!(perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .is_none());
}

#[test]
fn focused_ring_resource_errors_are_transactional() {
    let mut molecule = kekule_core::topology::TopologyEditor::new();
    let atoms = (0..3)
        .map(|_| {
            molecule
                .add_atom(carbon())
                .expect("atom identifier capacity")
        })
        .collect::<Vec<_>>();
    for (left, right) in [(0, 1), (1, 2), (2, 0)] {
        molecule
            .add_bond(atoms[left], atoms[right], BondOrder::Single)
            .expect("triangle bond should be valid");
    }
    let molecule = molecule.into_unchecked();
    let original = molecule.clone();
    let ring_options = RingPerceptionOptions {
        max_path_expansions: 0,
        ..RingPerceptionOptions::default()
    };
    let mut molecule_perception = Perception::empty(&molecule);
    let error = rings_api::perceive_rings(&molecule, &mut molecule_perception, &ring_options)
        .expect_err("ring limit should fail focused perception");
    assert!(matches!(error.kind(), ChemistryErrorKind::Limit(_)));
    assert_eq!(molecule, original);
    assert_eq!(molecule_perception, Perception::empty(&molecule));

    let mut aromatic = read_smiles("c1ccccc1").expect("benzene should parse");
    aromatic
        .canonicalize_fixture()
        .expect("benzene should normalize");
    let mut aromatic_perception = Perception::empty(&aromatic);
    let error = aromaticity_api::perceive_aromaticity(
        &aromatic,
        &mut aromatic_perception,
        &AromaticityOptions {
            ring_options: RingPerceptionOptions {
                max_atoms: 0,
                ..RingPerceptionOptions::default()
            },
            ..AromaticityOptions::default()
        },
    )
    .expect_err("aromaticity should propagate ring limit");
    assert!(error
        .to_string()
        .starts_with("Ring perception exceeded its "));
}
