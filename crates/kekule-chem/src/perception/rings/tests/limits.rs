use crate::diagnostics::ChemistryErrorKind;
use crate::perception::Perception;
use crate::perception::PerceptionStep;
use crate::perception::{
    aromaticity as aromaticity_api, aromaticity::AromaticityOptions, rings as rings_api,
    rings::RingPerceptionOptions, valence as valence_api,
};
use crate::smiles as smiles_api;
use crate::test_fixtures::{carbon, read_smiles, ring_molecule, CanonicalizeFixture};
use kekule_core::diagnostics::{LimitExceeded, Resource};
use kekule_core::molecule::BondOrder;
use kekule_core::topology::AtomIndex;

#[test]
fn ring_set_reports_symmetric_cycles_for_fused_rings() {
    let (mut mol, _, _) = ring_molecule(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Single,
            BondOrder::Single,
            BondOrder::Single,
            BondOrder::Single,
            BondOrder::Single,
        ],
    );
    let a = crate::test_fixtures::edit(&mut mol, |editor| {
        editor.add_atom(carbon()).expect("atom identifier capacity")
    });
    let b = crate::test_fixtures::edit(&mut mol, |editor| {
        editor.add_atom(carbon()).expect("atom identifier capacity")
    });
    crate::test_fixtures::edit(&mut mol, |editor| {
        editor
            .add_bond_unpruned(AtomIndex::new(0), a, BondOrder::Single)
            .expect("bond");
    });
    crate::test_fixtures::edit(&mut mol, |editor| {
        editor
            .add_bond_unpruned(a, b, BondOrder::Single)
            .expect("bond");
    });
    crate::test_fixtures::edit(&mut mol, |editor| {
        editor
            .add_bond_unpruned(b, AtomIndex::new(3), BondOrder::Single)
            .expect("bond");
    });

    let ring_options = RingPerceptionOptions::for_molecule(&mol);
    let mut perception = Perception::empty(&mol);
    rings_api::perceive_rings(&mol, &mut perception, ring_options)
        .expect("ring perception should succeed");
    let ring_set = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();

    assert_eq!(ring_set.len(), 3);
    assert!(ring_set.rings().iter().all(|ring| ring.atoms.len() >= 4));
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
    rings_api::perceive_rings(&molecule, &mut perception, ring_options)
        .expect("long chain should perceive rings");
    let ring_set = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();
    assert!(ring_set.is_empty());

    let written = smiles_api::write(
        crate::perception::Perceived::new(&molecule, &perception).unwrap(),
        smiles_api::SmilesWriteOptions::ordinary(),
    )
    .map(|(text, _)| text)
    .expect("long chain should write");
    assert_eq!(written.matches('C').count(), 20_000);
}

#[test]
fn ring_input_and_work_limits_return_actionable_errors() {
    let options_and_error = [
        (
            RingPerceptionOptions {
                max_atoms: 2,
                ..RingPerceptionOptions::default()
            },
            (Resource::Atoms, 3, 2),
        ),
        (
            RingPerceptionOptions {
                max_bonds: 2,
                ..RingPerceptionOptions::default()
            },
            (Resource::Bonds, 3, 2),
        ),
        (
            RingPerceptionOptions {
                max_total_work: 5,
                ..RingPerceptionOptions::default()
            },
            (Resource::Work, 6, 5),
        ),
        (
            RingPerceptionOptions {
                max_path_expansions: 0,
                ..RingPerceptionOptions::default()
            },
            (Resource::PathExpansions, 1, 0),
        ),
        (
            RingPerceptionOptions {
                max_equivalent_shortest_paths: 0,
                ..RingPerceptionOptions::default()
            },
            (Resource::ShortestPaths, 1, 0),
        ),
    ];

    for (options, expected) in options_and_error {
        let (molecule, _, _) = ring_molecule(
            &["C", "C", "C"],
            &[BondOrder::Single, BondOrder::Single, BondOrder::Single],
        );
        let mut perception = Perception::empty(&molecule);
        let error = rings_api::perceive_rings(&molecule, &mut perception, options)
            .expect_err("configured ring resource limit should fail");
        assert_eq!(
            error,
            PerceptionStep::Rings.limit(LimitExceeded::new(expected.0, expected.2, expected.1))
        );
        assert!(perception
            .rings()
            .and_then(|rings| rings.ring_set())
            .is_none());
    }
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
        RingPerceptionOptions {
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
fn theta_graph_with_acyclic_tail_is_deterministic() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    for _ in 0..3 {
        let middle = mol.add_atom(carbon()).expect("atom identifier capacity");
        mol.add_bond(left, middle, BondOrder::Single)
            .expect("theta edge");
        mol.add_bond(middle, right, BondOrder::Single)
            .expect("theta edge");
    }
    let tail_a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let tail_b = mol.add_atom(carbon()).expect("atom identifier capacity");
    mol.add_bond(right, tail_a, BondOrder::Single)
        .expect("tail linker");
    mol.add_bond(tail_a, tail_b, BondOrder::Single)
        .expect("tail bond");

    let mol = mol.into_unchecked();
    let ring_options = RingPerceptionOptions::for_molecule(&mol);
    let mut perception = Perception::empty(&mol);
    rings_api::perceive_rings(&mol, &mut perception, ring_options)
        .expect("theta graph should perceive rings");
    let first = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();
    let first_rings = first.rings().to_vec();
    assert_eq!(first.len(), 3);
    assert!(first.rings().iter().all(|ring| ring.atoms.len() == 4));

    let ring_options = RingPerceptionOptions::for_molecule(&mol);
    rings_api::perceive_rings(&mol, &mut perception, ring_options)
        .expect("repeat should perceive rings");
    let second = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();
    assert_eq!(second.rings(), first_rings);
}

#[test]
fn decorated_theta_graph_does_not_overenumerate_equal_path_cycles() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let atoms = (0..9)
        .map(|_| mol.add_atom(carbon()).expect("atom identifier capacity"))
        .collect::<Vec<_>>();
    for (left, right) in [
        (0, 2),
        (2, 1),
        (0, 3),
        (3, 1),
        (0, 4),
        (4, 5),
        (5, 6),
        (6, 1),
        (2, 7),
        (7, 8),
        (8, 2),
    ] {
        mol.add_bond(atoms[left], atoms[right], BondOrder::Single)
            .expect("decorated theta edge");
    }

    let mol = mol.into_unchecked();
    let ring_options = RingPerceptionOptions::for_molecule(&mol);
    let mut perception = Perception::empty(&mol);
    rings_api::perceive_rings(&mol, &mut perception, ring_options)
        .expect("decorated theta graph should perceive rings");
    let ring_set = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();
    let mut atom_sets = ring_set
        .rings()
        .iter()
        .map(|ring| {
            let mut atoms = ring
                .atoms
                .iter()
                .map(|atom| atom.index())
                .collect::<Vec<_>>();
            atoms.sort_unstable();
            atoms
        })
        .collect::<Vec<_>>();
    atom_sets.sort();

    assert_eq!(
        atom_sets,
        vec![vec![0, 1, 2, 3], vec![0, 1, 2, 4, 5, 6], vec![2, 7, 8]]
    );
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
    let error = rings_api::perceive_rings(&molecule, &mut molecule_perception, ring_options)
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
        AromaticityOptions {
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

#[test]
fn standalone_aromaticity_reuses_an_installed_ring_set() {
    let molecule = read_smiles("C1=CC=CC=C1").expect("benzene should parse");
    let mut perception = Perception::empty(&molecule);
    valence_api::perceive_valence(&molecule, &mut perception, Default::default())
        .expect("valence perception");
    let ring_options = RingPerceptionOptions::for_molecule(&molecule);
    rings_api::perceive_rings(&molecule, &mut perception, ring_options)
        .expect("ring perception should succeed");
    let installed = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();

    aromaticity_api::perceive_aromaticity(
        &molecule,
        &mut perception,
        AromaticityOptions {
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
    valence_api::perceive_valence(&baseline, &mut baseline_perception, Default::default())
        .expect("valence perception");

    for membership_only in [false, true] {
        let molecule = baseline.clone();
        let mut molecule_perception = baseline_perception.clone();
        if membership_only {
            rings_api::perceive_rings(
                &molecule,
                &mut molecule_perception,
                RingPerceptionOptions::membership_only(),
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
            AromaticityOptions::default(),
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
