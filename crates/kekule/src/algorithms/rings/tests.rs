use super::*;
use crate::failure::{Cancellation, LimitExceeded, Resource};
use crate::topology::TopologyEditor;

// Independent small-graph oracle: enumerate edge subsets, then recognize a
// simple cycle by connectedness and degree two. No production ring search,
// bridge traversal, or selected-ring policy participates in the expected set.
fn reached_vertices(edges: &[(usize, usize)], selected: u64, mut reached: u64) -> u64 {
    loop {
        let previous = reached;
        for (index, &(a, b)) in edges.iter().enumerate() {
            let endpoints = (1 << a) | (1 << b);
            if selected & (1 << index) != 0 && reached & endpoints != 0 {
                reached |= endpoints;
            }
        }
        if reached == previous {
            return reached;
        }
    }
}

fn enumerated_cycles(size: usize, edges: &[(usize, usize)]) -> BTreeSet<u64> {
    (1_u64..1 << edges.len())
        .filter(|selected| {
            if selected.count_ones() < 3 {
                return false;
            }
            let mut degree = vec![0; size];
            let mut vertices = 0_u64;
            for (index, &(a, b)) in edges.iter().enumerate() {
                if selected & (1 << index) != 0 {
                    degree[a] += 1;
                    degree[b] += 1;
                    vertices |= (1 << a) | (1 << b);
                }
            }
            degree.iter().all(|value| matches!(value, 0 | 2))
                && reached_vertices(edges, *selected, 1 << vertices.trailing_zeros()) == vertices
        })
        .collect()
}

#[test]
fn cycles_and_membership_match_an_independent_oracle_under_numbering_changes() {
    let mut graphs = 0;
    // Every connected simple graph on up to five vertices includes chains,
    // fused/bridged/spiro cycles, chords and high-degree fallback inputs.
    for size in 1..=5 {
        let possible = (0..size)
            .flat_map(|a| (a + 1..size).map(move |b| (a, b)))
            .collect::<Vec<_>>();
        for selected in 0_u64..1 << possible.len() {
            if reached_vertices(&possible, selected, 1) != (1 << size) - 1 {
                continue;
            }
            graphs += 1;
            let edges = possible
                .iter()
                .enumerate()
                .filter_map(|(index, edge)| (selected & (1 << index) != 0).then_some(*edge))
                .collect::<Vec<_>>();
            let cycles = enumerated_cycles(size, &edges);
            let cyclic_edges = cycles.iter().fold(0_u64, |all, cycle| all | cycle);
            for numbering in 0..3 {
                let mut atom_order = (0..size).collect::<Vec<_>>();
                match numbering {
                    1 => atom_order.reverse(),
                    2 => atom_order.rotate_left(1 % size),
                    _ => {}
                }
                for reverse_edges in [false, true] {
                    let mut editor = TopologyEditor::new();
                    let mut atoms = vec![AtomIndex::new(0); size];
                    for original in &atom_order {
                        atoms[*original] = editor
                            .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
                            .unwrap();
                    }
                    let mut edge_order = (0..edges.len()).collect::<Vec<_>>();
                    if reverse_edges {
                        edge_order.reverse();
                    }
                    let mut bonds = vec![BondIndex::new(0); edges.len()];
                    for (position, &original) in edge_order.iter().enumerate() {
                        let (mut a, mut b) = edges[original];
                        if position % 2 == 0 {
                            std::mem::swap(&mut a, &mut b);
                        }
                        bonds[original] = editor
                            .add_bond(atoms[a], atoms[b], BondOrder::Single)
                            .unwrap();
                    }
                    let molecule = editor.finish().unwrap().0;
                    let mut perception = Perception::empty(&molecule);
                    perceive_rings(
                        &molecule,
                        &mut perception,
                        RingPerceptionOptions::membership_only(),
                    )
                    .expect("membership perception cannot fail");
                    let membership = perception
                        .rings()
                        .map(|rings| rings.membership())
                        .expect("rings installed")
                        .clone();
                    for (index, &bond) in bonds.iter().enumerate() {
                        assert_eq!(
                            membership.bond_in_ring(bond),
                            cyclic_edges & (1 << index) != 0
                        );
                    }
                    for (index, &atom) in atoms.iter().enumerate() {
                        let expected = edges.iter().enumerate().any(|(edge, &(a, b))| {
                            cyclic_edges & (1 << edge) != 0 && (a == index || b == index)
                        });
                        assert_eq!(membership.atom_in_ring(atom), expected);
                    }
                    perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default())
                        .unwrap();
                    let rings = perception
                        .rings()
                        .and_then(|rings| rings.ring_set())
                        .expect("rings installed")
                        .clone();
                    assert_eq!(
                        perception.rings().map(|rings| rings.membership()),
                        Some(&membership)
                    );
                    let mut selected_cycles = BTreeSet::new();
                    for ring in rings.rings() {
                        assert!(ring.atoms.len() >= 3);
                        assert_eq!(
                            ring.atoms.iter().collect::<BTreeSet<_>>().len(),
                            ring.atoms.len()
                        );
                        assert_eq!(
                            ring.bonds.iter().collect::<BTreeSet<_>>().len(),
                            ring.bonds.len()
                        );
                        assert_eq!(ring.bonds.len(), ring.atoms.len());
                        let mut path = 0_u64;
                        for index in 0..ring.atoms.len() {
                            let a = atom_order[ring.atoms[index].index()];
                            let b = atom_order[ring.atoms[(index + 1) % ring.atoms.len()].index()];
                            let edge = edges
                                .iter()
                                .position(|&pair| pair == (a.min(b), a.max(b)))
                                .expect("cycle follows real edges");
                            path |= 1 << edge;
                        }
                        let bond_set = ring
                            .bonds
                            .iter()
                            .fold(0_u64, |mask, bond| mask | (1 << edge_order[bond.index()]));
                        assert_eq!(path, bond_set);
                        assert!(cycles.contains(&path), "selected ring is a simple cycle");
                        assert!(selected_cycles.insert(path), "duplicate cycle");
                    }
                    let covered = selected_cycles.iter().fold(0_u64, |all, cycle| all | cycle);
                    assert_eq!(covered, cyclic_edges, "all cyclic edges are covered");
                    // The model promises coverage and valid paths, not one
                    // unique or minimum cycle basis under renumbering.
                }
            }
        }
    }
    assert_eq!(graphs, 772);
}

#[test]
fn ring_limits_bound_compact_storage_after_deletions() {
    let mut editor = graph(4, &[(0, 1), (1, 2), (2, 0), (0, 3)]).into_editor();
    editor.delete_atom(AtomIndex::new(3)).unwrap();
    let molecule = editor.finish().unwrap().0;
    // Publication drops the deleted slots, so scratch storage equals live counts.
    assert_eq!(molecule.graph().atom_count(), 3);
    assert_eq!(molecule.graph().bond_count(), 3);
    let mut perception = Perception::empty(&molecule);
    perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default()).unwrap();
    let previous = perception.clone();
    for (options, resource, observed, limit) in [
        (
            RingPerceptionOptions {
                max_atoms: 2,
                ..RingPerceptionOptions::default()
            },
            Resource::Atoms,
            3,
            2,
        ),
        (
            RingPerceptionOptions {
                max_bonds: 2,
                ..RingPerceptionOptions::default()
            },
            Resource::Bonds,
            3,
            2,
        ),
        (
            RingPerceptionOptions {
                max_total_work: 5,
                ..RingPerceptionOptions::default()
            },
            Resource::Work,
            6,
            5,
        ),
    ] {
        assert_eq!(
            perceive_rings(&molecule, &mut perception, options),
            Err(PerceptionError::limit(
                PerceptionStep::Rings,
                LimitExceeded::new(resource, limit, observed)
            ))
        );
        assert_eq!(perception, previous);
    }
}

fn graph(size: usize, edges: &[(usize, usize)]) -> Topology {
    let mut editor = TopologyEditor::new();
    let atoms = (0..size)
        .map(|_| {
            editor
                .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
                .unwrap()
        })
        .collect::<Vec<_>>();
    for &(left, right) in edges {
        editor
            .add_bond(atoms[left], atoms[right], BondOrder::Single)
            .unwrap();
    }
    editor.finish().unwrap().0
}

fn atom_sets(rings: &RingSet) -> Vec<Vec<usize>> {
    let mut sets = rings
        .rings()
        .iter()
        .map(|ring| {
            let mut atoms = ring
                .atoms
                .iter()
                .map(|atom| atom.index())
                .collect::<Vec<_>>();
            atoms.sort();
            atoms
        })
        .collect::<Vec<_>>();
    sets.sort();
    sets
}

#[test]
fn short_ring_queries_use_the_default_ring_bond_policy() {
    for order in [
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Triple,
        BondOrder::Quadruple,
        BondOrder::Zero,
        BondOrder::Dative,
    ] {
        let mut editor = graph(3, &[(0, 1), (1, 2)]).into_editor();
        let closure = editor
            .add_bond(AtomIndex::new(2), AtomIndex::new(0), order)
            .unwrap();
        let molecule = editor.finish().unwrap().0;
        let expected = !matches!(order, BondOrder::Zero | BondOrder::Dative);
        for bond in [BondIndex::new(0), BondIndex::new(1), closure] {
            assert_eq!(
                bond_in_ring_smaller_than(molecule.graph(), bond, 4),
                expected
            );
            assert!(!bond_in_ring_smaller_than(molecule.graph(), bond, 3));
        }
    }
}

#[test]
fn excluded_bonds_do_not_close_cycles_or_connect_ring_components() {
    let edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
    let all_cycles = enumerated_cycles(4, &edges);
    // Every assignment of single, zero and dative orders on this connected
    // molecular graph, including disconnected eligible ring subgraphs.
    for mut pattern in 0..3_usize.pow(edges.len() as u32) {
        let mut editor = TopologyEditor::new();
        let atoms = (0..4)
            .map(|_| {
                editor
                    .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
                    .unwrap()
            })
            .collect::<Vec<_>>();
        let mut allowed = 0_u64;
        for (index, &(a, b)) in edges.iter().enumerate() {
            let order = match pattern % 3 {
                0 => BondOrder::Zero,
                1 => BondOrder::Dative,
                _ => {
                    allowed |= 1 << index;
                    BondOrder::Single
                }
            };
            pattern /= 3;
            editor.add_bond(atoms[a], atoms[b], order).unwrap();
        }
        let cycles = all_cycles
            .iter()
            .copied()
            .filter(|cycle| cycle & !allowed == 0)
            .collect::<BTreeSet<_>>();
        let cyclic_edges = cycles.iter().fold(0_u64, |all, cycle| all | cycle);
        let molecule = editor.finish().unwrap().0;
        let mut perception = Perception::empty(&molecule);
        perceive_rings(
            &molecule,
            &mut perception,
            RingPerceptionOptions::membership_only(),
        )
        .expect("membership perception cannot fail");
        let membership = perception
            .rings()
            .map(|rings| rings.membership())
            .expect("rings installed")
            .clone();
        for (index, &(a, b)) in edges.iter().enumerate() {
            let bond = molecule.bond_between(atoms[a], atoms[b]).unwrap();
            assert_eq!(
                membership.bond_in_ring(bond),
                cyclic_edges & (1 << index) != 0
            );
        }
        perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default()).unwrap();
        let rings = perception
            .rings()
            .and_then(|rings| rings.ring_set())
            .expect("rings installed")
            .clone();
        let mut covered = 0_u64;
        for ring in rings.rings() {
            let selected = ring
                .bonds
                .iter()
                .fold(0_u64, |mask, bond| mask | (1 << bond.index()));
            assert!(cycles.contains(&selected));
            covered |= selected;
        }
        assert_eq!(covered, cyclic_edges);
        assert_eq!(
            perception.rings().map(|rings| rings.membership()),
            Some(&membership)
        );
    }
}

#[test]
fn high_degree_graph_uses_rdkit_depth_first_fallback() {
    let edges = (0..5)
        .flat_map(|left| (left + 1..5).map(move |right| (left, right)))
        .collect::<Vec<_>>();
    let molecule = graph(5, &edges);
    let mut perception = Perception::empty(&molecule);
    perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default()).unwrap();
    let rings = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();
    // RDKit 2026.03.3 falls back when every remaining vertex has degree four.
    assert_eq!(
        atom_sets(&rings),
        vec![
            vec![0, 1, 2],
            vec![0, 1, 2, 3],
            vec![0, 1, 2, 3, 4],
            vec![1, 2, 3],
            vec![1, 2, 3, 4],
            vec![2, 3, 4],
        ]
    );
    let membership = perception.rings().unwrap().membership();
    assert!(molecule
        .bond_ids()
        .all(|bond| membership.bond_in_ring(bond)));
}

#[test]
fn fallback_preserves_coverage_when_rdkit_selected_rings_omit_a_cyclic_bond() {
    let edges = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 8),
        (8, 9),
        (0, 9),
        (0, 3),
        (4, 9),
        (2, 7),
        (3, 8),
        (0, 6),
        (1, 8),
        (2, 9),
        (5, 7),
    ];
    let molecule = graph(10, &edges);
    let omitted = BondIndex::new(14);
    // RDKit 2026.03.3 GetSymmSSSR omits edge 0--6. The independent
    // alternative path 0--3--4--5--6 proves that this edge is cyclic.
    for (left, right) in [(0, 3), (3, 4), (4, 5), (5, 6)] {
        assert!(molecule
            .bond_between(AtomIndex::new(left), AtomIndex::new(right))
            .is_some());
    }
    let mut perception = Perception::empty(&molecule);
    perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default()).unwrap();
    let rings = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();
    assert!(perception
        .rings()
        .map(|rings| rings.membership())
        .unwrap()
        .bond_in_ring(omitted));
    assert!(rings
        .rings()
        .iter()
        .any(|ring| ring.bonds.contains(&omitted)));
    for bond in perception
        .rings()
        .map(|rings| rings.membership())
        .unwrap()
        .ring_bond_ids()
    {
        assert!(rings.rings().iter().any(|ring| ring.bonds.contains(&bond)));
    }
}

#[test]
fn candidate_count_at_cyclomatic_number_is_not_pruned() {
    let molecule = graph(
        7,
        &[
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 6),
            (1, 5),
            (1, 6),
            (0, 3),
            (0, 4),
            (0, 6),
            (2, 5),
        ],
    );
    let mut perception = Perception::empty(&molecule);
    perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default()).unwrap();
    let rings = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();
    assert_eq!(
        atom_sets(&rings),
        vec![
            vec![0, 1, 2, 3],
            vec![0, 1, 4, 5],
            vec![0, 1, 6],
            vec![0, 3, 4],
            vec![0, 4, 5, 6],
            vec![1, 2, 5],
            vec![1, 5, 6],
            vec![2, 3, 4, 5],
        ]
    );
}

#[test]
fn pubchem_125634_ring_scaffold_keeps_the_central_six_membered_ring() {
    // Ring-only topology from externally supplied PubChem CID 125634. Removing
    // acyclic atoms and compacting IDs retains its nine RDKit-selected rings.
    let molecule = graph(
        28,
        &[
            (0, 2),
            (0, 4),
            (0, 6),
            (0, 12),
            (1, 3),
            (1, 5),
            (1, 7),
            (1, 13),
            (2, 3),
            (2, 10),
            (2, 14),
            (3, 11),
            (3, 15),
            (4, 5),
            (4, 8),
            (5, 9),
            (6, 9),
            (6, 11),
            (7, 8),
            (7, 10),
            (12, 16),
            (13, 17),
            (14, 18),
            (15, 19),
            (16, 18),
            (16, 20),
            (17, 19),
            (17, 21),
            (18, 22),
            (19, 23),
            (20, 24),
            (21, 25),
            (22, 26),
            (23, 27),
            (24, 26),
            (25, 27),
        ],
    );
    let mut perception = Perception::empty(&molecule);
    perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default()).unwrap();
    let rings = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();
    assert_eq!(
        atom_sets(&rings),
        vec![
            vec![0, 1, 2, 3, 4, 5],
            vec![0, 2, 3, 6, 11],
            vec![0, 2, 12, 14, 16, 18],
            vec![0, 4, 5, 6, 9],
            vec![1, 2, 3, 7, 10],
            vec![1, 3, 13, 15, 17, 19],
            vec![1, 4, 5, 7, 8],
            vec![16, 18, 20, 22, 24, 26],
            vec![17, 19, 21, 23, 25, 27],
        ]
    );
}

#[test]
fn degree_three_recovery_preserves_rdkit_candidate_order() {
    let molecule = graph(
        6,
        &[
            (0, 1),
            (0, 2),
            (0, 3),
            (1, 2),
            (1, 4),
            (4, 3),
            (2, 5),
            (5, 3),
        ],
    );
    let active = ActiveRingGraph::new(&molecule);
    let mut tracker = RingWorkTracker::new(RingPerceptionOptions::default(), 6, 8, None).unwrap();
    let mut rings = Vec::new();
    find_rings_from_degree_three_node(
        AtomIndex::new(0),
        &active,
        &mut rings,
        &mut BTreeSet::new(),
        &mut tracker,
    )
    .unwrap();
    let order = rings
        .iter()
        .map(|ring| {
            let mut atoms = ring
                .atoms
                .iter()
                .map(|atom| atom.index())
                .collect::<Vec<_>>();
            atoms.sort();
            atoms
        })
        .collect::<Vec<_>>();
    assert_eq!(
        order,
        vec![vec![0, 1, 2], vec![0, 1, 3, 4], vec![0, 2, 3, 5]]
    );
}

#[test]
fn symmetrization_only_uses_the_original_sssr_as_replacement_witnesses() {
    let ring = |bonds: &[u32]| Ring {
        atoms: Vec::new(),
        bonds: bonds.iter().copied().map(BondIndex::new).collect(),
    };
    let original = vec![ring(&[0, 1, 2]), ring(&[0, 1, 3, 4]), ring(&[2, 3, 5, 6])];
    let accepted = ring(&[0, 1, 3]);
    let chained = ring(&[3, 4, 5]);
    let mut tracker = RingWorkTracker::new(RingPerceptionOptions::default(), 0, 7, None).unwrap();
    let result = symmetrize_ring_set(
        original.clone(),
        vec![accepted.clone(), chained],
        7,
        &mut tracker,
    )
    .unwrap();
    let mut expected = original;
    expected.push(accepted);
    assert_eq!(result, expected);
}

#[test]
fn pruning_and_symmetrization_charge_comparison_work() {
    let rings = (0..20)
        .map(|index| Ring {
            atoms: Vec::new(),
            bonds: (index * 3..index * 3 + 3).map(BondIndex::new).collect(),
        })
        .collect::<Vec<_>>();
    let options = RingPerceptionOptions {
        max_total_work: 100,
        ..RingPerceptionOptions::default()
    };
    let mut tracker = RingWorkTracker::new(options, 0, 0, None).unwrap();
    assert!(matches!(
        remove_extra_rings(rings.clone(), 60, &mut tracker).map_err(|error| error.kind()),
        Err(PerceptionErrorKind::LimitExceeded(limit)) if limit.resource() == Resource::Work
    ));
    let mut tracker = RingWorkTracker::new(options, 0, 0, None).unwrap();
    let extra = Ring {
        atoms: Vec::new(),
        bonds: vec![BondIndex::new(0), BondIndex::new(3), BondIndex::new(6)],
    };
    assert!(matches!(
        symmetrize_ring_set(rings, vec![extra], 60, &mut tracker).map_err(|error| error.kind()),
        Err(PerceptionErrorKind::LimitExceeded(limit)) if limit.resource() == Resource::Work
    ));
}

#[test]
fn work_polls_cancellation_once_per_stride() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Arc;

    let polls = Arc::new(AtomicUsize::new(0));
    let counter = Arc::clone(&polls);
    // Requested from the second poll on.
    let cancellation = Cancellation::new(move || counter.fetch_add(1, Ordering::Relaxed) + 1 >= 2);
    let mut tracker = RingWorkTracker::new(
        RingPerceptionOptions {
            max_total_work: usize::MAX,
            ..RingPerceptionOptions::default()
        },
        0,
        0,
        Some(cancellation),
    )
    .unwrap();
    for _ in 1..RingWorkTracker::WORK_PER_POLL {
        tracker.add_work(1).unwrap();
    }
    assert_eq!(polls.load(Ordering::Relaxed), 0);
    tracker.add_work(1).unwrap();
    assert_eq!(polls.load(Ordering::Relaxed), 1);
    // One charge spanning a stride boundary polls once.
    assert_eq!(
        tracker.add_work(RingWorkTracker::WORK_PER_POLL),
        Err(PerceptionError::cancelled(PerceptionStep::Rings))
    );
    assert_eq!(polls.load(Ordering::Relaxed), 2);
}

#[test]
fn search_and_recovery_charge_setup_before_visiting_paths() {
    let molecule = graph(3, &[(0, 1), (1, 2), (2, 0)]);
    let mut active = ActiveRingGraph::new(&molecule);
    let tracker_with_budget = |max_total_work| {
        RingWorkTracker::new(
            RingPerceptionOptions {
                max_total_work,
                ..RingPerceptionOptions::default()
            },
            0,
            0,
            None,
        )
        .unwrap()
    };

    // A search charges each expansion and each newly reached atom.
    let mut tracker = tracker_with_budget(1);
    assert_eq!(
        smallest_rings_bfs(AtomIndex::new(0), &active, &BTreeSet::new(), &mut tracker),
        Err(PerceptionError::limit(
            PerceptionStep::Rings,
            LimitExceeded::new(Resource::Work, 1, 2)
        ))
    );
    assert_eq!(tracker.path_expansions, 1);

    // Recovery charges the bonds of the roots it trims before trimming or
    // searching, so an exceeded budget leaves the graph as it was.
    let mut tracker = tracker_with_budget(1);
    let mut candidates = Vec::new();
    let mut invariants = BTreeSet::new();
    let duplicate_roots = BTreeMap::from([(
        vec![AtomIndex::new(0), AtomIndex::new(1), AtomIndex::new(2)],
        vec![AtomIndex::new(0), AtomIndex::new(1)],
    )]);
    let duplicate_map = BTreeMap::from([
        (AtomIndex::new(0), vec![AtomIndex::new(1)]),
        (AtomIndex::new(1), vec![AtomIndex::new(0)]),
    ]);
    assert_eq!(
        recover_duplicate_degree_two_candidates(
            &mut active,
            &duplicate_roots,
            &duplicate_map,
            &mut candidates,
            &mut invariants,
            &mut tracker,
        ),
        Err(PerceptionError::limit(
            PerceptionStep::Rings,
            LimitExceeded::new(Resource::Work, 1, 2)
        ))
    );
    assert_eq!(tracker.path_expansions, 0);
    assert!(candidates.is_empty());
    assert!(invariants.is_empty());
    assert_eq!(active.atom_degrees, [2, 2, 2]);
    assert!(active.active_bonds.iter().all(|active| *active));

    // Each root searches without the other, whose trim is undone afterwards.
    let mut tracker = tracker_with_budget(usize::MAX);
    recover_duplicate_degree_two_candidates(
        &mut active,
        &duplicate_roots,
        &duplicate_map,
        &mut candidates,
        &mut invariants,
        &mut tracker,
    )
    .unwrap();
    assert!(candidates.is_empty());
    assert!(tracker.path_expansions > 0);
    assert_eq!(active.atom_degrees, [2, 2, 2]);
    assert!(active.active_bonds.iter().all(|active| *active));

    let mut tracker = tracker_with_budget(2);
    let mut discovered = RingMembership {
        atom_flags: vec![false; 3],
        bond_flags: vec![false; 3],
    };
    assert_eq!(
        recover_connecting_cycles(
            &molecule,
            &[AtomIndex::new(0), AtomIndex::new(1), AtomIndex::new(2)],
            &mut candidates,
            &mut invariants,
            &mut discovered,
            &mut tracker,
        ),
        Err(PerceptionError::limit(
            PerceptionStep::Rings,
            LimitExceeded::new(Resource::Work, 2, 3)
        ))
    );
    assert_eq!(tracker.path_expansions, 0);
}

// Regression: every smallest-ring search initialized molecule-sized
// workspace and walked across non-ring bonds, so ring perception grew with
// rings times molecule size.
#[test]
fn smallest_ring_search_cost_follows_visited_ring_atoms() {
    // A triangle with a 1,000-atom chain attached at atom 2.
    let mut edges = vec![(0, 1), (1, 2), (2, 0)];
    edges.extend((2..1002).map(|atom| (atom, atom + 1)));
    let molecule = graph(1003, &edges);
    let active = ActiveRingGraph::new(&molecule);
    let mut tracker = RingWorkTracker::new(RingPerceptionOptions::default(), 0, 0, None).unwrap();
    let rings =
        smallest_rings_bfs(AtomIndex::new(0), &active, &BTreeSet::new(), &mut tracker).unwrap();
    assert_eq!(rings.len(), 1);
    assert!(tracker.total_work < 32, "{}", tracker.total_work);
    // A root on the chain reaches no ring bond and visits nothing.
    let work = tracker.total_work;
    let rings =
        smallest_rings_bfs(AtomIndex::new(500), &active, &BTreeSet::new(), &mut tracker).unwrap();
    assert!(rings.is_empty());
    assert_eq!(tracker.total_work, work);
}

#[test]
fn connecting_recovery_charges_every_bond_scan() {
    let molecule = graph(3, &[(0, 1), (1, 2), (2, 0)]);
    let atoms = vec![AtomIndex::new(0), AtomIndex::new(1), AtomIndex::new(2)];
    let mut invariants = BTreeSet::from([atoms.clone()]);
    let mut candidates = Vec::new();
    let mut discovered = RingMembership {
        atom_flags: vec![true; 3],
        bond_flags: vec![false; 3],
    };
    let mut tracker = RingWorkTracker::new(RingPerceptionOptions::default(), 0, 0, None).unwrap();
    recover_connecting_cycles(
        &molecule,
        &atoms,
        &mut candidates,
        &mut invariants,
        &mut discovered,
        &mut tracker,
    )
    .unwrap();
    // Each existing-invariant candidate is exhausted, followed by a final scan
    // proving no candidate remains. All four scans must consume the budget.
    assert!(tracker.total_work >= 4 * molecule.bond_count() + tracker.path_expansions);
    assert!(candidates.is_empty());
}

#[test]
fn degree_two_roots_preserve_fragment_order_without_revisiting_groups() {
    let molecule = graph(
        8,
        &[
            (0, 2),
            (2, 3),
            (3, 1),
            (0, 4),
            (4, 5),
            (5, 1),
            (0, 6),
            (6, 7),
            (7, 1),
        ],
    );
    let active = ActiveRingGraph::new(&molecule);
    let fragment = [5, 4, 3, 2, 7, 6, 1, 0].map(AtomIndex::new);
    assert_eq!(
        pick_degree_two_nodes(&fragment, &active),
        vec![AtomIndex::new(5), AtomIndex::new(3), AtomIndex::new(7)]
    );
}

// Regression: the default profile used fixed work bounds, so large molecules
// could not be perceived at all.
#[test]
fn default_profile_bounds_grow_linearly_with_the_graph() {
    let default = RingPerceptionOptions::default();
    assert_eq!(RingPerceptionOptions::for_graph(10, 10), default);
    let large = RingPerceptionOptions::for_graph(2_000_000, 2_100_000);
    assert_eq!(large.max_atoms, 2_000_000);
    assert_eq!(large.max_bonds, 2_100_000);
    assert_eq!(large.max_total_work, 4_100_000_000);
    assert_eq!(large.max_path_expansions, 4_100_000 * 64);
    assert_eq!(large.max_cycle_size, default.max_cycle_size);
    let aromaticity = crate::algorithms::AromaticityOptions::for_graph(2_000_000, 2_100_000);
    assert_eq!(aromaticity.ring_options, large);
    assert_eq!(aromaticity.max_total_work, 4_100_000_000);
}

#[test]
fn ring_rich_polymers_perceive_with_default_bounds() {
    // Polystyrene with 1,000 phenyl rings exceeded the fixed default bounds
    // when every ring search scanned the molecule; searches now stay local.
    let molecule = crate::smiles::to_topology(&format!("C{}", "C(c1ccccc1)".repeat(1000))).unwrap();
    let mut perception = Perception::empty(&molecule);
    perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default()).unwrap();
    let rings = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();
    assert_eq!(rings.rings().len(), 1000);
    Perception::of(&molecule).unwrap();
}

// Regression: each ring that two degree-two roots find again was recovered
// on a copy of the whole graph, so ring perception grew with rings times
// molecule size. Every 1,4-cyclohexylene ring here has two such roots.
#[test]
fn rings_found_from_two_roots_recover_locally() {
    let molecule = crate::smiles::to_topology(&"C1CCC(CC1)".repeat(1000)).unwrap();
    let mut perception = Perception::empty(&molecule);
    perceive_rings(&molecule, &mut perception, RingPerceptionOptions::default()).unwrap();
    let rings = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed");
    assert_eq!(rings.rings().len(), 1000);
}

mod limits;
