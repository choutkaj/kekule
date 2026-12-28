use super::*;

#[test]
fn aromatic_localization_limit_is_structured_and_transactional() {
    let mut molecule = crate::molecule::MoleculeEditor::new();
    let atoms = (0..6)
        .map(|_| {
            molecule
                .add_atom(Atom::new(
                    crate::molecule::Element::from_symbol("C").unwrap(),
                ))
                .unwrap()
        })
        .collect::<Vec<_>>();
    let aromatic_bonds = (0..6)
        .map(|index| {
            molecule
                .add_bond(atoms[index], atoms[(index + 1) % 6], BondOrder::Single)
                .unwrap()
        })
        .collect::<BTreeSet<_>>();
    let component = source_aromatic_bond_components(molecule.graph(), &aromatic_bonds)
        .into_iter()
        .next()
        .expect("imported aromatic component");
    let before = molecule.clone();

    let error =
        try_localize_aromatic_component_with_limit(&mut molecule, &component, &aromatic_bonds, 0)
            .expect_err("zero matching budget should fail structurally");

    assert!(matches!(
        error,
        AromaticLocalizationError::LimitExceeded { limit, .. }
            if limit == LimitExceeded::new(Resource::SearchStates, 0, 1)
    ));
    assert_eq!(molecule, before);
}

#[test]
fn source_aromatic_bonds_count_once_whatever_order_they_hold() {
    // Localization alone orders source-aromatic bonds: a double bond another
    // step left on one, here two adjacent in benzene, counts as one unit and
    // gives way to a Kekule structure.
    let mut molecule = crate::molecule::MoleculeEditor::new();
    let atoms = (0..6)
        .map(|_| {
            let mut atom = Atom::new(crate::molecule::Element::from_symbol("C").unwrap());
            atom.hydrogens = crate::molecule::ImplicitHydrogens::Fixed(1);
            molecule.add_atom(atom).unwrap()
        })
        .collect::<Vec<_>>();
    let aromatic_bonds = (0..6)
        .map(|index| {
            let order = if index < 2 {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            molecule
                .add_bond(atoms[index], atoms[(index + 1) % 6], order)
                .unwrap()
        })
        .collect::<BTreeSet<_>>();

    localize_source_aromatic_bonds(&mut molecule, &aromatic_bonds).unwrap();

    for atom in atoms {
        let doubles = molecule
            .incident_bonds(atom)
            .into_iter()
            .flatten()
            .filter(|(_, bond)| bond.order == BondOrder::Double)
            .count();
        assert_eq!(doubles, 1);
    }
}

/// The neighbor lists of `edges` over `count` atoms, each atom's in edge
/// order.
fn neighbors_of(count: usize, edges: &[(usize, usize)]) -> Vec<Vec<(usize, usize)>> {
    let mut neighbors = vec![Vec::new(); count];
    for (edge, &(a, b)) in edges.iter().enumerate() {
        neighbors[a].push((b, edge));
        neighbors[b].push((a, edge));
    }
    neighbors
}

#[test]
fn matchings_come_in_depth_first_order_and_stop_on_break() {
    // A six-ring has two perfect matchings.
    let ring = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)];
    let neighbors = neighbors_of(6, &ring);
    let order = [0, 1, 2, 3, 4, 5];
    let mut all = Vec::new();
    search_matchings(
        &neighbors,
        vec![true; 6],
        MatchOrder::Sequence(&order),
        |_| Ok::<(), ()>(()),
        |edges| {
            all.push(edges.to_vec());
            std::ops::ControlFlow::Continue(())
        },
    )
    .unwrap();
    assert_eq!(all, [vec![0, 2, 4], vec![5, 1, 3]]);
    let first = first_matching(
        &neighbors,
        vec![true; 6],
        MatchOrder::Sequence(&order),
        |_| Ok::<(), ()>(()),
    );
    assert_eq!(first, Ok(Some(vec![0, 2, 4])));
}

#[test]
fn a_sequence_that_misses_a_demanded_atom_finds_nothing() {
    let neighbors = neighbors_of(4, &[(0, 1), (2, 3)]);
    let first = first_matching(
        &neighbors,
        vec![true; 4],
        MatchOrder::Sequence(&[0]),
        |_| Ok::<(), ()>(()),
    );
    assert_eq!(first, Ok(None));
}

#[test]
fn fewest_choices_pairs_the_end_of_a_chain_first() {
    // 0-1-2-3: atom 0 has one choice and pairs first, so 2-3 follows.
    let neighbors = neighbors_of(4, &[(1, 2), (0, 1), (2, 3)]);
    let mut steps = Vec::new();
    let first = first_matching(
        &neighbors,
        vec![true; 4],
        MatchOrder::FewestChoices,
        |step| {
            steps.push(step);
            Ok::<(), ()>(())
        },
    );
    assert_eq!(first, Ok(Some(vec![1, 2])));
    assert_eq!(
        steps,
        [
            SearchStep::Branch,
            SearchStep::Continue,
            SearchStep::Continue
        ]
    );
}

#[test]
fn breadth_first_sequence_follows_neighbor_order_from_each_root() {
    // Two components: 3-0-2 and 1-4.
    let neighbors = neighbors_of(5, &[(0, 3), (0, 2), (1, 4)]);
    assert_eq!(
        breadth_first_sequence(&neighbors, &[2, 1, 0, 3, 4]),
        [2, 0, 3, 1, 4]
    );
}
