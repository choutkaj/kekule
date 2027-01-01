use crate::descriptors;
use crate::perception::Perception;
use crate::test_fixtures::{carbon, perceive, read_smiles};
use kekule_core::molecule::{AtomRadical, BondOrder};
use kekule_core::topology::AtomIndex;

#[test]
fn canonical_ranking_is_stable_across_atom_order_for_path_roles() {
    let mut first = kekule_core::topology::TopologyEditor::new();
    let first_terminal_a = first.add_atom(carbon()).expect("atom identifier capacity");
    let first_center = first.add_atom(carbon()).expect("atom identifier capacity");
    let first_terminal_b = first.add_atom(carbon()).expect("atom identifier capacity");
    first
        .add_bond(first_terminal_a, first_center, BondOrder::Single)
        .expect("bond should be valid");
    first
        .add_bond(first_center, first_terminal_b, BondOrder::Single)
        .expect("bond should be valid");
    let first = first.into_unchecked();
    let first_perception = perceive(&first).expect("propane perceives");

    let mut second = kekule_core::topology::TopologyEditor::new();
    let second_center = second.add_atom(carbon()).expect("atom identifier capacity");
    let second_terminal_a = second.add_atom(carbon()).expect("atom identifier capacity");
    let second_terminal_b = second.add_atom(carbon()).expect("atom identifier capacity");
    second
        .add_bond(second_center, second_terminal_a, BondOrder::Single)
        .expect("bond should be valid");
    second
        .add_bond(second_center, second_terminal_b, BondOrder::Single)
        .expect("bond should be valid");
    let second = second.into_unchecked();
    let second_perception = perceive(&second).expect("propane perceives");

    let first_ranking = descriptors::canonical_atom_ranking(&first, &first_perception).unwrap();
    let second_ranking = descriptors::canonical_atom_ranking(&second, &second_perception).unwrap();

    assert_eq!(
        first_ranking.rank_of(first_center),
        second_ranking.rank_of(second_center)
    );
    assert_eq!(
        first_ranking.rank_of(first_terminal_a),
        second_ranking.rank_of(second_terminal_a)
    );
    assert_eq!(
        first_ranking.rank_of(first_terminal_b),
        second_ranking.rank_of(second_terminal_b)
    );
}

#[test]
fn canonical_ranking_preserves_radical_spin_assertions() {
    let mut molecule = read_smiles("[CH]C[CH]").unwrap();
    let left = AtomIndex::new(0);
    let right = AtomIndex::new(2);
    let empty = Perception::empty(&molecule);
    assert_eq!(
        descriptors::canonical_atom_ranking(&molecule, &empty)
            .unwrap()
            .rank_of(left),
        descriptors::canonical_atom_ranking(&molecule, &empty)
            .unwrap()
            .rank_of(right)
    );
    crate::test_fixtures::edit(&mut molecule, |editor| {
        editor
            .atom_mut(left)
            .unwrap()
            .set_radical(AtomRadical::new(2, Some(1)));
    });
    crate::test_fixtures::edit(&mut molecule, |editor| {
        editor
            .atom_mut(right)
            .unwrap()
            .set_radical(AtomRadical::new(2, Some(3)));
    });
    let ranks =
        descriptors::canonical_atom_ranking(&molecule, &Perception::empty(&molecule)).unwrap();
    assert_ne!(ranks.rank_of(left), ranks.rank_of(right));
    crate::test_fixtures::edit(&mut molecule, |editor| {
        editor
            .atom_mut(right)
            .unwrap()
            .set_radical(AtomRadical::new(2, None));
    });
    let ranks =
        descriptors::canonical_atom_ranking(&molecule, &Perception::empty(&molecule)).unwrap();
    assert_ne!(ranks.rank_of(left), ranks.rank_of(right));
}
