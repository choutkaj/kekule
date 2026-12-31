use crate::descriptors;
use crate::test_fixtures::{carbon, perceive, read_smiles};
use kekule_core::topology::AtomIndex;
use kekule_core::molecule::{AtomRadical, BondOrder, ImplicitHydrogens};
use crate::perception::{Perceived, Perception};

#[test]
fn canonical_ranking_groups_symmetric_atoms() {
    let molecule = read_smiles("CC(C)C").expect("isobutane parses");
    let perception = perceive(&molecule).expect("isobutane perceives");

    let ranking =
        descriptors::canonical_atom_ranking(Perceived::new(&molecule, &perception).unwrap());

    assert_eq!(ranking.rank_count(), 2);
    assert_eq!(
        ranking.rank_of(AtomIndex::new(0)),
        ranking.rank_of(AtomIndex::new(2))
    );
    assert_eq!(
        ranking.rank_of(AtomIndex::new(0)),
        ranking.rank_of(AtomIndex::new(3))
    );
    assert_ne!(
        ranking.rank_of(AtomIndex::new(0)),
        ranking.rank_of(AtomIndex::new(1))
    );
}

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

    let first_ranking =
        descriptors::canonical_atom_ranking(Perceived::new(&first, &first_perception).unwrap());
    let second_ranking =
        descriptors::canonical_atom_ranking(Perceived::new(&second, &second_perception).unwrap());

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
fn canonical_ranking_uses_isotope_hydrogens_and_atom_maps() {
    let molecule = read_smiles("[13CH3:7][CH3]").expect("mapped isotope molecule parses");
    let perception = perceive(&molecule).expect("mapped isotope molecule perceives");

    let ranking =
        descriptors::canonical_atom_ranking(Perceived::new(&molecule, &perception).unwrap());

    assert_ne!(
        ranking.rank_of(AtomIndex::new(0)),
        ranking.rank_of(AtomIndex::new(1))
    );
}

#[test]
fn canonical_ranking_uses_current_hydrogen_counts_without_changing_declarations() {
    let mut builder = kekule_core::topology::TopologyEditor::new();
    let mut fixed = carbon();
    fixed = fixed.with_hydrogens(ImplicitHydrogens::Fixed(3));
    let fixed = builder.add_atom(fixed).expect("fixed carbon");
    let inferred = builder.add_atom(carbon()).expect("inferred carbon");
    builder
        .add_bond(fixed, inferred, BondOrder::Single)
        .expect("bond");
    let molecule = builder.finish().expect("connected graph").0;
    let unperceived = descriptors::canonical_atom_ranking(
        Perceived::new(&molecule, &Perception::empty(&molecule)).unwrap(),
    );
    assert_ne!(unperceived.rank_of(fixed), unperceived.rank_of(inferred));
    let perception = perceive(&molecule).expect("ethane-like graph perceives");

    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(fixed)),
        Some(0)
    );
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(inferred)),
        Some(3)
    );
    let before = molecule.clone();
    let ranking =
        descriptors::canonical_atom_ranking(Perceived::new(&molecule, &perception).unwrap());
    assert_eq!(ranking.rank_of(fixed), ranking.rank_of(inferred));
    assert_eq!(molecule, before);
    assert_eq!(
        molecule.atom(fixed).unwrap().hydrogens(),
        ImplicitHydrogens::Fixed(3)
    );
    assert!(molecule.atom(inferred).unwrap().hydrogens().is_inferred());
}

#[test]
fn canonical_ranking_preserves_radical_spin_assertions() {
    let mut molecule = read_smiles("[CH]C[CH]").unwrap();
    let left = AtomIndex::new(0);
    let right = AtomIndex::new(2);
    let empty = Perception::empty(&molecule);
    assert_eq!(
        descriptors::canonical_atom_ranking(Perceived::new(&molecule, &empty).unwrap())
            .rank_of(left),
        descriptors::canonical_atom_ranking(Perceived::new(&molecule, &empty).unwrap())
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
    let ranks = descriptors::canonical_atom_ranking(
        Perceived::new(&molecule, &Perception::empty(&molecule)).unwrap(),
    );
    assert_ne!(ranks.rank_of(left), ranks.rank_of(right));
    crate::test_fixtures::edit(&mut molecule, |editor| {
        editor
            .atom_mut(right)
            .unwrap()
            .set_radical(AtomRadical::new(2, None));
    });
    let ranks = descriptors::canonical_atom_ranking(
        Perceived::new(&molecule, &Perception::empty(&molecule)).unwrap(),
    );
    assert_ne!(ranks.rank_of(left), ranks.rank_of(right));
}

#[test]
fn canonical_ranking_propagates_chemical_equivalence_across_hydrogen_spellings() {
    for source in ["[CH3]CC", "C[CH2]C", "CC[CH3]"] {
        let molecule = read_smiles(source).expect("propane parses");
        let perception = perceive(&molecule).expect("propane perceives");
        let ranking =
            descriptors::canonical_atom_ranking(Perceived::new(&molecule, &perception).unwrap());
        assert_eq!(ranking.rank_count(), 2, "{source}");
        assert_eq!(
            ranking.rank_of(AtomIndex::new(0)),
            ranking.rank_of(AtomIndex::new(2)),
            "{source}"
        );
    }
    let molecule = read_smiles("[CH2]CC").expect("different hydrogen count parses");
    let perception = perceive(&molecule).expect("different hydrogen count perceives");
    let ranking =
        descriptors::canonical_atom_ranking(Perceived::new(&molecule, &perception).unwrap());
    assert_eq!(ranking.rank_count(), 3);
}

#[test]
fn canonical_ranking_ignores_kekule_choice_for_perceived_aromatic_bonds() {
    let molecule = read_smiles("c1ccc2ccccc2c1").expect("naphthalene parses");
    let perception = perceive(&molecule).expect("naphthalene perceives");

    let ranking =
        descriptors::canonical_atom_ranking(Perceived::new(&molecule, &perception).unwrap());

    assert_eq!(ranking.rank_count(), 3);
}
