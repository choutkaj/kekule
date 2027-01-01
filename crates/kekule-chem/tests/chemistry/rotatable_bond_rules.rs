//! Which bonds count as rotatable.

use kekule_chem::descriptors;
use kekule_chem::descriptors::RotatableBondOptions;
use kekule_core::topology::{AtomIndex, BondIndex};

use crate::support::read_smiles;

#[test]
fn result_is_self_describing_ordered_and_searchable() {
    let molecule = read_smiles("CCCCCC").expect("hexane should interpret");
    let result =
        descriptors::rotatable_bonds_with(&molecule, &RotatableBondOptions::STRICT).unwrap();

    assert_eq!(result.options(), RotatableBondOptions::STRICT);
    assert_eq!(
        result.bond_indices(),
        &[BondIndex::new(1), BondIndex::new(2), BondIndex::new(3),]
    );
    assert_eq!(result.len(), 3);
    assert!(!result.is_empty());
    assert!(result.contains(BondIndex::new(2)));
    assert!(!result.contains(BondIndex::new(0)));
    assert!(!result.contains(BondIndex::new(999)));
}

#[test]
fn localized_aromatic_ring_bonds_do_not_create_false_resonance_exclusions() {
    let molecule = read_smiles("CC1=NC(=NC(=N1)NC(C)C)NCC(C)C").expect("valid aminopyrimidine");
    let graph = molecule;
    let expected_endpoints = [(3, 11), (5, 7), (7, 8), (11, 12), (12, 13)];
    let mut expected = expected_endpoints.map(|(left, right)| {
        graph
            .bond_between(AtomIndex::new(left), AtomIndex::new(right))
            .expect("valid atom IDs")
    });
    expected.sort_unstable();

    assert_eq!(
        descriptors::rotatable_bonds_with(&graph, &RotatableBondOptions::STRICT)
            .unwrap()
            .bond_indices(),
        &expected
    );
}

#[test]
fn localized_five_member_aromatic_rings_do_not_hide_exocyclic_axes() {
    let molecule = read_smiles("CCN1C=CN=C1[N+](=O)[O-]").expect("valid nitroimidazole");
    let graph = molecule;
    let mut expected = [(1, 2), (6, 7)].map(|(left, right)| {
        graph
            .bond_between(AtomIndex::new(left), AtomIndex::new(right))
            .expect("valid atom IDs")
    });
    expected.sort_unstable();

    assert_eq!(
        descriptors::rotatable_bonds_with(&graph, &RotatableBondOptions::STRICT)
            .unwrap()
            .bond_indices(),
        &expected
    );
}

#[test]
fn resonance_filter_also_applies_when_ring_bonds_are_enabled() {
    let molecule = read_smiles("O=C1NCCC1").expect("lactam should interpret");
    let amide = molecule
        .bond_between(AtomIndex::new(1), AtomIndex::new(2))
        .expect("valid atom IDs");
    let rings_without_restricted = descriptors::rotatable_bonds_with(
        &molecule,
        &RotatableBondOptions {
            include_ring_bonds: true,
            ..RotatableBondOptions::STRICT
        },
    )
    .unwrap();

    assert!(!rings_without_restricted.contains(amide));
    assert!(
        descriptors::rotatable_bonds_with(&molecule, &RotatableBondOptions::GENERAL)
            .unwrap()
            .contains(amide)
    );
}

#[test]
fn general_still_excludes_hydrogen_axes_and_unsupported_orders() {
    let molecule = read_smiles("[H]C").expect("methane fragment should interpret");
    assert!(
        descriptors::rotatable_bonds_with(&molecule, &RotatableBondOptions::GENERAL)
            .unwrap()
            .is_empty()
    );

    let molecule = read_smiles("CC#N").expect("acetonitrile should interpret");
    assert!(
        descriptors::rotatable_bonds_with(&molecule, &RotatableBondOptions::GENERAL)
            .unwrap()
            .is_empty()
    );
}
