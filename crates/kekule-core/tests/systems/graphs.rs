//! Atom and bond edits of a topology draft.

use kekule_core::molecule::BondOrder;
use kekule_core::topology::AtomIndex;

use crate::support::{carbon, charged_atom, oxygen, sorted_bond_ids};

#[test]
fn formal_charge_sums_only_live_atom_payloads() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let positive = mol
        .add_atom(charged_atom("N", 3))
        .expect("atom identifier capacity");
    mol.add_atom(charged_atom("O", -1))
        .expect("atom identifier capacity");
    let deleted = mol
        .add_atom(charged_atom("Cl", -2))
        .expect("atom identifier capacity");

    assert_eq!(mol.formal_charge(), 0);
    mol.remove_atom(deleted)
        .expect("charged atom should delete");
    assert_eq!(mol.formal_charge(), 2);

    mol.atom_mut(positive)
        .expect("nitrogen should exist")
        .set_formal_charge(1);
    assert_eq!(mol.formal_charge(), 0);
}

#[test]
fn bond_insertion_assigns_stable_typed_ids() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let bond = mol
        .add_bond(a, b, BondOrder::Single)
        .expect("bond should be valid");

    assert_eq!(bond.raw(), 0);
    assert_eq!(mol.bond_count(), 1);
    assert_eq!(
        mol.bond(bond).expect("bond should exist").endpoints(),
        (a, b)
    );
    assert_eq!(mol.bond_indices().collect::<Vec<_>>(), vec![bond]);
}

#[test]
fn incident_bond_iteration_reports_live_bonds() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let left_bond = mol
        .add_bond(center, left, BondOrder::Single)
        .expect("left bond should be valid");
    let right_bond = mol
        .add_bond(center, right, BondOrder::Double)
        .expect("right bond should be valid");

    assert_eq!(
        sorted_bond_ids(
            mol.incident_bonds(center)
                .expect("center exists")
                .map(|(id, _)| id)
        ),
        vec![left_bond, right_bond]
    );

    mol.remove_bond(left_bond).expect("left bond should delete");
    assert_eq!(
        mol.incident_bonds(center)
            .expect("center still exists")
            .map(|(id, _)| id)
            .collect::<Vec<_>>(),
        vec![right_bond]
    );
    assert!(mol.incident_bonds(AtomIndex::new(99)).is_none());
}

#[test]
fn adding_after_deletion_allocates_new_ids() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let first_bond = mol
        .add_bond(a, b, BondOrder::Single)
        .expect("bond should be valid");
    mol.remove_bond(first_bond).expect("bond should delete");
    mol.remove_atom(a).expect("atom should delete");

    let c = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let second_bond = mol
        .add_bond(b, c, BondOrder::Double)
        .expect("new bond should be valid");

    assert_eq!(c.raw(), 2);
    assert_eq!(second_bond.raw(), 1);
    assert_eq!(mol.atom_indices().collect::<Vec<_>>(), vec![b, c]);
    assert_eq!(mol.bond_indices().collect::<Vec<_>>(), vec![second_bond]);
}
