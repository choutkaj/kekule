//! Atom and bond edits of a topology draft.

use kekule_core::diagnostics::EditError;
use kekule_core::molecule::BondOrder;
use kekule_core::topology::{AtomIndex, BondIndex};

use crate::support::{carbon, charged_atom, oxygen, sorted_atom_ids, sorted_bond_ids};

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

#[test]
fn empty_molecule_has_no_atoms_or_bonds() {
    let mol = kekule_core::topology::TopologyEditor::new();

    assert_eq!(mol.atom_count(), 0);
    assert_eq!(mol.bond_count(), 0);
    assert_eq!(mol.formal_charge(), 0);
    assert!(mol.atoms().next().is_none());
    assert!(mol.bonds().next().is_none());
}

#[test]
fn invalid_atom_ids_are_rejected() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let atom = mol.add_atom(carbon()).expect("atom identifier capacity");

    assert!(mol.atom(AtomIndex::new(99)).is_none());
    mol.remove_atom(atom).expect("atom should delete");
    assert!(mol.atom(atom).is_none());
    assert_eq!(
        mol.add_bond(atom, AtomIndex::new(99), BondOrder::Single)
            .expect_err("deleted endpoint should fail"),
        EditError::missing_atom(atom)
    );
}

#[test]
fn invalid_bond_ids_are_rejected() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let bond = mol
        .add_bond(a, b, BondOrder::Single)
        .expect("bond should be valid");

    assert!(mol.bond(BondIndex::new(99)).is_none());
    mol.remove_bond(bond).expect("bond should delete");
    assert!(mol.bond(bond).is_none());
    assert_eq!(
        mol.remove_bond(bond)
            .expect_err("deleting bond twice should fail"),
        EditError::missing_bond(bond)
    );
}

#[test]
fn self_bonds_are_rejected() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let atom = mol.add_atom(carbon()).expect("atom identifier capacity");

    let err = mol
        .add_bond(atom, atom, BondOrder::Single)
        .expect_err("self-bond should fail");
    assert_eq!(err, EditError::self_bond(atom));
}

#[test]
fn duplicate_bond_is_rejected() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    mol.add_bond(a, b, BondOrder::Single)
        .expect("first bond should be valid");

    let err = mol
        .add_bond(a, b, BondOrder::Double)
        .expect_err("duplicate should fail");
    assert_eq!(err, EditError::duplicate_bond(a, b));

    let reverse_err = mol
        .add_bond(b, a, BondOrder::Double)
        .expect_err("reverse duplicate should fail");
    assert_eq!(reverse_err, EditError::duplicate_bond(b, a));
}

#[test]
fn neighbor_iteration_reports_live_adjacent_atoms() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let isolated = mol.add_atom(carbon()).expect("atom identifier capacity");
    mol.add_bond(center, left, BondOrder::Single)
        .expect("left bond should be valid");
    mol.add_bond(center, right, BondOrder::Double)
        .expect("right bond should be valid");

    assert_eq!(
        sorted_atom_ids(mol.neighbors(center).expect("center exists")),
        vec![left, right]
    );
    assert_eq!(
        mol.neighbors(isolated)
            .expect("isolated atom exists")
            .collect::<Vec<_>>(),
        Vec::<AtomIndex>::new()
    );
    assert!(mol.neighbors(AtomIndex::new(99)).is_none());
}

#[test]
fn bond_between_finds_live_undirected_bonds() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    let bond = mol
        .add_bond(a, b, BondOrder::Single)
        .expect("bond should be valid");

    assert_eq!(mol.bond_between(a, b), Some(bond));
    assert_eq!(mol.bond_between(b, a), Some(bond));
    assert_eq!(mol.bond_between(a, c), None);
}
