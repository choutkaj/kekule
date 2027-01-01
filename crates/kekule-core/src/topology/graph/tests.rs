use crate::molecule::BondOrder;
use crate::test_fixtures::{carbon, oxygen};
use crate::topology::AtomIndex;

#[test]
fn atom_insertion_assigns_stable_typed_ids() {
    let mut mol = crate::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(oxygen()).expect("atom identifier capacity");

    assert_eq!(a.raw(), 0);
    assert_eq!(b.raw(), 1);
    assert_eq!(mol.atom_count(), 2);
    assert_eq!(
        mol.atom(a).expect("first atom exists").element.symbol(),
        "C"
    );
    assert_eq!(
        mol.atom(b).expect("second atom exists").element.symbol(),
        "O"
    );
    assert_eq!(mol.atom_indices().collect::<Vec<_>>(), vec![a, b]);
}

#[test]
fn bond_deletion_preserves_remaining_ids_and_counts() {
    let mut mol = crate::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let first = mol
        .add_bond(a, b, BondOrder::Single)
        .expect("first bond should be valid");
    let second = mol
        .add_bond(b, c, BondOrder::Double)
        .expect("second bond should be valid");

    let removed = mol.remove_bond(first).expect("first bond should delete");

    assert_eq!(removed.a(), a);
    assert_eq!(mol.bond_count(), 1);
    assert_eq!(mol.bond(first), None);
    assert_eq!(
        mol.bond(second).expect("second bond remains").order,
        BondOrder::Double
    );
    assert_eq!(mol.bond_indices().collect::<Vec<_>>(), vec![second]);
    assert_eq!(
        mol.neighbors(b)
            .expect("middle atom exists")
            .collect::<Vec<_>>(),
        vec![c]
    );
}

#[test]
fn atom_deletion_removes_incident_bonds_and_preserves_remaining_ids() {
    let mut mol = crate::topology::TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let first = mol
        .add_bond(a, b, BondOrder::Single)
        .expect("first bond should be valid");
    let second = mol
        .add_bond(b, c, BondOrder::Double)
        .expect("second bond should be valid");

    let removed = mol.remove_atom(b).expect("middle atom should delete");

    assert_eq!(removed.element.symbol(), "C");
    assert_eq!(mol.atom_count(), 2);
    assert_eq!(mol.bond_count(), 0);
    assert_eq!(mol.atom(b), None);
    assert_eq!(
        mol.atom(a).expect("first atom remains").element.symbol(),
        "C"
    );
    assert_eq!(
        mol.atom(c).expect("third atom remains").element.symbol(),
        "O"
    );
    assert_eq!(mol.bond(first), None);
    assert_eq!(mol.bond(second), None);
    assert_eq!(mol.atom_indices().collect::<Vec<_>>(), vec![a, c]);
    assert_eq!(
        mol.neighbors(a)
            .expect("first atom exists")
            .collect::<Vec<_>>(),
        Vec::<AtomIndex>::new()
    );
}
