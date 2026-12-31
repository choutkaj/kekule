use kekule_chem::smiles;
use kekule_core::molecule::{BondOrder, Element};

use super::*;

/// A topology read as written, without perception.
fn read(text: &str) -> Topology {
    smiles::read(text, &Default::default()).unwrap().topology
}

#[test]
fn dative_bonds_count_toward_their_metal_acceptor_only() {
    // H3N-Fe: the nitrogen donates, so its valence stays three.
    let mut molecule = read("[H]N([H])([H])[Fe]");
    let bond = molecule
        .bond_between(AtomIndex::new(1), AtomIndex::new(4))
        .unwrap();
    let mut editor = molecule.into_editor();
    editor.set_bond_order(bond, BondOrder::Dative).unwrap();
    molecule = editor.finish().unwrap().0;
    let prepared = Prepared::new(molecule.molecule(0).unwrap()).unwrap();
    assert_eq!(prepared.acceptors[bond.index()], Some(AtomIndex::new(4)));
    assert_eq!(
        bond_valence(&prepared.molecule, &prepared.acceptors, AtomIndex::new(1)),
        3
    );
    assert_eq!(
        bond_valence(&prepared.molecule, &prepared.acceptors, AtomIndex::new(4)),
        1
    );
    assert_eq!(
        prepared.molecule.atom(AtomIndex::new(4)).unwrap().element(),
        Element::from_symbol("Fe").unwrap()
    );
}
