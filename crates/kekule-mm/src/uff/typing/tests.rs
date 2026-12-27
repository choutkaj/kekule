use kekule::molecule::{BondOrder, Element, Molecule};
use kekule::smiles;
use kekule::topology::MoleculeDefinitionId;

use super::*;

/// A molecule read as written, without perception.
fn read(text: &str) -> Molecule {
    smiles::to_molecules(text).unwrap().remove(0)
}

#[test]
fn dative_bonds_count_toward_their_metal_acceptor_only() {
    // H3N-Fe: the nitrogen donates, so its valence stays three.
    let mut molecule = read("[H]N([H])([H])[Fe]");
    let bond = molecule
        .bond_between(AtomId::new(1), AtomId::new(4))
        .unwrap();
    let mut editor = molecule.to_editor();
    editor.bond_mut(bond).unwrap().set_order(BondOrder::Dative);
    molecule = editor.finish().unwrap();
    let prepared = Prepared::new(&molecule, MoleculeDefinitionId::new(0)).unwrap();
    assert_eq!(prepared.acceptors[bond.index()], Some(AtomId::new(4)));
    assert_eq!(
        bond_valence(&prepared.molecule, &prepared.acceptors, AtomId::new(1)),
        3
    );
    assert_eq!(
        bond_valence(&prepared.molecule, &prepared.acceptors, AtomId::new(4)),
        1
    );
    assert_eq!(
        prepared.molecule.atom(AtomId::new(4)).unwrap().element(),
        Element::from_symbol("Fe").unwrap()
    );
}
