use kekule::molecule::{BondOrder, Element, Molecule};
use kekule::smiles;
use kekule::topology::MoleculeDefinitionId;

use super::*;

/// A molecule read as written, without perception, so hypervalent forms
/// that Kekule's valence model rejects reach preparation.
fn read(text: &str) -> Molecule {
    smiles::to_molecules(text).unwrap().remove(0)
}

fn prepared(molecule: &Molecule) -> Prepared {
    prepare(molecule, MoleculeDefinitionId::new(0)).unwrap()
}

/// Formal charges by atom, and the orders of bonds whose order changed.
fn changes(source: &Molecule, prepared: &Prepared) -> (Vec<i8>, Vec<(usize, BondOrder)>) {
    let charges = prepared
        .molecule
        .atoms()
        .map(|(_, atom)| atom.formal_charge())
        .collect();
    let orders = source
        .bonds()
        .zip(prepared.molecule.bonds())
        .filter(|((_, before), (_, after))| before.order() != after.order())
        .map(|((id, _), (_, after))| (id.index(), after.order()))
        .collect();
    (charges, orders)
}

#[test]
fn pentavalent_nitrogen_oxides_and_azides_are_charge_separated() {
    // H0 C1 H2 H3 N4 (=O5) =O6.
    let nitro = read("[H]C([H])([H])N(=O)=O");
    let (charges, orders) = changes(&nitro, &prepared(&nitro));
    assert_eq!(charges, [0, 0, 0, 0, 1, -1, 0]);
    assert_eq!(orders, [(4, BondOrder::Single)]);
    // H0 C1 H2 H3 N4 =N5 #N6: the central nitrogen separates its triple
    // bond's charge.
    let azide = read("[H]C([H])([H])N=N#N");
    let (charges, orders) = changes(&azide, &prepared(&azide));
    assert_eq!(charges, [0, 0, 0, 0, 0, 1, -1]);
    assert_eq!(orders, [(5, BondOrder::Double)]);
}

#[test]
fn phosphorus_ylide_oxides_are_charge_separated() {
    // H0 C1 H2 H3 P4 (=O5) =C6: the oxygen takes the charge and the ylide
    // bond stays double.
    let ylide = read("[H]C([H])([H])P(=O)=C([H])[H]");
    let (charges, orders) = changes(&ylide, &prepared(&ylide));
    assert_eq!(charges[4..6], [1, -1]);
    assert_eq!(orders, [(4, BondOrder::Single)]);
    // An already separated or ordinary molecule is untouched.
    let water = read("[H]O[H]");
    assert_eq!(prepared(&water).molecule, {
        let mut water = water.clone();
        water.perceive().unwrap();
        water
    });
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
    let prepared = prepared(&molecule);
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

#[test]
fn a_nitrogen_is_charge_separated_once() {
    // O0=N1#N2: separating N=O leaves nitrous oxide, [O-][N+]#N, neutral and
    // with no hydrogens to add.
    let molecule = read("O=N#N");
    let (charges, orders) = changes(&molecule, &prepared(&molecule));
    assert_eq!(charges, [-1, 1, 0]);
    assert_eq!(orders, [(0, BondOrder::Single)]);
}
