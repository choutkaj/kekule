//! The maximal chain of cumulated double bonds through a double bond.

use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::stereo::{CumulatedChain, CumulatedChainCenter};
use kekule_core::topology::Topology;
use kekule_core::topology::TopologyEditor;
use kekule_core::topology::{AtomIndex, BondIndex};

/// Carbon atoms joined by `bonds`, each stored in the direction given.
fn carbons(count: usize, bonds: &[(usize, usize, BondOrder)]) -> (Topology, Vec<AtomIndex>) {
    let mut editor = TopologyEditor::new();
    let carbon = Atom::new(Element::from_symbol("C").unwrap());
    let atoms: Vec<_> = (0..count)
        .map(|_| editor.add_atom(carbon.clone()).unwrap())
        .collect();
    for &(a, b, order) in bonds {
        editor.add_bond(atoms[a], atoms[b], order).unwrap();
    }
    (editor.finish().unwrap().0, atoms)
}

fn chain(molecule: &Topology, a: AtomIndex, b: AtomIndex) -> Option<CumulatedChain> {
    molecule.cumulated_chain(molecule.bond_between(a, b).unwrap())
}

fn double_bonds(molecule: &Topology) -> Vec<BondIndex> {
    molecule
        .bonds()
        .filter(|(_, bond)| bond.order() == BondOrder::Double)
        .map(|(id, _)| id)
        .collect()
}

use BondOrder::{Double, Single};

#[test]
fn a_double_bond_alone_is_a_chain_of_one() {
    // But-2-ene and buta-1,3-diene, whose double bonds are not cumulated.
    let (butene, atoms) = carbons(4, &[(0, 1, Single), (1, 2, Double), (2, 3, Single)]);
    let bond = butene.bond_between(atoms[1], atoms[2]).unwrap();
    let alone = butene.cumulated_chain(bond).unwrap();
    assert_eq!(alone.atoms(), [atoms[1], atoms[2]]);
    assert_eq!(alone.bonds(), [bond]);
    assert_eq!(alone.ends(), [(atoms[1], atoms[2]), (atoms[2], atoms[1])]);
    assert_eq!(alone.center(), CumulatedChainCenter::Bond(bond));

    let (diene, atoms) = carbons(4, &[(0, 1, Double), (1, 2, Single), (2, 3, Double)]);
    for (a, b) in [(0, 1), (2, 3)] {
        assert_eq!(
            chain(&diene, atoms[a], atoms[b]).unwrap().atoms(),
            [atoms[a], atoms[b]]
        );
    }
}

#[test]
fn a_bond_that_is_not_double_or_not_there_has_no_chain() {
    let (molecule, atoms) = carbons(3, &[(0, 1, Single), (1, 2, Double)]);
    assert_eq!(chain(&molecule, atoms[0], atoms[1]), None);
    assert_eq!(molecule.cumulated_chain(BondIndex::new(2)), None);
}

#[test]
fn an_even_chain_centers_on_an_atom_and_an_odd_one_on_a_bond() {
    for length in 2..=5 {
        // A methyl on the first chain atom, and the chain after it.
        let mut bonds = vec![(0, 1, Single)];
        bonds.extend((1..=length).map(|atom| (atom, atom + 1, Double)));
        let (molecule, atoms) = carbons(length + 2, &bonds);
        let doubles = double_bonds(&molecule);
        let expected = if length % 2 == 0 {
            CumulatedChainCenter::Atom(atoms[1 + length / 2])
        } else {
            CumulatedChainCenter::Bond(doubles[length / 2])
        };
        for &bond in &doubles {
            let chain = molecule.cumulated_chain(bond).unwrap();
            assert_eq!(chain.atoms(), &atoms[1..], "{length}");
            assert_eq!(chain.bonds(), doubles, "{length}");
            assert_eq!(
                chain.ends(),
                [(atoms[1], atoms[2]), (atoms[length + 1], atoms[length])],
                "{length}"
            );
            assert_eq!(chain.center(), expected, "{length}");
        }
    }
}

#[test]
fn both_directions_give_the_same_chain() {
    // The same butatriene chain, with every combination of stored directions.
    for directions in 0..8 {
        let bonds: Vec<_> = (0..3)
            .map(|at| {
                if directions & (1 << at) == 0 {
                    (at, at + 1, Double)
                } else {
                    (at + 1, at, Double)
                }
            })
            .collect();
        let (molecule, atoms) = carbons(4, &bonds);
        let middle = molecule.bond_between(atoms[1], atoms[2]).unwrap();
        for (at, bond) in double_bonds(&molecule).into_iter().enumerate() {
            let chain = molecule.cumulated_chain(bond).unwrap();
            let mut read = (chain.atoms().to_vec(), chain.bonds().to_vec(), chain.ends());
            if directions & (1 << at) != 0 {
                read.0.reverse();
                read.1.reverse();
                read.2.reverse();
            }
            assert_eq!(read.0, atoms, "{directions} {at}");
            assert_eq!(read.1, double_bonds(&molecule), "{directions} {at}");
            assert_eq!(read.2, [(atoms[0], atoms[1]), (atoms[3], atoms[2])]);
            assert_eq!(chain.center(), CumulatedChainCenter::Bond(middle));
        }
    }
}

#[test]
fn a_chain_closed_into_a_ring_is_absent() {
    // Cyclo-C6 of double bonds alone, which has no end at all.
    let ring: Vec<_> = (0..6).map(|at| (at, (at + 1) % 6, Double)).collect();
    let (molecule, _) = carbons(6, &ring);
    for bond in double_bonds(&molecule) {
        assert_eq!(molecule.cumulated_chain(bond), None);
    }

    // A ring of double bonds closed at an atom with a substituent, where
    // both ends of the chain would be that atom.
    let sulfur = kekule_chem::smiles::read("CS1(C)=C=C=C=1", &Default::default())
        .unwrap()
        .topology;
    let doubles = double_bonds(&sulfur);
    assert_eq!(doubles.len(), 4);
    for bond in doubles {
        assert_eq!(sulfur.cumulated_chain(bond), None);
    }
}

#[test]
fn a_chain_inside_a_larger_ring_has_its_ends() {
    // Cycloocta-1,2-diene.
    let molecule = kekule_chem::smiles::read("C1=C=CCCCCC1", &Default::default())
        .unwrap()
        .topology;
    let atoms: Vec<_> = molecule.atom_ids().collect();
    let chain = chain(&molecule, atoms[0], atoms[1]).unwrap();
    assert_eq!(chain.center(), CumulatedChainCenter::Atom(atoms[1]));
    let mut ends = chain.ends();
    ends.sort();
    assert_eq!(ends, [(atoms[0], atoms[1]), (atoms[2], atoms[1])]);
}
