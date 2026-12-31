//! A molecule's cumulated chains in a topology that repeats the molecule.

use std::sync::Arc;

use kekule_chem::smiles;
use kekule_core::stereo::CumulatedChainCenter;
use kekule_core::topology::AtomIndex;

use crate::support::ordered_topology;

#[test]
fn each_copy_of_a_unique_molecule_has_its_own_chain() {
    // Two penta-2,3-dienes of one unique molecule around a water, the atoms
    // of the whole system in reverse order.
    let diene = Arc::new(
        smiles::read("CC=C=CC", &Default::default())
            .unwrap()
            .topology,
    );
    let water = Arc::new(smiles::read("O", &Default::default()).unwrap().topology);
    let forward = [(0, 5), (1, 1), (2, 5)]
        .into_iter()
        .flat_map(|(source, atoms)| (0..atoms).map(move |atom| (source, atom)));
    let order = forward.rev().collect::<Vec<_>>();
    let topology = ordered_topology(&[Arc::clone(&diene), water, diene], &order);
    assert_eq!(topology.unique_molecules().len(), 2);
    // Molecules are ordered by their first atom: the last diene comes first.
    assert_eq!(topology.molecule_count(), 3);
    let water = topology.molecule(1).unwrap();
    assert_eq!(water.atoms(), [AtomIndex::new(5)]);

    for (molecule, expected) in [(2, [9, 8, 7]), (0, [3, 2, 1])] {
        let expected = expected.map(AtomIndex::new);
        let molecule = topology.molecule(molecule).unwrap();
        let doubles: Vec<_> = molecule
            .bonds()
            .iter()
            .filter_map(|&bond| topology.cumulated_chain(bond))
            .collect();
        assert_eq!(doubles.len(), 2);
        for chain in doubles {
            assert_eq!(chain.atoms(), expected);
            assert_eq!(
                chain.ends(),
                [(expected[0], expected[1]), (expected[2], expected[1])]
            );
            let CumulatedChainCenter::Atom(center) = chain.center() else {
                panic!("an allene centers on an atom");
            };
            assert_eq!(center, expected[1]);
        }
    }
    assert_eq!(water.bond_count(), 0);
}
