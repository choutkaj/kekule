//! A molecule's cumulated chains in a topology that repeats the molecule.

use std::sync::Arc;

use kekule::smiles;
use kekule::stereo::CumulatedChainCenter;
use kekule::topology::{InstanceAtomId, MoleculeInstanceId, TopologyAtomIndex};

use crate::support::ordered_topology;

#[test]
fn each_instance_of_a_definition_has_its_own_chain() {
    // Two penta-2,3-dienes of one definition around a water, the atoms of
    // the whole system in reverse order.
    let diene = Arc::new(smiles::to_molecules("CC=C=CC").unwrap().remove(0));
    let water = Arc::new(smiles::to_molecules("O").unwrap().remove(0));
    let forward = [(0, 5), (1, 1), (2, 5)]
        .into_iter()
        .flat_map(|(instance, atoms)| (0..atoms).map(move |atom| (instance, atom)));
    let order = forward.rev().collect::<Vec<_>>();
    let topology = ordered_topology(&[Arc::clone(&diene), water, diene], &order);
    let [first, water, second] = [0, 1, 2].map(MoleculeInstanceId::new);
    assert_eq!(topology.definition_count(), 2);

    for (instance, expected) in [(first, [9, 8, 7]), (second, [3, 2, 1])] {
        let expected = expected.map(TopologyAtomIndex::new);
        let index = |atom| {
            topology
                .atom_index(InstanceAtomId::new(instance, atom))
                .unwrap()
        };
        let doubles: Vec<_> = topology
            .bonds()
            .filter(|bond| bond.id().instance() == instance)
            .filter_map(|bond| bond.instance().molecule().cumulated_chain(bond.id().bond()))
            .collect();
        assert_eq!(doubles.len(), 2);
        for chain in doubles {
            let atoms: Vec<_> = chain.atoms().iter().copied().map(index).collect();
            assert_eq!(atoms, expected);
            assert_eq!(
                chain.ends().map(|(end, inner)| (index(end), index(inner))),
                [(expected[0], expected[1]), (expected[2], expected[1])]
            );
            let CumulatedChainCenter::Atom(center) = chain.center() else {
                panic!("an allene centers on an atom");
            };
            assert_eq!(index(center), expected[1]);
        }
    }
    assert!(topology.bonds().all(|bond| bond.id().instance() != water));
}
