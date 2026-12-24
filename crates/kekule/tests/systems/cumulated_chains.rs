//! A molecule's cumulated chains in a topology that repeats the molecule.

use kekule::smiles;
use kekule::stereo::CumulatedChainCenter;
use kekule::topology::{InstanceAtomId, Topology, TopologyAtomIndex};

#[test]
fn each_instance_of_a_definition_has_its_own_chain() {
    // Two penta-2,3-dienes of one definition around a water, the atoms of
    // the whole system in reverse order.
    let mut builder = Topology::builder();
    let diene = smiles::to_molecules("CC=C=CC").unwrap().remove(0);
    let definition = builder.add_molecule_definition(diene).unwrap();
    let first = builder.add_instance(definition).unwrap();
    let water = builder
        .add_molecule(smiles::to_molecules("O").unwrap().remove(0))
        .unwrap();
    let second = builder.add_instance(definition).unwrap();
    let forward = builder.clone().build().unwrap();
    builder
        .set_atom_order(forward.atom_ids().iter().rev().copied())
        .unwrap();
    let topology = builder.build().unwrap();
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
