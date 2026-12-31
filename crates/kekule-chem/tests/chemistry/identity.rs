//! Represented molecular identity: what equality compares and what perception
//! may add without changing it.

use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_core::topology::Topology;

fn one_smiles(input: &str) -> Topology {
    let topology = smiles::read(input, &Default::default())
        .expect("SMILES interprets")
        .topology;
    assert_eq!(topology.molecule_count(), 1);
    topology
}

#[test]
fn perception_is_reconstructible_and_not_part_of_represented_equality() {
    let represented = one_smiles("c1ccccc1");
    let perceived = represented.clone();
    let exported = Perception::of(&perceived).expect("benzene perceives");
    assert_ne!(exported, Perception::empty(&perceived));
    assert_eq!(perceived, represented);
    assert_eq!(
        Perception::of(&perceived).expect("benzene perceives again"),
        exported
    );
}

#[test]
fn represented_equality_ignores_adjacency_history_but_not_bond_chemistry() {
    let molecule = kekule_chem::smiles::read("CCC", &Default::default())
        .unwrap()
        .topology;
    let atoms = molecule.atom_ids().collect::<Vec<_>>();
    let bond = molecule.bond_ids().next().unwrap();
    let mut editor = molecule.edit();
    editor.set_bond_endpoints(bond, atoms[0], atoms[2]).unwrap();
    assert_ne!(editor.clone().finish().unwrap().0, molecule);
    editor.set_bond_endpoints(bond, atoms[0], atoms[1]).unwrap();
    let (rewired, _) = editor.finish().unwrap();
    assert!(molecule.atoms().eq(rewired.atoms()));
    assert!(molecule.bonds().eq(rewired.bonds()));
    assert_ne!(
        molecule
            .incident_bonds(atoms[1])
            .unwrap()
            .map(|(id, _)| id)
            .collect::<Vec<_>>(),
        rewired
            .incident_bonds(atoms[1])
            .unwrap()
            .map(|(id, _)| id)
            .collect::<Vec<_>>()
    );
    assert_eq!(molecule, rewired);
}
