use crate::perception::aromaticity as aromaticity_api;
use crate::perception::aromaticity::AromaticityOptions;
use crate::perception::Perception;
use crate::test_fixtures::{perceive, read_smiles, ring_molecule};
use kekule_core::molecule::{BondOrder, ImplicitHydrogens};
use kekule_core::topology::Topology;
use kekule_core::topology::{AtomIndex, BondIndex};

// Defensive algorithm validation must also handle invalid internal staging;
// public insertion rejects these malformed assertions before allocating a slot.
fn aromatic_atom(perception: &Perception, atom: AtomIndex) -> bool {
    perception
        .aromaticity()
        .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
        == Some(true)
}

fn aromatic_bond(perception: &Perception, bond: BondIndex) -> bool {
    perception
        .aromaticity()
        .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
        == Some(true)
}

fn fully_perceived_aromatic_stereo_fixture() -> (Topology, Perception) {
    let molecule = read_smiles("c1ccccc1[C@H](F)Cl").expect("aromatic stereo fixture should parse");
    let mut perception = perceive(&molecule).expect("default perception should succeed");
    let report = crate::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
        .expect("CIP assignment should succeed");
    assert!(!report.assigned.is_empty());
    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
    assert!(perception.cip().is_some());
    (molecule, perception)
}

#[test]
fn implicit_hydrogen_update_preserves_rings_and_rebuilds_downstream_sections() {
    let (molecule, mut perception) = fully_perceived_aromatic_stereo_fixture();
    let rings = perception.rings().expect("installed rings").clone();
    let atom = AtomIndex::new(0);
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(atom)),
        Some(1)
    );

    perception.set_inferred_hydrogens(atom, 0);

    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(atom)),
        Some(0)
    );
    assert_eq!(perception.rings(), Some(&rings));
    assert!(perception.aromaticity().is_none());
    assert!(perception.cip().is_none());

    aromaticity_api::perceive_aromaticity(
        &molecule,
        &mut perception,
        &AromaticityOptions::default(),
    )
    .expect("aromaticity should rebuild from retained valence and rings");
    assert!(perception.aromaticity().is_some());
    assert!(perception.cip().is_none());
    crate::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
        .expect("CIP should rebuild after aromaticity");
    assert!(perception.cip().is_some());
    assert!(perception
        .cip()
        .is_some_and(|cip| cip.cip_descriptors().len() != 0));
    assert_eq!(perception.rings(), Some(&rings));
}

#[test]
fn aromaticity_supports_explicit_nitrogen_lone_pair_donor_ring() {
    let (mut pyrrole_like, atoms, bonds) = ring_molecule(
        &["N", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::test_fixtures::edit(&mut pyrrole_like, |editor| {
        let mut nitrogen = editor
            .atom_mut(atoms[0])
            .expect("ring nitrogen should exist");
        nitrogen.set_hydrogens(ImplicitHydrogens::Fixed(1));
    });
    let mut pyrrole_like_perception = Perception::empty(&pyrrole_like);
    pyrrole_like_perception.set_inferred_hydrogens(atoms[0], 0);

    aromaticity_api::perceive_aromaticity(
        &pyrrole_like,
        &mut pyrrole_like_perception,
        &AromaticityOptions::default(),
    )
    .expect("pyrrole-like ring should be supported");

    assert!(atoms
        .iter()
        .all(|atom| aromatic_atom(&pyrrole_like_perception, *atom)));
    assert!(bonds
        .iter()
        .all(|bond| aromatic_bond(&pyrrole_like_perception, *bond)));
}

#[test]
fn aromaticity_rejects_protonated_saturated_ring_nitrogen_donor() {
    let (mut mol, atoms, bonds) = ring_molecule(
        &["N", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::test_fixtures::edit(&mut mol, |editor| {
        let mut nitrogen = editor.atom_mut(atoms[0]).expect("ring atom exists");
        nitrogen.set_formal_charge(1);
        nitrogen.set_hydrogens(ImplicitHydrogens::Fixed(1));
    });
    let mut perception = Perception::empty(&mol);
    perception.set_inferred_hydrogens(atoms[0], 0);

    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("protonated saturated ring nitrogen should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&perception, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&perception, *bond)));
}

#[test]
fn aromaticity_accepts_cyclopropenyl_cation_two_electron_ring() {
    let (mut mol, atoms, bonds) = ring_molecule(
        &["C", "C", "C"],
        &[BondOrder::Single, BondOrder::Double, BondOrder::Single],
    );
    crate::test_fixtures::edit(&mut mol, |editor| {
        let mut cation = editor.atom_mut(atoms[0]).expect("ring atom exists");
        cation.set_formal_charge(1);
        cation.set_hydrogens(ImplicitHydrogens::Fixed(1));
    });
    let mut perception = Perception::empty(&mol);
    perception.set_inferred_hydrogens(atoms[0], 0);

    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("cyclopropenyl cation should be supported");

    assert!(atoms.iter().all(|atom| aromatic_atom(&perception, *atom)));
    assert!(bonds.iter().all(|bond| aromatic_bond(&perception, *bond)));
}

#[test]
fn aromaticity_requires_every_atom_to_be_candidate_before_huckel_count() {
    let (mut mol, atoms, bonds) = ring_molecule(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    crate::test_fixtures::edit(&mut mol, |editor| {
        let mut saturated = editor.atom_mut(atoms[0]).expect("ring atom exists");
        saturated.set_hydrogens(ImplicitHydrogens::Fixed(2));
    });
    let mut perception = Perception::empty(&mol);
    perception.set_inferred_hydrogens(atoms[0], 0);

    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("over-valent candidate rejection should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&perception, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&perception, *bond)));
}

#[test]
fn aromaticity_clears_existing_flags_before_assignment() {
    let (mol, atoms, bonds) =
        ring_molecule(&["C", "C", "C", "C", "C", "C"], &[BondOrder::Single; 6]);
    let mut perception = Perception::empty(&mol);
    perception.begin_aromaticity();
    for atom in &atoms {
        perception.set_atom_aromatic(*atom, true);
    }
    for bond in &bonds {
        perception.set_bond_aromatic(*bond, true);
    }

    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("cyclohexane should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&perception, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&perception, *bond)));
}
