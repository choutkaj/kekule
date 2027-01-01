//! Strict and permissive valence.

use kekule_chem::perception::{valence as valence_api, Perception};
use kekule_core::molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens};
use kekule_core::topology::{AtomIndex, Topology, TopologyEditor};

use crate::support::{read_smiles, represented_molecule_snapshot};

#[test]
fn quadruple_bonds_contribute_four_to_both_endpoint_valences() {
    // RDKit 2026.03.3 UpdatePropertyCache(strict=True) assigns explicit valence
    // four and zero implicit H to both carbons connected by a QUADRUPLE bond.
    let mut editor = TopologyEditor::new();
    let carbon = Atom::new(Element::from_symbol("C").unwrap());
    let left = editor.add_atom(carbon.clone()).unwrap();
    let right = editor.add_atom(carbon).unwrap();
    let bond = editor.add_bond(left, right, BondOrder::Quadruple).unwrap();
    let molecule = editor.finish().unwrap().0;
    let mut perception = Perception::empty(&molecule);
    let represented = represented_molecule_snapshot(&molecule);

    valence_api::perceive_valence(&molecule, &mut perception, &Default::default())
        .expect("RDKit accepts valence four at each endpoint");

    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(left)),
        Some(0)
    );
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(right)),
        Some(0)
    );
    assert_eq!(molecule.bond(bond).unwrap().order(), BondOrder::Quadruple);
    assert_eq!(represented_molecule_snapshot(&molecule), represented);
}

fn isolated_valence_state(
    symbol: &str,
    formal_charge: i8,
    radical: Option<AtomRadical>,
    hydrogens: ImplicitHydrogens,
) -> (Topology, AtomIndex) {
    let mut editor = TopologyEditor::new();
    let mut atom = Atom::new(Element::from_symbol(symbol).unwrap());
    atom = atom.with_formal_charge(formal_charge);
    atom = atom.with_radical(radical);
    atom = atom.with_hydrogens(hydrogens);
    let id = editor.add_atom(atom).unwrap();
    (editor.finish().unwrap().0, id)
}

/// Builds an inference-enabled center whose hydrogens are `graph_hydrogens`
/// separate graph atoms, so they occupy valence without fixing its count.
fn valence_state_with_graph_hydrogens(
    symbol: &str,
    formal_charge: i8,
    radical: Option<AtomRadical>,
    graph_hydrogens: usize,
) -> (Topology, AtomIndex) {
    let mut editor = TopologyEditor::new();
    let mut atom = Atom::new(Element::from_symbol(symbol).unwrap());
    atom = atom.with_formal_charge(formal_charge);
    atom = atom.with_radical(radical);
    let id = editor.add_atom(atom).unwrap();
    for _ in 0..graph_hydrogens {
        let hydrogen = editor
            .add_atom(Atom::new(Element::from_symbol("H").unwrap()))
            .unwrap();
        editor.add_bond(id, hydrogen, BondOrder::Single).unwrap();
    }
    (editor.finish().unwrap().0, id)
}

#[test]
fn singlet_and_triplet_two_electron_centers_have_the_same_valence_occupancy() {
    for radical in [
        AtomRadical::new(2, Some(1)),
        AtomRadical::new(2, Some(3)),
        AtomRadical::new(2, None),
    ] {
        let (molecule, atom) = isolated_valence_state("C", 0, radical, ImplicitHydrogens::Inferred);
        let mut perception = Perception::empty(&molecule);
        valence_api::perceive_valence(&molecule, &mut perception, &Default::default()).unwrap();
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            Some(2)
        );
        assert_eq!(molecule.atom(atom).unwrap().radical(), radical);
    }
}

#[test]
fn original_unrestricted_and_noble_gas_valences_do_not_gain_radical_limits() {
    for (symbol, radical) in [("Li", None), ("He", AtomRadical::new(1, Some(2)))] {
        let (molecule, atom) = valence_state_with_graph_hydrogens(symbol, 1, radical, 1);
        let mut perception = Perception::empty(&molecule);
        valence_api::perceive_valence(&molecule, &mut perception, &Default::default())
            .expect("RDKit preserves the original-element implicit-valence exemption");
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            Some(0)
        );
    }
}

#[test]
fn hypervalent_anions_mapping_to_unrestricted_elements_do_not_infer_hydrogen() {
    for symbol in ["S", "Se"] {
        let (molecule, atom) =
            isolated_valence_state(symbol, -5, None, ImplicitHydrogens::Inferred);
        let mut perception = Perception::empty(&molecule);
        valence_api::perceive_valence(&molecule, &mut perception, &Default::default()).unwrap();
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            Some(0)
        );
    }
}

#[test]
fn extreme_charge_adjustments_are_bounded_without_overflow() {
    for charge in [i8::MIN, i8::MAX] {
        let (molecule, atom) =
            isolated_valence_state("C", charge, None, ImplicitHydrogens::Inferred);
        let mut perception = Perception::empty(&molecule);
        valence_api::perceive_valence(&molecule, &mut perception, &Default::default()).unwrap();
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            Some(0)
        );
    }
}

#[test]
fn valence_accepts_aromatic_input_localized_during_interpretation() {
    let molecule = read_smiles("c1ccccc1").expect("benzene should interpret");
    let mut perception = Perception::empty(&molecule);
    assert_eq!(
        molecule
            .bonds()
            .filter(|(_, bond)| bond.order() == BondOrder::Double)
            .count(),
        3
    );
    assert_eq!(
        molecule
            .bonds()
            .filter(|(_, bond)| bond.order() == BondOrder::Single)
            .count(),
        3
    );

    valence_api::perceive_valence(&molecule, &mut perception, &Default::default())
        .expect("localized benzene valence should succeed");
    assert!(molecule.atom_indices().all(|atom| perception
        .valence()
        .and_then(|valence| valence.inferred_hydrogen_count(atom))
        == Some(1)));
}
