use crate::perception::{valence as valence_api, valence::ValenceOptions};
use crate::perception::{Perception, RingMembership};
use crate::test_fixtures::{read_smiles, CanonicalizeFixture};
use kekule_core::molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens};
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Topology;
use kekule_core::topology::TopologyEditor;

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
fn hydride_explicit_valence_compatibility_does_not_override_implicit_valence_rules() {
    for ((molecule, atom), succeeds) in [
        (
            isolated_valence_state("H", -1, None, ImplicitHydrogens::Fixed(2)),
            true,
        ),
        (valence_state_with_graph_hydrogens("H", -1, None, 2), false),
    ] {
        let mut perception = Perception::empty(&molecule);
        let result = valence_api::perceive_valence(&molecule, &mut perception, &Default::default());
        assert_eq!(result.is_ok(), succeeds);
        valence_api::perceive_valence(
            &molecule,
            &mut perception,
            &ValenceOptions {
                validation: crate::perception::ValenceValidation::Permissive,
                ..ValenceOptions::default()
            },
        )
        .unwrap();
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            Some(0)
        );
    }
}

#[test]
fn localized_aromatic_valence_replaces_previous_valence_transactionally() {
    let molecule = read_smiles("c1ccccc1").expect("benzene should interpret");
    let mut perception = Perception::empty(&molecule);
    let atom_ids = molecule.atom_indices().collect::<Vec<_>>();
    let bond_ids = molecule.bond_indices().collect::<Vec<_>>();
    perception.install_valence(atom_ids.iter().copied().map(|atom| (atom, 2)).collect());
    perception.install_ring_membership(RingMembership::from_flags(
        vec![true; atom_ids.len()],
        vec![true; bond_ids.len()],
    ));
    perception.begin_aromaticity();
    for &atom in &atom_ids {
        perception.set_atom_aromatic(atom, true);
    }
    for bond in bond_ids {
        perception.set_bond_aromatic(bond, true);
    }
    valence_api::perceive_valence(
        &molecule,
        &mut perception,
        &ValenceOptions {
            validation: crate::perception::ValenceValidation::Permissive,
            ..ValenceOptions::default()
        },
    )
    .expect("localized aromatic valence can be recomputed");

    assert!(molecule.atom_indices().all(|atom| perception
        .valence()
        .and_then(|valence| valence.inferred_hydrogen_count(atom))
        == Some(1)));
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_none());
}

#[test]
fn valence_ignores_preinstalled_semantic_aromaticity() {
    let mut without_aromaticity = read_smiles("c1ccccc1").expect("benzene should parse");
    without_aromaticity
        .canonicalize_fixture()
        .expect("benzene should normalize");
    let with_aromaticity = without_aromaticity.clone();
    let mut without_perception = Perception::empty(&without_aromaticity);
    let aromatic_atoms = with_aromaticity.atom_indices().collect::<Vec<_>>();
    let aromatic_bonds = with_aromaticity.bond_indices().collect::<Vec<_>>();
    let mut with_perception = Perception {
        aromaticity: Some(crate::perception::AromaticityPerception {
            atoms: aromatic_atoms.into_iter().collect(),
            bonds: aromatic_bonds.into_iter().collect(),
        }),
        ..Perception::empty(&with_aromaticity)
    };

    valence_api::perceive_valence(
        &without_aromaticity,
        &mut without_perception,
        &Default::default(),
    )
    .expect("valence without aromaticity");
    valence_api::perceive_valence(&with_aromaticity, &mut with_perception, &Default::default())
        .expect("valence with preinstalled aromaticity");

    let without = without_aromaticity
        .atom_indices()
        .map(|atom| {
            without_perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom))
        })
        .collect::<Vec<_>>();
    let with = with_aromaticity
        .atom_indices()
        .map(|atom| {
            with_perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom))
        })
        .collect::<Vec<_>>();
    assert_eq!(with, without);
    assert_eq!(with, vec![Some(1); 6]);
}

#[test]
fn explicit_valence_counts_localized_bonds_and_no_dative_ones() {
    let molecule = crate::smiles::read("C[CH2]O").unwrap();
    assert_eq!(super::explicit_valence(&molecule, AtomIndex::new(0)), 1);
    assert_eq!(super::explicit_valence(&molecule, AtomIndex::new(1)), 2);
    assert_eq!(super::explicit_valence(&molecule, AtomIndex::new(2)), 1);
    let mut editor = TopologyEditor::new();
    let mut nitrogen = Atom::new(Element::from_symbol("N").unwrap());
    nitrogen = nitrogen.with_hydrogens(ImplicitHydrogens::Fixed(3));
    let left = editor.add_atom(nitrogen).unwrap();
    let right = editor
        .add_atom(Atom::new(Element::from_symbol("Cu").unwrap()))
        .unwrap();
    editor.add_bond(left, right, BondOrder::Dative).unwrap();
    let molecule = editor.finish().unwrap().0;
    assert_eq!(super::explicit_valence(&molecule, AtomIndex::new(0)), 0);
    assert_eq!(super::explicit_valence(&molecule, AtomIndex::new(1)), 0);
}
