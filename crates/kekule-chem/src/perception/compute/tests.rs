use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use crate::perception::{valence as valence_api, valence::ValenceOptions};
use crate::perception::{Perception, RingMembership};
use crate::test_fixtures::{charged_atom, element_atom, read_smiles};
use kekule_core::molecule::valence_model::ValenceViolation;
use kekule_core::molecule::{Atom, BondOrder, Element};

#[test]
fn valence_reports_excess_common_valence() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let c = mol
        .add_atom(Atom::new(Element::from_symbol("C").expect("C")))
        .expect("atom identifier capacity");
    for _ in 0..5 {
        let h = mol
            .add_atom(Atom::new(Element::from_symbol("H").expect("H")))
            .expect("atom identifier capacity");
        mol.add_bond(c, h, BondOrder::Single).expect("bond");
    }

    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    let error = valence_api::perceive_valence(&mol, &mut perception, &Default::default())
        .expect_err("pentavalent carbon should fail strict perception");

    assert_eq!(violations(&error).len(), 1);

    valence_api::perceive_valence(
        &mol,
        &mut perception,
        &ValenceOptions {
            validation: crate::perception::ValenceValidation::Permissive,
            ..ValenceOptions::default()
        },
    )
    .expect("permissive valence inspection should succeed");
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(c)),
        Some(0)
    );
}

#[test]
fn failed_strict_valence_perception_preserves_complete_previous_perception_state() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let carbon = mol
        .add_atom(element_atom("C"))
        .expect("atom identifier capacity");
    for _ in 0..5 {
        let hydrogen = mol
            .add_atom(element_atom("H"))
            .expect("atom identifier capacity");
        mol.add_bond(carbon, hydrogen, BondOrder::Single)
            .expect("bond");
    }
    let inferred = mol
        .atom_indices()
        .map(|atom| (atom, if atom == carbon { 2 } else { 0 }))
        .collect();
    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    perception.install_valence(inferred);
    perception.install_ring_membership(RingMembership::from_flags(
        vec![false; mol.atom_count()],
        vec![false; mol.bond_count()],
    ));
    perception.begin_aromaticity();
    let previous = perception.clone();

    let error = valence_api::perceive_valence(&mol, &mut perception, &Default::default())
        .expect_err("pentavalent carbon should fail strict perception");

    assert!(matches!(
        violations(&error),
        [ValenceViolation::ValenceExceeded { atom, .. }] if *atom == carbon
    ));
    assert_eq!(perception, previous);
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(carbon)),
        Some(2)
    );
}

#[test]
fn valence_charge_adjustment_clamps_to_the_rdkit_periodic_table() {
    let mut molecule = kekule_core::topology::TopologyEditor::new();
    let carbon = molecule
        .add_atom(charged_atom("C", 7))
        .expect("atom identifier capacity");

    let molecule = molecule.into_unchecked();
    let mut perception = Perception::empty(&molecule);
    valence_api::perceive_valence(&molecule, &mut perception, &Default::default())
        .expect("RDKit UpdatePropertyCache clamps the effective atomic number even when strict");
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(carbon)),
        Some(0)
    );

    valence_api::perceive_valence(
        &molecule,
        &mut perception,
        &ValenceOptions {
            validation: crate::perception::ValenceValidation::Permissive,
            ..ValenceOptions::default()
        },
    )
    .expect("permissive inspection should install");
    assert!(perception.valence().is_some());
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(carbon)),
        Some(0)
    );
}

#[test]
fn complete_ring_set_rejects_fallbacks() {
    use super::complete_ring_set;
    use crate::perception::{RingBasisState, RingPerception};

    let perceived = read_smiles("c1ccccc1O").expect("smiles should parse");
    let perception = Perception::perceive(&perceived).expect("phenol perception");
    assert!(complete_ring_set(&perception).is_some());

    let rings = perception.rings().expect("rings perceived");
    let mut fallback = Perception::empty(&perceived);
    fallback.rings = Some(RingPerception {
        membership: rings.membership().clone(),
        basis: Some(RingBasisState::with_depth_first_fallback(
            rings.ring_set().expect("ring set perceived").clone(),
        )),
    });
    assert!(complete_ring_set(&fallback).is_none());
}

/// The valence violations an error reports, or none.
fn violations(error: &ChemistryError) -> &[ValenceViolation] {
    match error.kind() {
        ChemistryErrorKind::InvalidValence(violations) => violations,
        _ => &[],
    }
}
