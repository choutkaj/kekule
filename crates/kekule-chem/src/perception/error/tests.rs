use super::{incomplete_ring_coverage, invalid_valence, PerceptionStep};
use crate::diagnostics::ChemistryErrorKind;
use kekule_core::molecule::valence_model::ValenceViolation;
use kekule_core::topology::{AtomIndex, BondIndex};

#[test]
fn messages_name_the_step_with_or_without_a_molecule() {
    let missing = PerceptionStep::Aromaticity.missing(PerceptionStep::Rings);
    assert_eq!(
        missing.to_string(),
        "Cannot perceive aromaticity without rings. Perceive rings first."
    );
    assert_eq!(
        missing.in_molecule(3, &[], &[]).to_string(),
        "Cannot perceive aromaticity in molecule 3 without rings. Perceive rings first."
    );
    let exceeded = |atom| ValenceViolation::ValenceExceeded {
        atom: AtomIndex::new(atom),
        explicit_valence: 5,
        max_allowed: 3,
    };
    assert_eq!(
        invalid_valence(vec![exceeded(4), exceeded(7)]).to_string(),
        "Cannot perceive valence because 2 atoms have an invalid valence state. \
         Atom 4 has valence 5, more than the allowed 3."
    );
}

#[test]
fn a_molecule_failure_names_topology_atoms_and_bonds() {
    let exceeded = ValenceViolation::ValenceExceeded {
        atom: AtomIndex::new(1),
        explicit_valence: 5,
        max_allowed: 3,
    };
    let error = invalid_valence(vec![exceeded]).in_molecule(
        2,
        &[AtomIndex::new(10), AtomIndex::new(11)],
        &[],
    );
    assert_eq!(
        error.to_string(),
        "Cannot perceive valence in molecule 2. Atom 11 has valence 5, more than the allowed 3."
    );
    let ChemistryErrorKind::InvalidValence(violations) = error.kind() else {
        panic!("an invalid valence: {error}");
    };
    assert_eq!(violations[0].atom(), AtomIndex::new(11));

    let rings =
        incomplete_ring_coverage(vec![BondIndex::new(0)]).in_molecule(1, &[], &[BondIndex::new(7)]);
    assert_eq!(
        rings.kind(),
        &ChemistryErrorKind::IncompleteRingCoverage(Box::new([BondIndex::new(7)]))
    );
    assert_eq!(
        rings.to_string(),
        "Ring perception in molecule 1 missed cyclic bond 7."
    );
}

#[test]
fn transparent_wrapping_keeps_the_cause() {
    use kekule_core::diagnostics::Cancelled;
    use std::error::Error;

    // Preparation and charge assignment pass a perception failure through
    // unchanged but for its indices, as `mapped` and `in_molecule` do.
    let stopped = PerceptionStep::Rings
        .cancelled()
        .mapped(&[AtomIndex::new(4)], &[BondIndex::new(2)])
        .in_molecule(1, &[AtomIndex::new(4)], &[BondIndex::new(2)]);
    assert_eq!(stopped.kind(), &ChemistryErrorKind::Cancelled);
    assert!(stopped
        .source()
        .is_some_and(|source| source.downcast_ref::<Cancelled>().is_some()));

    let renamed = PerceptionStep::Valence
        .unknown_hydrogens(AtomIndex::new(0))
        .with_source(Cancelled)
        .mapped(&[AtomIndex::new(9)], &[]);
    assert!(matches!(
        renamed.kind(),
        ChemistryErrorKind::UnknownHydrogenCount(unknown) if unknown.atom() == AtomIndex::new(9)
    ));
    assert!(renamed
        .source()
        .is_some_and(|source| source.downcast_ref::<Cancelled>().is_some()));
}
