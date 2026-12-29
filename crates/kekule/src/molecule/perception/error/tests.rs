use super::{PerceptionError, PerceptionStep};
use crate::molecule::valence_model::ValenceViolation;
use crate::topology::{AtomIndex, BondIndex};

#[test]
fn messages_name_the_step_with_or_without_a_molecule() {
    let missing = PerceptionError::missing(PerceptionStep::Aromaticity, PerceptionStep::Rings);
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
        PerceptionError::invalid_valence(vec![exceeded(4), exceeded(7)]).to_string(),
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
    let error = PerceptionError::invalid_valence(vec![exceeded]).in_molecule(
        2,
        &[AtomIndex::new(10), AtomIndex::new(11)],
        &[],
    );
    assert_eq!(error.molecule(), Some(2));
    assert_eq!(error.violations()[0].atom(), AtomIndex::new(11));

    let rings = PerceptionError::incomplete_ring_coverage(vec![BondIndex::new(0)]).in_molecule(
        1,
        &[],
        &[BondIndex::new(7)],
    );
    assert_eq!(rings.uncovered_bonds(), [BondIndex::new(7)]);
}
