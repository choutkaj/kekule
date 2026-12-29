use super::{PerceptionError, PerceptionErrorKind as Kind};
use crate::molecule::valence_model::ValenceViolation;
use crate::topology::AtomIndex;

#[test]
fn messages_name_the_step_with_or_without_a_definition() {
    let fixed = PerceptionError::install(Kind::InferredHydrogensOnFixedAtom(AtomIndex::new(2)));
    assert_eq!(
        fixed.clone().to_string(),
        "Cannot install perception because perception infers hydrogens on atom 2. \
         Its implicit hydrogen count is fixed."
    );
    assert_eq!(
        fixed.in_definition_raw(3).to_string(),
        "Cannot install perception in molecule definition 3 because perception infers \
         hydrogens on atom 2. Its implicit hydrogen count is fixed."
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
    assert_eq!(
        PerceptionError::install(Kind::RingAtomMissingFromBasis(AtomIndex::new(3))).to_string(),
        "Cannot install perception because atom 3 is marked as a ring atom and is in no \
         installed ring."
    );
}
