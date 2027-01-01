//! Fixture access shared by the integration test binaries.
#![allow(dead_code)]

use kekule_core::molecule::Atom;
use kekule_core::molecule::Element;
use kekule_core::topology::{AtomIndex, BondIndex};
// Test-only re-encoding of focused source fixtures. No chemistry is generated.

/// The kind and message of an edit failure: the two parts its equality
/// compares.
pub(crate) fn edit_failure(
    error: &kekule_core::diagnostics::EditError,
) -> (kekule_core::diagnostics::EditErrorKind, String) {
    (error.kind().clone(), error.to_string())
}

/// `result` with its failure as [`edit_failure`] gives it.
pub(crate) fn edit_result<T>(
    result: Result<T, kekule_core::diagnostics::EditError>,
) -> Result<T, (kekule_core::diagnostics::EditErrorKind, String)> {
    result.map_err(|error| edit_failure(&error))
}

/// An edit failure of invalid dense per-atom state (positions, velocities,
/// forces, per-atom scalars), with the message such a failure writes.
///
/// # Panics
///
/// For a kind that is not a dense-array failure.
pub(crate) fn dense_array_failure(
    kind: kekule_core::diagnostics::EditErrorKind,
) -> (kekule_core::diagnostics::EditErrorKind, String) {
    use kekule_core::diagnostics::EditErrorKind;
    let message = match &kind {
        EditErrorKind::IndexOutOfRange(error) => error.to_string(),
        EditErrorKind::LengthMismatch(error) => error.to_string(),
        EditErrorKind::NonFinite { index: Some(index) } => {
            format!("The value in row {index} is not finite.")
        }
        other => panic!("{other:?} is not a dense-array failure"),
    };
    (kind, message)
}

/// Whether `error` is a failure of invalid dense per-atom state, with the
/// message such a failure writes.
pub(crate) fn is_dense_array_failure(error: &kekule_core::diagnostics::EditError) -> bool {
    use kekule_core::diagnostics::EditErrorKind;
    matches!(
        error.kind(),
        EditErrorKind::IndexOutOfRange(_)
            | EditErrorKind::LengthMismatch(_)
            | EditErrorKind::NonFinite { index: Some(_) }
    ) && edit_failure(error) == dense_array_failure(error.kind().clone())
}

/// The typed cause of `error`, an edit failure.
///
/// # Panics
///
/// When `error` has no source or its source is not an edit failure.
pub(crate) fn edit_cause(error: &dyn std::error::Error) -> &kekule_core::diagnostics::EditError {
    error
        .source()
        .and_then(|source| source.downcast_ref())
        .expect("an edit failure as the source")
}

pub(crate) fn charged_atom(symbol: &str, formal_charge: i8) -> Atom {
    let mut atom = element_atom(symbol);
    atom = atom.with_formal_charge(formal_charge);
    atom
}

pub(crate) fn element_atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).expect("test element should be available"))
}

pub(crate) fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

pub(crate) fn oxygen() -> Atom {
    Atom::new(Element::from_symbol("O").expect("oxygen should be available"))
}

pub(crate) fn sorted_atom_ids(ids: impl IntoIterator<Item = AtomIndex>) -> Vec<AtomIndex> {
    let mut ids = ids.into_iter().collect::<Vec<_>>();
    ids.sort();
    ids
}

pub(crate) fn sorted_bond_ids(ids: impl IntoIterator<Item = BondIndex>) -> Vec<BondIndex> {
    let mut ids = ids.into_iter().collect::<Vec<_>>();
    ids.sort();
    ids
}
