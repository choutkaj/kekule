//! The failures of standardization, as [`ChemistryError`]s.

use std::error::Error;

use crate::diagnostics::{ChemistryError, ChemistryErrorKind};

/// Molecule `molecule` of the record could not be perceived; `error` says
/// why.
pub(super) fn perception(
    molecule: usize,
    error: impl Error + Send + Sync + 'static,
) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Perception,
        format!("Cannot perceive molecule {molecule}."),
    )
    .with_source(error)
}

/// Matching a rule against molecule `molecule` failed; `error` says why.
pub(super) fn matching(
    molecule: usize,
    error: impl Error + Send + Sync + 'static,
) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Match,
        format!("Cannot match the standardization rules against molecule {molecule}."),
    )
    .with_source(error)
}

/// A changed molecule `molecule` could not be published; `error` says why.
pub(super) fn publication(
    molecule: usize,
    error: impl Error + Send + Sync + 'static,
) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Edit,
        format!("Cannot build the standard form of molecule {molecule}."),
    )
    .with_source(error)
}
