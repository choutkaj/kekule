//! The failures of tautomer enumeration, as [`ChemistryError`]s.

use std::error::Error;

use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_core::diagnostics::{Cancelled, LimitExceeded};
use kekule_core::topology::AtomIndex;

/// The options fix or free `atom`, which the molecule does not have.
pub(super) fn invalid_atom(atom: AtomIndex) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::MissingAtom(atom),
        format!("Cannot restrict tautomers to or from {atom}. The molecule does not have it."),
    )
}

/// The molecule's hydrogen atoms could not be read as hydrogen counts.
pub(super) fn hydrogens(error: impl Error + Send + Sync + 'static) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Hydrogens,
        "Cannot count the hydrogens of the molecule.",
    )
    .with_source(error)
}

/// Perceiving the molecule or a tautomer failed.
pub(super) fn perception(error: impl Error + Send + Sync + 'static) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Perception,
        "Cannot perceive a tautomer.",
    )
    .with_source(error)
}

/// A tautomer has no canonical SMILES, by which tautomers are compared.
pub(super) fn identity(error: impl Error + Send + Sync + 'static) -> ChemistryError {
    ChemistryError::new(ChemistryErrorKind::Identity, "Cannot compare tautomers.")
        .with_source(error)
}

/// A tautomer could not be published.
pub(super) fn publication(error: impl Error + Send + Sync + 'static) -> ChemistryError {
    ChemistryError::new(ChemistryErrorKind::Edit, "Cannot build a tautomer.").with_source(error)
}

/// Ranking the atoms of a tautomer exceeded a built-in limit.
pub(super) fn limit(limit: LimitExceeded) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Limit(limit),
        format!("Tautomer enumeration exceeded its {}.", limit.describe()),
    )
}

/// The options' cancellation stopped the enumeration.
pub(super) fn cancelled(cancelled: Cancelled) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Cancelled,
        "Tautomer enumeration stopped.",
    )
    .with_source(cancelled)
}
