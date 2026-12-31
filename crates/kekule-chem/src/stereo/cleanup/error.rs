//! The failures of stereo perception, CIP ranking and assignment, and
//! coordinate stereo, as [`ChemistryError`]s.

use std::error::Error;

use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use crate::stereo::cip::CipAssignmentFailure;
use kekule_core::diagnostics::{LimitExceeded, Resource};

/// A configured bound of
/// [`StereoSearchOptions`](crate::stereo::StereoSearchOptions) is zero.
pub(crate) fn invalid_limit(resource: Resource, limit: usize) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::InvalidOption,
        format!("The stereo search limit on {resource} is {limit}. Set a positive limit."),
    )
}

/// A stereo search or a CIP ranking exceeded `limit`.
pub(crate) fn limit_exceeded(limit: LimitExceeded) -> ChemistryError {
    let message = match limit.resource() {
        Resource::DigraphDepth | Resource::DigraphNodes => {
            format!("CIP ranking exceeded its {}.", limit.describe())
        }
        _ => format!("The stereo search exceeded its {}.", limit.describe()),
    };
    ChemistryError::new(ChemistryErrorKind::Limit(limit), message)
}

/// Perceiving the analysed molecule failed with `error`.
pub(crate) fn perception(error: impl Error + Send + Sync + 'static) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Perception,
        "Cannot perceive the molecule for stereo.",
    )
    .with_source(error)
}

/// The represented stereo is invalid; `error` lists the violations.
pub(crate) fn invalid_stereo(error: impl Error + Send + Sync + 'static) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::InvalidStereo,
        "The represented stereo is invalid.",
    )
    .with_source(error)
}

/// CIP ranking cannot order the ligands.
pub(crate) fn unresolved_priority() -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::UnresolvedPriority,
        "CIP ranking cannot order the ligands.",
    )
}

/// CIP assignment failed with `failures`; the message is the first.
pub(crate) fn cip_assignment(failures: Vec<CipAssignmentFailure>) -> ChemistryError {
    let message = match failures.first() {
        None => "Cannot assign CIP descriptors.".to_owned(),
        Some(failure) => failure.to_string(),
    };
    ChemistryError::new(ChemistryErrorKind::CipAssignment(failures), message)
}

/// Adding a stereo element perceived from coordinates failed with `error`.
pub(crate) fn could_not_create_element(
    error: impl Error + Send + Sync + 'static,
) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Edit,
        "Cannot add a stereo element perceived from coordinates.",
    )
    .with_source(error)
}

/// Finishing the topology a stereo operation edited failed with `error`.
pub(crate) fn could_not_finish(error: impl Error + Send + Sync + 'static) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Edit,
        "Cannot finish the topology with its new stereo.",
    )
    .with_source(error)
}
