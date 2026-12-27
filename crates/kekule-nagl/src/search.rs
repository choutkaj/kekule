//! Bounded substructure searches, with the bounds and failure mapping of
//! `kekule-mm`'s OpenFF SMIRKS assignment.
use crate::{Error, ErrorKind};
use kekule::substructure::{SubstructureMatchError, SubstructureMatchOptions, TaggedMatchError};

/// A failure to match the tagged pattern that `pattern` names, such as
/// `the normalization rule "..."`: an exceeded search bound is a resource
/// limit, any other matching failure an underlying chemistry failure, and
/// invalid tags a defect of the model's rules.
pub(crate) fn matching(pattern: &str, error: TaggedMatchError) -> Error {
    let (kind, limit) = match error {
        TaggedMatchError::Match(SubstructureMatchError::LimitExceeded { limit, .. }) => {
            (ErrorKind::ResourceLimit, Some(limit))
        }
        TaggedMatchError::Match(_) => (ErrorKind::Chemistry, None),
        _ => (ErrorKind::Model, None),
    };
    let error = Error::caused(
        kind,
        format!("Cannot match the SMIRKS pattern of {pattern}."),
        error,
    );
    match limit {
        Some(limit) => error.with_limit(limit),
        None => error,
    }
}

/// Search bounds for one pattern on a molecule of `atoms` atoms.
///
/// Every bound grows linearly with the molecule, so no molecule is too large
/// to charge; the floors and per-atom factors only stop a pathological
/// pattern.
pub(crate) fn options(atoms: usize) -> SubstructureMatchOptions {
    SubstructureMatchOptions::default()
        .with_max_matches(1_000_000_usize.max(atoms.saturating_mul(64)))
        .expect("search bounds are positive")
        .with_max_search_states(10_000_000_usize.max(atoms.saturating_mul(1_000)))
        .expect("search bounds are positive")
        .with_max_candidate_pairs(16_000_000_usize.max(atoms.saturating_mul(64)))
        .expect("search bounds are positive")
        .with_uniquify(false)
}
