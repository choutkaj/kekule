//! Bounded substructure searches, with the bounds and failure mapping of
//! `kekule-mm`'s OpenFF SMIRKS assignment.
use crate::{Error, ErrorKind};
use kekule_chem::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_chem::substructure::SubstructureMatchOptions;

/// A failure to match the tagged pattern that `pattern` names, such as
/// `the normalization rule "..."`: an exceeded search bound is a resource
/// limit, any other matching failure an underlying chemistry failure, and
/// invalid tags a defect of the model's rules.
pub(crate) fn matching(pattern: &str, error: ChemistryError) -> Error {
    let kind = match error.kind() {
        ChemistryErrorKind::SubstructureLimit { limit, .. } => ErrorKind::Limit(*limit),
        ChemistryErrorKind::MissingTags
        | ChemistryErrorKind::ZeroTag
        | ChemistryErrorKind::DuplicateTag(_) => ErrorKind::Model,
        _ => ErrorKind::Chemistry,
    };
    Error::caused(
        kind,
        format!("Cannot match the SMIRKS pattern of {pattern}."),
        error,
    )
}

/// Search bounds for one pattern on a molecule of `atoms` atoms.
///
/// Every bound grows linearly with the molecule, so no molecule is too large
/// to charge; the floors and per-atom factors only stop a pathological
/// pattern.
pub(crate) fn options(atoms: usize) -> SubstructureMatchOptions {
    SubstructureMatchOptions {
        max_matches: 1_000_000_usize.max(atoms.saturating_mul(64)),
        max_search_states: 10_000_000_usize.max(atoms.saturating_mul(1_000)),
        max_candidate_pairs: 16_000_000_usize.max(atoms.saturating_mul(64)),
        uniquify: false,
        ..SubstructureMatchOptions::default()
    }
}
