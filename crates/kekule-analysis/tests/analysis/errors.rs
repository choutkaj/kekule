//! Readers of the error kinds and typed causes the analysis tests assert.

use std::error::Error;
use std::fmt::Debug;

use kekule_analysis::diagnostics::{AnalysisError, AnalysisErrorKind};

use kekule_chem::diagnostics::ChemistryError;

use kekule_core::diagnostics::{GeometryError, GeometryErrorKind};
use kekule_core::topology::BondIndex;

/// The kind of the error `result` failed with.
#[track_caller]
pub(crate) fn analysis_kind<T: Debug>(result: Result<T, AnalysisError>) -> AnalysisErrorKind {
    result.unwrap_err().kind().clone()
}

/// The kind of the error `result` failed with.
#[track_caller]
pub(crate) fn geometry_kind<T: Debug>(result: Result<T, GeometryError>) -> GeometryErrorKind {
    result.unwrap_err().kind().clone()
}

/// The typed cause `error.source()` holds.
#[track_caller]
pub(crate) fn cause<E: Error + Clone + 'static>(error: &(dyn Error + 'static)) -> E {
    error
        .source()
        .unwrap_or_else(|| panic!("{error:?} has no source"))
        .downcast_ref::<E>()
        .unwrap_or_else(|| panic!("the source of {error:?} has another type"))
        .clone()
}

/// The failure of collection item `index`, which `error` reports.
#[track_caller]
pub(crate) fn item_cause(error: &AnalysisError, index: usize) -> AnalysisError {
    assert_eq!(error.kind(), &AnalysisErrorKind::Item { index });
    assert_eq!(
        error.to_string(),
        format!("Cannot align structure {index}.")
    );
    cause(error)
}

/// The failure of collection item `index` that `result` failed with.
#[track_caller]
pub(crate) fn item_failure<T: Debug>(
    result: Result<T, AnalysisError>,
    index: usize,
) -> AnalysisError {
    item_cause(&result.unwrap_err(), index)
}

/// Asserts that `result` failed with `kind` and the message `text`.
#[track_caller]
pub(crate) fn assert_analysis_error<T: Debug>(
    result: Result<T, AnalysisError>,
    kind: AnalysisErrorKind,
    text: &str,
) {
    let error = result.unwrap_err();
    assert_eq!(error.kind(), &kind);
    assert_eq!(error.to_string(), text);
}

/// Asserts that `result` failed with `kind` and the message `text`.
#[track_caller]
pub(crate) fn assert_geometry_error<T: Debug>(
    result: Result<T, GeometryError>,
    kind: GeometryErrorKind,
    text: &str,
) {
    let error = result.unwrap_err();
    assert_eq!(error.kind(), &kind);
    assert_eq!(error.to_string(), text);
}

/// The kind of the rejected geometry input that `result` failed with.
#[track_caller]
pub(crate) fn geometry_input_kind<T: Debug>(result: Result<T, AnalysisError>) -> GeometryErrorKind {
    match analysis_kind(result) {
        AnalysisErrorKind::Geometry(error) => error.kind().clone(),
        kind => panic!("expected a rejected geometry input, found {kind:?}"),
    }
}

/// The fit failure behind the clustering failure `result` failed with.
#[track_caller]
pub(crate) fn fit_failure<T: Debug>(result: Result<T, AnalysisError>) -> AnalysisError {
    let error = result.unwrap_err();
    assert_eq!(error.kind(), &AnalysisErrorKind::Alignment);
    assert_eq!(error.to_string(), "Cannot fit the members.");
    cause(&error)
}

/// The RMSD failure of members `first` and `second` that `result` failed
/// with.
#[track_caller]
pub(crate) fn pair_rmsd_failure<T: Debug>(
    result: Result<T, AnalysisError>,
    first: usize,
    second: usize,
) -> AnalysisError {
    let error = result.unwrap_err();
    assert_eq!(error.kind(), &AnalysisErrorKind::PairRmsd { first, second });
    assert_eq!(
        error.to_string(),
        format!("Cannot measure the RMSD of geometries {first} and {second}.")
    );
    cause(&error)
}

/// The ranking failure of `bond` behind the bond-dihedral failure
/// `result` failed with.
#[track_caller]
pub(crate) fn ranking_failure<T: Debug>(
    result: Result<T, GeometryError>,
    bond: BondIndex,
) -> ChemistryError {
    let error = result.unwrap_err();
    assert_eq!(error.kind(), &GeometryErrorKind::Ranking { bond });
    assert_eq!(
        error.to_string(),
        format!("Cannot choose the reference atoms of the dihedral of {bond}.")
    );
    cause(&error)
}
