//! Why an assembly could not be built.
use crate::diagnostics::{AnalysisError, AnalysisErrorKind};

/// The error of assembly `assembly`, whose listed chains have no atoms in the
/// structure.
pub(super) fn no_atoms(assembly: &str) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::NoAtoms,
        format!("Assembly {assembly:?} copies no atoms. The structure has none of its chains."),
    )
}

/// The error of assembly `assembly`, which places two copies named `chain`.
pub(super) fn repeated_copy(assembly: &str, chain: &str) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::RepeatedCopy,
        format!("Assembly {assembly:?} places two copies named chain {chain:?}."),
    )
}

/// The error of assembly `assembly`, whose build was cancelled.
pub(super) fn cancelled(
    assembly: &str,
    source: impl std::error::Error + Send + Sync + 'static,
) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::Cancelled,
        format!("Cannot build assembly {assembly:?}."),
    )
    .with_source(source)
}

/// The error of assembly `assembly`, whose chains could not be selected,
/// taken apart, appended or published.
pub(super) fn build_failure(
    assembly: &str,
    source: impl std::error::Error + Send + Sync + 'static,
) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::AssemblyBuild,
        format!("Cannot build assembly {assembly:?}."),
    )
    .with_source(source)
}
