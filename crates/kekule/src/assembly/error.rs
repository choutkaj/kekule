//! Why an assembly could not be built.
use std::fmt;

use crate::diagnostics::Cancelled;
use crate::structure::StructureError;
use crate::topology::SelectionError;

/// Why an assembly could not be built from a structure.
#[non_exhaustive]
#[derive(Debug)]
pub enum AssemblyError {
    /// None of the chains the assembly lists has atoms in the structure, as
    /// when the structure is not the one the report was read with.
    NoAtoms {
        /// The assembly.
        assembly: String,
    },
    /// Two copies of one chain would take the same identifiers: the source
    /// lists the chain twice under one operation, or under two identity
    /// operations.
    RepeatedCopy {
        /// The assembly.
        assembly: String,
        /// The repeated chain identifier.
        chain: String,
    },
    /// The cancellation stopped the build.
    Cancelled {
        /// The assembly.
        assembly: String,
        /// The cancellation.
        source: Cancelled,
    },
    /// The structure's chains could not be selected.
    Selection {
        /// The assembly.
        assembly: String,
        /// The selection failure.
        source: SelectionError,
    },
    /// The structure's chains could not be taken apart from the rest.
    Structure {
        /// The assembly.
        assembly: String,
        /// The subset failure.
        source: StructureError,
    },
    /// The copies could not be appended or published.
    Edit {
        /// The assembly.
        assembly: String,
        /// The edit failure.
        source: StructureError,
    },
}

impl fmt::Display for AssemblyError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoAtoms { assembly } => write!(
                formatter,
                "Assembly {assembly:?} copies no atoms. The structure has none of its chains."
            ),
            Self::RepeatedCopy { assembly, chain } => write!(
                formatter,
                "Assembly {assembly:?} places two copies named chain {chain:?}."
            ),
            Self::Cancelled { assembly, .. }
            | Self::Selection { assembly, .. }
            | Self::Structure { assembly, .. }
            | Self::Edit { assembly, .. } => {
                write!(formatter, "Cannot build assembly {assembly:?}.")
            }
        }
    }
}

impl std::error::Error for AssemblyError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::NoAtoms { .. } | Self::RepeatedCopy { .. } => None,
            Self::Cancelled { source, .. } => Some(source),
            Self::Selection { source, .. } => Some(source),
            Self::Structure { source, .. } => Some(source),
            Self::Edit { source, .. } => Some(source),
        }
    }
}
