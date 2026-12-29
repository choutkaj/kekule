//! The failures of [`super::StructureSet`] operations.

use crate::diagnostics::{IndexOutOfRange, LengthMismatch, TopologyMismatch};
use std::fmt;

use crate::properties::PropertyKey;
use crate::structure::StructureError;
use crate::topology::TopologyEditError;

/// Failure of a [`super::StructureSet`] operation.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StructureSetError {
    /// A constructor received no structures.
    EmptySource,
    /// A geometry index is outside the set.
    IndexOutOfRange(IndexOutOfRange),
    /// A structure's topology neither shares the others' layout
    /// ([`Topology::shares_layout`](crate::topology::Topology::shares_layout))
    /// nor equals it ([`TopologyMismatch::Structure`]).
    TopologyMismatch(TopologyMismatch),
    /// A set-wide replacement has the wrong number of geometries.
    GeometryCountMismatch(LengthMismatch),
    /// A geometry entering the set has an own property of another type or
    /// unit than the same property of the other geometries.
    PropertyTypeMismatch {
        /// The property's key.
        key: PropertyKey,
        /// The index of the geometry the value belongs to.
        geometry: usize,
    },
    /// A geometry's structural state is invalid; see the source.
    Geometry(StructureError),
    /// Projecting the topology onto a selection failed; see the source.
    Subset(TopologyEditError),
}

impl fmt::Display for StructureSetError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptySource => formatter.write_str("There are no structures to collect."),
            Self::IndexOutOfRange(error) => error.fmt(formatter),
            Self::TopologyMismatch(mismatch) => mismatch.fmt(formatter),
            Self::GeometryCountMismatch(error) => error.fmt(formatter),
            Self::PropertyTypeMismatch { key, geometry } => write!(
                formatter,
                "The property \"{key}\" of geometry {geometry} has another type or unit than in the other geometries."
            ),
            Self::Geometry(_) => formatter.write_str("A geometry is invalid."),
            Self::Subset(_) => formatter.write_str("Cannot subset the structure set."),
        }
    }
}

impl std::error::Error for StructureSetError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Geometry(error) => Some(error),
            Self::Subset(error) => Some(error),
            _ => None,
        }
    }
}

impl From<StructureError> for StructureSetError {
    fn from(error: StructureError) -> Self {
        Self::Geometry(error)
    }
}

impl From<TopologyEditError> for StructureSetError {
    fn from(error: TopologyEditError) -> Self {
        Self::Subset(error)
    }
}
