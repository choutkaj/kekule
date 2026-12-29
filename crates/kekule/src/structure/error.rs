//! [`StructureError`]: the one error of building, editing and validating
//! structures and geometries.

use std::fmt;

use crate::diagnostics::{CapacityExceeded, LengthMismatch};
use crate::math::PeriodicCellError;
use crate::properties::PropertyError;
use crate::topology::{AtomIndex, TopologyEditError};

use super::DenseArrayError;

/// A structure or geometry cannot be built, edited or validated.
///
/// [`Structure`](super::Structure) and [`Geometry`](super::Geometry) fail
/// with it.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StructureError {
    /// The atom is not part of the structure's topology.
    InvalidAtomId(AtomIndex),
    /// Dense per-atom state, such as positions, is invalid. The error
    /// displays its cause and returns the cause's source.
    Positions(Box<DenseArrayError>),
    /// The positions for added atoms do not match the added atom count.
    AddedPositionCountMismatch(LengthMismatch),
    /// Atoms were added to a geometry whose velocities or forces have no
    /// values for them.
    AddedAtomDynamics {
        /// The number of added atoms.
        added: usize,
    },
    /// An appended structure's periodic cell differs from the cell of the
    /// parts before it.
    IncompatibleAppendCell {
        /// The position of the source among the appended ones.
        source: usize,
    },
    /// Some appended parts with atoms have velocities or forces and others
    /// lack them.
    MixedAppendDynamics,
    /// A geometry's time is not finite.
    NonFiniteTime,
    /// Bound bond property rows have the wrong length.
    BondCountMismatch(LengthMismatch),
    /// The structure or geometry cannot hold more atoms or residues.
    CapacityExceeded(CapacityExceeded),
    /// A property edit failed. The error displays its cause and returns the
    /// cause's source.
    Property(Box<PropertyError>),
    /// The periodic cell is invalid. The error displays its cause and returns
    /// the cause's source.
    Cell(Box<PeriodicCellError>),
    /// Editing the topology failed. The error displays its cause and returns
    /// the cause's source.
    Topology(TopologyEditError),
}

impl fmt::Display for StructureError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidAtomId(atom) => write!(
                formatter,
                "{} is not in the structure's topology.",
                crate::diagnostics::Capitalized(atom)
            ),
            Self::Positions(error) => error.fmt(formatter),
            Self::NonFiniteTime => formatter.write_str("The time is not finite."),
            Self::AddedPositionCountMismatch(error) | Self::BondCountMismatch(error) => {
                error.fmt(formatter)
            }
            Self::AddedAtomDynamics { added } => write!(
                formatter,
                "The geometry has velocities or forces, which the {added} added atoms lack. Remove them before adding atoms."
            ),
            Self::IncompatibleAppendCell { source } => write!(
                formatter,
                "Appended structure {source} has another periodic cell than the structure it joins. Give both the same cell before appending."
            ),
            Self::MixedAppendDynamics => formatter.write_str(
                "Some appended structures have velocities or forces and others lack them. Remove them from every structure or give them to every one before appending.",
            ),
            Self::CapacityExceeded(error) => error.fmt(formatter),
            Self::Property(error) => error.fmt(formatter),
            Self::Cell(error) => error.fmt(formatter),
            Self::Topology(error) => error.fmt(formatter),
        }
    }
}

impl std::error::Error for StructureError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Positions(error) => error.source(),
            Self::Property(error) => error.source(),
            Self::Cell(error) => error.source(),
            Self::Topology(error) => error.source(),
            Self::InvalidAtomId(_)
            | Self::AddedPositionCountMismatch(_)
            | Self::AddedAtomDynamics { .. }
            | Self::IncompatibleAppendCell { .. }
            | Self::MixedAppendDynamics
            | Self::NonFiniteTime
            | Self::BondCountMismatch(_)
            | Self::CapacityExceeded(_) => None,
        }
    }
}

impl From<DenseArrayError> for StructureError {
    fn from(error: DenseArrayError) -> Self {
        Self::Positions(Box::new(error))
    }
}

impl From<PropertyError> for StructureError {
    fn from(error: PropertyError) -> Self {
        Self::Property(Box::new(error))
    }
}

impl From<PeriodicCellError> for StructureError {
    fn from(error: PeriodicCellError) -> Self {
        Self::Cell(Box::new(error))
    }
}

impl From<TopologyEditError> for StructureError {
    fn from(error: TopologyEditError) -> Self {
        Self::Topology(error)
    }
}
