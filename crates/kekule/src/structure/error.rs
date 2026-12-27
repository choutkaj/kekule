//! [`StructureError`]: the one error of building, editing and validating
//! structures and geometries.

use std::fmt;

use crate::diagnostics::{CapacityExceeded, LengthMismatch};
use crate::math::PeriodicCellError;
use crate::properties::{PropertyDomain, PropertyError};
use crate::topology::editor::{EditAtomId, TopologyEditError};
use crate::topology::{HierarchyError, InstanceAtomId, TopologyBuildError, TopologySubsetError};
use crate::units::UnitError;

use super::DenseArrayError;

/// A structure or geometry cannot be built, edited or validated.
///
/// [`Structure`](super::Structure), [`Geometry`](super::Geometry), the
/// [`StructureEditor`](super::StructureEditor) and structure building fail
/// with it.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StructureError {
    /// The atom is not part of the structure's topology.
    InvalidAtomId(InstanceAtomId),
    /// Subsetting the topology failed; see the source.
    Subset(TopologySubsetError),
    /// Dense per-atom state, such as positions, is invalid. The error
    /// displays its cause and returns the cause's source.
    Positions(Box<DenseArrayError>),
    /// A position is not finite: of editor atom `atom`, or of the atom being
    /// added when `atom` is `None`.
    NonFinitePosition {
        /// The editor atom.
        atom: Option<EditAtomId>,
    },
    /// An added instance's positions do not match its molecule's atom count.
    InstancePositionCountMismatch(LengthMismatch),
    /// Bound bond property rows have the wrong length.
    BondCountMismatch(LengthMismatch),
    /// The structure or geometry cannot hold more atoms or residues.
    CapacityExceeded(CapacityExceeded),
    /// A property edit failed. The error displays its cause and returns the
    /// cause's source.
    Property(Box<PropertyError>),
    /// An imported geometry property cannot be combined with its destination
    /// table.
    AppendProperty {
        /// The table whose rows could not be appended.
        domain: PropertyDomain,
        /// The cause, also the source.
        error: Box<PropertyError>,
    },
    /// The periodic cell is invalid. The error displays its cause and returns
    /// the cause's source.
    Cell(Box<PeriodicCellError>),
    /// A periodic source cannot be imported under the destination's cell.
    IncompatibleAppendCell,
    /// A quantity could not be converted to the required unit. The error
    /// displays its cause and returns the cause's source.
    Unit(Box<UnitError>),
    /// Editing the topology failed. The error displays its cause and returns
    /// the cause's source.
    Topology(TopologyEditError),
    /// A topology edit or the topology build of a structure build failed;
    /// see the source.
    TopologyBuild(Box<TopologyBuildError>),
    /// A chain, residue or atom-site edit of a structure build failed; see
    /// the source.
    Hierarchy(HierarchyError),
}

impl fmt::Display for StructureError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidAtomId(atom) => write!(
                formatter,
                "{} is not in the structure's topology.",
                crate::diagnostics::Capitalized(atom)
            ),
            Self::Subset(_) => formatter.write_str("Cannot subset the structure's topology."),
            Self::Positions(error) => error.fmt(formatter),
            Self::NonFinitePosition { atom: Some(atom) } => {
                write!(formatter, "The position of {atom} is not finite.")
            }
            Self::NonFinitePosition { atom: None } => {
                formatter.write_str("The position of the added atom is not finite.")
            }
            Self::InstancePositionCountMismatch(error) | Self::BondCountMismatch(error) => {
                error.fmt(formatter)
            }
            Self::CapacityExceeded(error) => error.fmt(formatter),
            Self::Property(error) => error.fmt(formatter),
            Self::AppendProperty { domain, .. } => {
                write!(formatter, "Cannot append the {domain} properties.")
            }
            Self::Cell(error) => error.fmt(formatter),
            Self::IncompatibleAppendCell => formatter.write_str(
                "The appended structure has a different periodic cell. Set the destination cell or remove the source cell first.",
            ),
            Self::Unit(error) => error.fmt(formatter),
            Self::Topology(error) => error.fmt(formatter),
            Self::TopologyBuild(_) => formatter.write_str("Cannot build the topology."),
            Self::Hierarchy(_) => formatter.write_str("Cannot build the hierarchy."),
        }
    }
}

impl std::error::Error for StructureError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Subset(error) => Some(error),
            Self::Positions(error) => error.source(),
            Self::Property(error) => error.source(),
            Self::AppendProperty { error, .. } => Some(error.as_ref()),
            Self::Cell(error) => error.source(),
            Self::Unit(error) => error.source(),
            Self::Topology(error) => error.source(),
            Self::TopologyBuild(error) => Some(error.as_ref()),
            Self::Hierarchy(error) => Some(error),
            Self::InvalidAtomId(_)
            | Self::NonFinitePosition { .. }
            | Self::InstancePositionCountMismatch(_)
            | Self::BondCountMismatch(_)
            | Self::CapacityExceeded(_)
            | Self::IncompatibleAppendCell => None,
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

impl From<UnitError> for StructureError {
    fn from(error: UnitError) -> Self {
        Self::Unit(Box::new(error))
    }
}

impl From<TopologySubsetError> for StructureError {
    fn from(error: TopologySubsetError) -> Self {
        Self::Subset(error)
    }
}

impl From<TopologyEditError> for StructureError {
    fn from(error: TopologyEditError) -> Self {
        Self::Topology(error)
    }
}

impl From<TopologyBuildError> for StructureError {
    fn from(error: TopologyBuildError) -> Self {
        Self::TopologyBuild(Box::new(error))
    }
}

impl From<HierarchyError> for StructureError {
    fn from(error: HierarchyError) -> Self {
        Self::Hierarchy(error)
    }
}
