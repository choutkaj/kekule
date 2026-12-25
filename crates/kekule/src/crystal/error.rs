//! The failures of crystal symmetry.

use std::fmt;

use crate::diagnostics::{Cancelled, LimitExceeded, TopologyMismatch};
use crate::math::PeriodicCellError;
use crate::structure::{StructureEditError, StructureError};
use crate::topology::SelectionError;
use crate::units::UnitError;

/// Failure to name a space group, to read a symmetry operation, to describe
/// a crystal, or to find or build its symmetry mates.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CrystalError {
    /// No tabulated setting has this name; see
    /// [the names](crate::crystal#space-group-names) that are read.
    UnknownSpaceGroup {
        /// The name, cut at 64 characters.
        name: String,
    },
    /// The text is not a symmetry operation in the notation
    /// [`SymmetryOperation`](super::SymmetryOperation) reads.
    InvalidOperation {
        /// The text, cut at 64 characters.
        text: String,
    },
    /// The operations are not the complete list of a space group: see
    /// [`SpaceGroup::from_operations`](super::SpaceGroup::from_operations).
    NotAGroup {
        /// The number of operations given.
        operations: usize,
    },
    /// The cell does not repeat along all three of its vectors, or its
    /// vectors are too nearly coplanar for fractional coordinates; a cell
    /// calculation that failed is the source.
    Cell(Option<PeriodicCellError>),
    /// An operation of the space group does not keep the cell's lengths and
    /// angles, as a fourfold axis does not in a cell with unequal a and b.
    /// A copy would then be distorted. Lengths within a thousandth of one
    /// another, and angles as near, are taken as equal.
    CellContradictsSpaceGroup {
        /// The operation's number, from one.
        operation: usize,
    },
    /// The copy names an operation the space group does not have.
    UnknownOperation {
        /// The operation's number, from one.
        operation: usize,
        /// The number of operations of the space group.
        operations: usize,
    },
    /// The text is not a symmetry copy in the notation `n_klm`.
    InvalidCopy {
        /// The text, cut at 64 characters.
        text: String,
    },
    /// The distance is not a length, or not positive and finite.
    Distance(Option<UnitError>),
    /// A point is not a length.
    Point(UnitError),
    /// More copies of the structure lie within the distance than the bound
    /// of one million, as for a cell far smaller than the distance.
    CopyLimit(LimitExceeded),
    /// The structure is not the one the symmetry mates were found for: its
    /// topology has another layout.
    TopologyMismatch(TopologyMismatch),
    /// A copy under an operation that does not keep handedness cannot be
    /// built as a structure: its stereochemistry would be that of the mirror
    /// image. The positions of such mates are still found.
    ImproperCopy {
        /// The operation's number, from one.
        operation: usize,
    },
    /// The residues or molecules of a copy could not be selected; see the
    /// source.
    Selection(SelectionError),
    /// A copy could not be taken from the structure; see the source.
    Structure(Box<StructureError>),
    /// The copies could not be published as one structure; see the source.
    Edit(Box<StructureEditError>),
    /// The run's cancellation was requested.
    Cancelled(Cancelled),
}

impl fmt::Display for CrystalError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownSpaceGroup { name } => {
                write!(formatter, "No space group setting is named {name:?}.")
            }
            Self::InvalidOperation { text } => {
                write!(formatter, "{text:?} is not a symmetry operation.")
            }
            Self::NotAGroup { operations } => write!(
                formatter,
                "The {operations} symmetry operations are not those of a space group."
            ),
            Self::Cell(_) => formatter.write_str("The cell is not that of a crystal."),
            Self::CellContradictsSpaceGroup { operation } => write!(
                formatter,
                "Symmetry operation {operation} does not keep the lengths and angles of the cell."
            ),
            Self::UnknownOperation {
                operation,
                operations,
            } => write!(
                formatter,
                "Symmetry operation {operation} does not exist. The space group has {operations}."
            ),
            Self::InvalidCopy { text } => {
                write!(
                    formatter,
                    "{text:?} is not a symmetry copy such as \"2_655\"."
                )
            }
            Self::Distance(_) => formatter.write_str("The distance is not a positive length."),
            Self::Point(_) => formatter.write_str("The point is not a length."),
            Self::CopyLimit(_) => {
                formatter.write_str("Too many copies of the structure lie within the distance.")
            }
            Self::TopologyMismatch(mismatch) => mismatch.fmt(formatter),
            Self::ImproperCopy { operation } => write!(
                formatter,
                "Symmetry operation {operation} gives a mirror image, which is not built."
            ),
            Self::Selection(_) | Self::Structure(_) | Self::Edit(_) => {
                formatter.write_str("Cannot build the structure of the symmetry mates.")
            }
            Self::Cancelled(_) => formatter.write_str("The search for symmetry mates stopped."),
        }
    }
}

impl std::error::Error for CrystalError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Cell(Some(error)) => Some(error),
            Self::Distance(Some(error)) | Self::Point(error) => Some(error),
            Self::CopyLimit(error) => Some(error),
            Self::Selection(error) => Some(error),
            Self::Structure(error) => Some(error.as_ref()),
            Self::Edit(error) => Some(error.as_ref()),
            Self::Cancelled(error) => Some(error),
            Self::UnknownSpaceGroup { .. }
            | Self::InvalidOperation { .. }
            | Self::NotAGroup { .. }
            | Self::Cell(None)
            | Self::CellContradictsSpaceGroup { .. }
            | Self::UnknownOperation { .. }
            | Self::InvalidCopy { .. }
            | Self::Distance(None)
            | Self::TopologyMismatch(_)
            | Self::ImproperCopy { .. } => None,
        }
    }
}
