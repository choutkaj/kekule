//! What a DCD stream carries: its format and the fields of its frames.

use super::super::metadata::{FieldAvailability, TrajectoryFieldAvailability};
use crate::traj::TrajectoryFormat;

/// The format of this codec's streams.
pub(super) const FORMAT: TrajectoryFormat = TrajectoryFormat::Dcd;

/// What a DCD frame carries: a cell when the header's unit-cell flag is
/// set, and a time under [`DcdTimePolicy::HeaderDelta`].
pub(in crate::traj::io) const FIELDS: TrajectoryFieldAvailability = TrajectoryFieldAvailability {
    positions: FieldAvailability::Required,
    cell: FieldAvailability::Optional,
    velocities: FieldAvailability::Absent,
    forces: FieldAvailability::Absent,
    time: FieldAvailability::Optional,
    step: FieldAvailability::Required,
    properties: FieldAvailability::Absent,
};
