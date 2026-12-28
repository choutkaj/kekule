//! What a XYZ stream carries: its format and the fields of its frames.

use super::super::metadata::{FieldAvailability, TrajectoryFieldAvailability};
use crate::traj::TrajectoryFormat;

/// The format of this codec's streams.
pub(super) const FORMAT: TrajectoryFormat = TrajectoryFormat::Xyz;

/// What an XYZ frame carries: positions alone.
pub(in crate::traj::io) const FIELDS: TrajectoryFieldAvailability = TrajectoryFieldAvailability {
    positions: FieldAvailability::Required,
    cell: FieldAvailability::Absent,
    velocities: FieldAvailability::Absent,
    forces: FieldAvailability::Absent,
    time: FieldAvailability::Absent,
    step: FieldAvailability::Absent,
    properties: FieldAvailability::Absent,
};
