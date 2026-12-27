//! What a TRR stream carries: its format and the fields of its frames.

use super::super::metadata::{FieldAvailability, TrajectoryFieldAvailability};
use crate::traj::TrajectoryFormat;

/// The format of this codec's streams.
pub(super) const FORMAT: TrajectoryFormat = TrajectoryFormat::Trr;

/// What a TRR frame carries; its only property is the lambda.
pub(in crate::traj::io) const FIELDS: TrajectoryFieldAvailability = TrajectoryFieldAvailability {
    positions: FieldAvailability::Required,
    cell: FieldAvailability::Optional,
    velocities: FieldAvailability::Optional,
    forces: FieldAvailability::Optional,
    time: FieldAvailability::Required,
    step: FieldAvailability::Required,
    properties: FieldAvailability::Optional,
};
