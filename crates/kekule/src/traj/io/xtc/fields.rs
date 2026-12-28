//! What a XTC stream carries: its format and the fields of its frames.

use super::super::metadata::{FieldAvailability, TrajectoryFieldAvailability};
use crate::traj::TrajectoryFormat;

/// The format of this codec's streams.
pub(super) const FORMAT: TrajectoryFormat = TrajectoryFormat::Xtc;

/// What an XTC frame carries: a cell, which a box of zeros makes absent
/// under [`ZeroBoxPolicy::NoCell`].
pub(in crate::traj::io) const FIELDS: TrajectoryFieldAvailability = TrajectoryFieldAvailability {
    positions: FieldAvailability::Required,
    cell: FieldAvailability::Required,
    velocities: FieldAvailability::Absent,
    forces: FieldAvailability::Absent,
    time: FieldAvailability::Required,
    step: FieldAvailability::Required,
    properties: FieldAvailability::Absent,
};
