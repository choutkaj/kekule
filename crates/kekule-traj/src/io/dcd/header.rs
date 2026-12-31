//! The DCD file header and the checked sizes and counts read from it.

use super::super::codec::{header_error, limit_error};
use super::{DcdEndian, FORMAT};
use kekule_core::units::Length;

/// nm in one ångström, the unit DCD stores coordinates and cells in.
pub(super) const NM_PER_ANGSTROM: f64 = Length::from_angstrom(1.0).as_nm();
/// Ångström in one nm.
pub(super) const ANGSTROM_PER_NM: f64 = Length::from_nm(1.0).as_angstrom();
use crate::trajectory::reason::Reason;
use crate::{TrajectoryIoError, TrajectoryIoOperation};

pub(super) const HEADER_BYTES: usize = 84;

pub(super) const CELL_BYTES: usize = 48;

#[derive(Debug, Clone)]
pub(crate) struct DcdHeader {
    pub(super) endian: DcdEndian,
    pub(super) declared_frames: usize,
    pub(super) start_step: u64,
    pub(super) step_interval: u64,
    pub(super) delta: f32,
    pub(super) fixed_count: usize,
    pub(super) atom_count: usize,
    pub(super) has_cell: bool,
    pub(super) charmm_version: i32,
    /// Where the header record starts.
    pub(super) header_start: u64,
    pub(super) data_start: u64,
}

impl DcdHeader {
    pub(crate) const fn declared_frames(&self) -> usize {
        self.declared_frames
    }

    pub(crate) const fn atom_count(&self) -> usize {
        self.atom_count
    }

    pub(crate) const fn has_cell(&self) -> bool {
        self.has_cell
    }

    pub(crate) fn variant(&self) -> String {
        format!(
            "CHARMM-compatible v{} {:?}{}{}",
            self.charmm_version,
            self.endian,
            if self.has_cell { " cell" } else { "" },
            if self.fixed_count > 0 {
                " fixed-atoms"
            } else {
                ""
            }
        )
    }
}

pub(super) fn checked_coordinate_bytes(
    count: usize,
    source_label: &str,
) -> Result<usize, TrajectoryIoError> {
    count.checked_mul(4).ok_or_else(|| {
        limit_error(
            FORMAT,
            TrajectoryIoOperation::ReadFrame,
            source_label,
            None,
            Reason::new("A coordinate record's size exceeds this platform's address range."),
        )
    })
}

pub(super) fn nonnegative_u64(
    value: i32,
    field: &'static str,
    source_label: &str,
) -> Result<u64, TrajectoryIoError> {
    u64::try_from(value).map_err(|_| {
        header_error(
            FORMAT,
            source_label,
            Reason::owned(format!(
                "The header field {field} is {value}. It is negative."
            )),
        )
    })
}

pub(super) fn positive_u64(
    value: i32,
    field: &'static str,
    source_label: &str,
) -> Result<u64, TrajectoryIoError> {
    if value <= 0 {
        return Err(header_error(
            FORMAT,
            source_label,
            Reason::owned(format!(
                "The header field {field} is {value}. It is not positive."
            )),
        ));
    }
    Ok(value as u64)
}

pub(super) fn nonnegative_usize(
    value: i32,
    field: &'static str,
    source_label: &str,
) -> Result<usize, TrajectoryIoError> {
    usize::try_from(value).map_err(|_| {
        header_error(
            FORMAT,
            source_label,
            Reason::owned(format!(
                "The header field {field} is {value}. It is negative."
            )),
        )
    })
}
