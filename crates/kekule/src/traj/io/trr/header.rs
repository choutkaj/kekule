//! The TRR frame header.

use super::super::FrameStamp;
use super::TrrScalarPrecision;

pub(super) const TRR_MAGIC: i32 = 1993;

pub(super) const TRR_VERSION: &[u8] = b"GMX_trn_file";

#[derive(Debug, Clone)]
pub(crate) struct TrrFrameHeader {
    pub(super) precision: TrrScalarPrecision,
    pub(super) atom_count: usize,
    pub(super) box_size: usize,
    pub(super) x_size: usize,
    pub(super) v_size: usize,
    pub(super) f_size: usize,
    pub(super) step: u64,
    pub(super) time: f64,
    pub(super) lambda: f64,
    pub(super) header_bytes: u64,
}

impl TrrFrameHeader {
    pub(crate) const fn precision(&self) -> TrrScalarPrecision {
        self.precision
    }

    pub(crate) const fn atom_count(&self) -> usize {
        self.atom_count
    }

    pub(crate) const fn has_cell(&self) -> bool {
        self.box_size != 0
    }

    pub(crate) const fn has_positions(&self) -> bool {
        self.x_size != 0
    }

    pub(crate) const fn has_velocities(&self) -> bool {
        self.v_size != 0
    }

    pub(crate) const fn has_forces(&self) -> bool {
        self.f_size != 0
    }

    /// The time, in picoseconds, and step the frame records.
    pub(super) const fn stamp(&self) -> FrameStamp {
        FrameStamp {
            time: Some(self.time),
            step: Some(self.step),
        }
    }
}
