//! The XTC frame header and the constants of its compressed layout.

use super::super::FrameStamp;
use super::{XtcMagic, FORMAT};
use crate::math::PeriodicCell;
use crate::traj::trajectory::reason::Reason;
use crate::traj::{TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation};

pub(super) const XTC_HEADER_BYTES: usize = 56;

pub(super) const XTC_COMPRESSED_PRELUDE_BYTES: usize = 32;

pub(super) const XTC_MAGIC_INTS: [i32; 73] = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 10, 12, 16, 20, 25, 32, 40, 50, 64, 80, 101, 128, 161, 203, 256,
    322, 406, 512, 645, 812, 1024, 1290, 1625, 2048, 2580, 3250, 4096, 5060, 6501, 8192, 10321,
    13003, 16384, 20642, 26007, 32768, 41285, 52015, 65536, 82570, 104031, 131072, 165140, 208063,
    262144, 330280, 416127, 524287, 660561, 832255, 1048576, 1321122, 1664510, 2097152, 2642245,
    3329021, 4194304, 5284491, 6658042, 8388607, 10568983, 13316085, 16777216,
];

pub(super) const XTC_FIRST_SMALL_INDEX: usize = 9;

/// Largest scaled coordinate magnitude, and bound on each axis's span, that
/// GROMACS writes (its `MAXABS`). Wider spans overflow the encoder's sizes.
pub(super) const XTC_MAX_SCALED: i64 = i32::MAX as i64 - 2;

/// Most atoms a 1995-magic frame holds before its signed 32-bit compressed
/// byte count can overflow (GROMACS `xtc_1995_max_natoms`).
pub(super) const XTC_1995_MAX_ATOMS: usize = 298_261_617;

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct XtcFrameInfo {
    pub(super) start: u64,
    pub(super) end: u64,
    pub(super) magic: XtcMagic,
    pub(super) atom_count: usize,
    pub(super) step: u64,
    pub(super) time: f64,
    pub(super) cell: Option<PeriodicCell>,
    pub(super) precision: Option<f32>,
    pub(super) compressed_bytes: usize,
}

impl XtcFrameInfo {
    pub(crate) const fn atom_count(&self) -> usize {
        self.atom_count
    }

    pub(crate) const fn magic(&self) -> XtcMagic {
        self.magic
    }

    pub(crate) const fn precision(&self) -> Option<f32> {
        self.precision
    }

    /// The time, in picoseconds, and step the frame records.
    pub(super) const fn stamp(&self) -> FrameStamp {
        FrameStamp {
            time: Some(self.time),
            step: Some(self.step),
        }
    }

    pub(crate) const fn compressed_bytes(&self) -> usize {
        self.compressed_bytes
    }
}

pub(super) fn nonnegative_xdr_count(
    value: i32,
    field: &'static str,
    source_label: &str,
    frame: usize,
    byte_offset: u64,
) -> Result<usize, TrajectoryIoError> {
    usize::try_from(value).map_err(|_| {
        TrajectoryIoError::codec(
            TrajectoryIoErrorKind::InvalidHeader,
            TrajectoryIoOperation::ReadHeader,
            Some(FORMAT),
        )
        .with_source_label(source_label)
        .with_frame(frame)
        .with_byte_offset(byte_offset)
        .with_reason(Reason::owned(format!("{field} is negative.")))
    })
}
