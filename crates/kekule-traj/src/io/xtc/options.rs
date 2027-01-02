//! XTC magic numbers and read and write options.

use super::super::{codec_context, FrameTimingPolicy, ZeroBoxPolicy};
use super::{FIELDS, FORMAT};
use crate::trajectory::reason::Reason;
use crate::{TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation};
use kekule_core::diagnostics::StatePolicies;
use kekule_core::diagnostics::UnrepresentablePolicy;
use kekule_core::units::Time;

/// Supported XTC magic and compressed-byte-count profile.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum XtcMagic {
    /// Magic 1995 with a 32-bit compressed byte count, readable by every
    /// GROMACS version.
    Xtc1995,
    /// Magic 2023 with a 64-bit compressed byte count, for frames too large
    /// for 1995.
    Xtc2023,
}

impl XtcMagic {
    pub(super) const fn nbytes_width(self) -> usize {
        match self {
            Self::Xtc1995 => 4,
            Self::Xtc2023 => 8,
        }
    }

    pub(super) const fn number(self) -> i32 {
        match self {
            Self::Xtc1995 => 1995,
            Self::Xtc2023 => 2023,
        }
    }
}

/// XTC reader policy.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct XtcReadOptions {
    /// How a box of zeros reads; [`ZeroBoxPolicy::Reject`] by default. Every
    /// other box must be a finite, nondegenerate cell.
    pub zero_box: ZeroBoxPolicy,
}

/// XTC writer policy with explicit lossy coordinate precision.
///
/// Box components always use f32. Cells that become degenerate at that precision
/// are rejected before writing the frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct XtcWriteOptions {
    /// The magic written; [`XtcMagic::Xtc1995`] by default.
    pub magic: XtcMagic,
    /// The coordinate scale in inverse nanometers; 1000 by default.
    ///
    /// Compressed coordinates have nominal resolution `1 / precision` nm. The
    /// scale is an `f32`, as XTC records it, and the writer checks that it
    /// is finite and positive when it opens.
    pub precision: f32,
    /// How a frame without a cell is written, mirroring the reader's
    /// [`XtcReadOptions::zero_box`]: [`ZeroBoxPolicy::NoCell`] writes the box
    /// of zeros GROMACS writes for systems without periodic boundaries, and
    /// the default, [`ZeroBoxPolicy::Reject`], refuses the frame. A cell
    /// must be in the orientation GROMACS assumes: vector a along +x, b in
    /// the xy plane with positive y, c with positive z.
    pub zero_box: ZeroBoxPolicy,
    /// A frame's velocities, forces, occupancies, and B-factors, which XTC
    /// cannot carry; by default a frame with any of them fails to write.
    pub geometry_metadata: UnrepresentablePolicy,
    /// A frame's atom, bond, and own properties, which XTC cannot carry; by
    /// default a frame with any of them fails to write.
    pub properties: UnrepresentablePolicy,
    /// The time and step of a frame without them, which XTC records for
    /// every frame; [`FrameTimingPolicy::Require`] by default.
    pub frame_timing: FrameTimingPolicy,
    /// The time between frames [`FrameTimingPolicy::Number`] gives; 1 ps by
    /// default. The writer checks that it is a finite, nonnegative time when
    /// it opens.
    pub frame_interval: Time,
}

impl Default for XtcWriteOptions {
    fn default() -> Self {
        Self {
            magic: XtcMagic::Xtc1995,
            precision: 1000.0,
            zero_box: ZeroBoxPolicy::Reject,
            geometry_metadata: UnrepresentablePolicy::Fail,
            properties: UnrepresentablePolicy::Fail,
            frame_timing: FrameTimingPolicy::Require,
            frame_interval: Time::from_ps(1.0),
        }
    }
}

impl XtcWriteOptions {
    pub(super) const fn state_policies(self) -> StatePolicies {
        StatePolicies {
            carries: FIELDS.carries(),
            geometry_metadata: self.geometry_metadata,
            annotations: self.geometry_metadata,
            properties: self.properties,
            cell: UnrepresentablePolicy::Fail,
        }
    }
}

pub(super) fn validate_precision(
    precision: f32,
    source_label: &str,
) -> Result<(), TrajectoryIoError> {
    if !precision.is_finite() || precision <= 0.0 {
        return Err(codec_context(
            TrajectoryIoErrorKind::InvalidPrecision,
            TrajectoryIoOperation::Open,
            Some(FORMAT),
            source_label,
            Reason::new("The precision is not a finite, positive number."),
        ));
    }
    Ok(())
}

pub(super) fn finite_f32(
    value: f64,
    source_label: &str,
    field: &'static str,
) -> Result<f32, TrajectoryIoError> {
    let narrowed = value as f32;
    if !value.is_finite() || !narrowed.is_finite() {
        return Err(codec_context(
            TrajectoryIoErrorKind::InvalidFrame,
            TrajectoryIoOperation::WriteFrame,
            Some(FORMAT),
            source_label,
            Reason::owned(format!("A {field} value does not fit single precision.")),
        ));
    }
    Ok(narrowed)
}
