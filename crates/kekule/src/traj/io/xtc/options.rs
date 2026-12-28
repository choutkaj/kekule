//! XTC magic numbers and read and write options.

use super::super::frame_state::frame_interval;
use super::super::{codec_context, FrameTimingPolicy, ZeroBoxPolicy};
use super::{FIELDS, FORMAT};
use crate::diagnostics::UnrepresentablePolicy;
use crate::io::write_policy::StatePolicies;
use crate::traj::trajectory::reason::Reason;
use crate::traj::{
    TrajectoryFormat, TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation,
};
use crate::units::{Quantity, PER_NANOMETER, PICOSECOND};

/// Supported XTC magic and compressed-byte-count profile.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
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
    pub(super) zero_box: ZeroBoxPolicy,
}

impl XtcReadOptions {
    /// Sets [`Self::zero_box`].
    #[must_use]
    pub const fn with_zero_box(mut self, zero_box: ZeroBoxPolicy) -> Self {
        self.zero_box = zero_box;
        self
    }

    /// How a box of zeros reads; [`ZeroBoxPolicy::Reject`] by default. Every
    /// other box must be a finite, nondegenerate cell.
    pub const fn zero_box(&self) -> ZeroBoxPolicy {
        self.zero_box
    }
}

/// XTC writer policy with explicit lossy coordinate precision.
///
/// Box components always use f32. Cells that become degenerate at that precision
/// are rejected before writing the frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct XtcWriteOptions {
    pub(super) magic: XtcMagic,
    pub(super) precision: f32,
    pub(super) zero_box: ZeroBoxPolicy,
    pub(super) geometry_metadata: UnrepresentablePolicy,
    pub(super) properties: UnrepresentablePolicy,
    pub(super) frame_timing: FrameTimingPolicy,
    pub(super) frame_interval: Quantity<f64>,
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
            frame_interval: Quantity::new(1.0, PICOSECOND),
        }
    }
}

impl XtcWriteOptions {
    /// Sets [`Self::magic`].
    #[must_use]
    pub const fn with_magic(mut self, magic: XtcMagic) -> Self {
        self.magic = magic;
        self
    }

    /// Sets the coordinate scale, an inverse length such as `1000 1/nm`.
    ///
    /// Compressed coordinates have nominal resolution `1 / precision`. The
    /// scale is stored as an `f32` in inverse nanometres, as XTC records it.
    ///
    /// # Errors
    ///
    /// Returns [`TrajectoryIoErrorKind::InvalidPrecision`] when `precision` is
    /// not an inverse length or is not finite and positive as an `f32`.
    pub fn with_precision(mut self, precision: Quantity<f64>) -> Result<Self, TrajectoryIoError> {
        let invalid = || {
            codec_context(
                TrajectoryIoErrorKind::InvalidPrecision,
                TrajectoryIoOperation::Open,
                Some(FORMAT),
                "XTC writer options",
                Reason::new("The XTC precision is not an inverse length."),
            )
        };
        let precision = precision.value_in(PER_NANOMETER).map_err(|_| invalid())? as f32;
        validate_precision(precision, "XTC writer options")?;
        self.precision = precision;
        Ok(self)
    }

    /// Sets [`Self::zero_box`].
    #[must_use]
    pub const fn with_zero_box(mut self, zero_box: ZeroBoxPolicy) -> Self {
        self.zero_box = zero_box;
        self
    }

    /// Sets [`Self::geometry_metadata`].
    #[must_use]
    pub const fn with_geometry_metadata(mut self, policy: UnrepresentablePolicy) -> Self {
        self.geometry_metadata = policy;
        self
    }

    /// Sets [`Self::properties`].
    #[must_use]
    pub const fn with_properties(mut self, policy: UnrepresentablePolicy) -> Self {
        self.properties = policy;
        self
    }

    /// Sets [`Self::frame_timing`].
    #[must_use]
    pub const fn with_frame_timing(mut self, frame_timing: FrameTimingPolicy) -> Self {
        self.frame_timing = frame_timing;
        self
    }

    /// Sets [`Self::frame_interval`].
    ///
    /// # Errors
    ///
    /// Returns [`TrajectoryIoErrorKind::InconsistentMetadata`] when
    /// `interval` is not a finite, nonnegative time.
    pub fn with_frame_interval(
        mut self,
        interval: Quantity<f64>,
    ) -> Result<Self, TrajectoryIoError> {
        self.frame_interval = frame_interval(TrajectoryFormat::Xtc, interval)?;
        Ok(self)
    }

    /// The magic written; [`XtcMagic::Xtc1995`] by default.
    pub const fn magic(self) -> XtcMagic {
        self.magic
    }

    /// The coordinate scale, in inverse nanometres; 1000 by default.
    pub fn precision(self) -> Quantity<f64> {
        Quantity::new(f64::from(self.precision), PER_NANOMETER)
    }

    /// How a frame without a cell is written, mirroring the reader's
    /// [`XtcReadOptions::zero_box`]: [`ZeroBoxPolicy::NoCell`] writes the box
    /// of zeros GROMACS writes for systems without periodic boundaries, and
    /// the default, [`ZeroBoxPolicy::Reject`], refuses the frame. A cell
    /// must be in the orientation GROMACS assumes: vector a along +x, b in
    /// the xy plane with positive y, c with positive z.
    pub const fn zero_box(self) -> ZeroBoxPolicy {
        self.zero_box
    }

    /// A frame's velocities, forces, occupancies, and B-factors, which XTC
    /// cannot carry; by default a frame with any of them fails to write.
    pub const fn geometry_metadata(self) -> UnrepresentablePolicy {
        self.geometry_metadata
    }

    /// A frame's atom, bond, and own properties, which XTC cannot carry; by
    /// default a frame with any of them fails to write.
    pub const fn properties(self) -> UnrepresentablePolicy {
        self.properties
    }

    /// The time and step of a frame without them, which XTC records for
    /// every frame; [`FrameTimingPolicy::Require`] by default.
    pub const fn frame_timing(self) -> FrameTimingPolicy {
        self.frame_timing
    }

    /// The time between frames [`FrameTimingPolicy::Number`] gives; 1 ps by
    /// default.
    pub const fn frame_interval(self) -> Quantity<f64> {
        self.frame_interval
    }

    pub(super) const fn state_policies(self) -> StatePolicies {
        StatePolicies {
            carries: FIELDS.carries(),
            geometry_metadata: self.geometry_metadata,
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
