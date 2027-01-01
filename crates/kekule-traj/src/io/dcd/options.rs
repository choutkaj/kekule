//! DCD byte order, time policy, and read and write options.

use super::super::{codec_context, FrameTimingPolicy};
use super::{FIELDS, FORMAT};
use crate::trajectory::reason::Reason;
use crate::{TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation};
use kekule_core::diagnostics::UnrepresentablePolicy;
use kekule_core::diagnostics::{Carries, StatePolicies};
use kekule_core::units::Time;

/// Byte order used by DCD record markers and numeric payloads.
///
/// This enum is closed: a DCD file is either little- or big-endian.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DcdEndian {
    /// Little-endian, the common default.
    Little,
    /// Big-endian.
    Big,
}

impl DcdEndian {
    pub(super) fn u32(self, bytes: [u8; 4]) -> u32 {
        match self {
            Self::Little => u32::from_le_bytes(bytes),
            Self::Big => u32::from_be_bytes(bytes),
        }
    }

    pub(super) fn i32(self, bytes: [u8; 4]) -> i32 {
        match self {
            Self::Little => i32::from_le_bytes(bytes),
            Self::Big => i32::from_be_bytes(bytes),
        }
    }

    pub(super) fn f32(self, bytes: [u8; 4]) -> f32 {
        f32::from_bits(self.u32(bytes))
    }

    pub(super) fn f64(self, bytes: [u8; 8]) -> f64 {
        match self {
            Self::Little => f64::from_le_bytes(bytes),
            Self::Big => f64::from_be_bytes(bytes),
        }
    }

    pub(super) fn encode_u32(self, value: u32) -> [u8; 4] {
        match self {
            Self::Little => value.to_le_bytes(),
            Self::Big => value.to_be_bytes(),
        }
    }

    pub(super) fn encode_i32(self, value: i32) -> [u8; 4] {
        match self {
            Self::Little => value.to_le_bytes(),
            Self::Big => value.to_be_bytes(),
        }
    }

    pub(super) fn encode_f32(self, value: f32) -> [u8; 4] {
        self.encode_u32(value.to_bits())
    }

    pub(super) fn encode_f64(self, value: f64) -> [u8; 8] {
        match self {
            Self::Little => value.to_le_bytes(),
            Self::Big => value.to_be_bytes(),
        }
    }
}

/// Explicit interpretation of the DCD header's unitless `DELTA` value.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DcdTimePolicy {
    /// Preserve steps but do not synthesize per-frame time.
    Absent,
    /// Treat `DELTA` as the duration of one integration step, counted in
    /// `unit`.
    HeaderDelta {
        /// The time one unit of `DELTA` stands for: one picosecond, or the
        /// AKMA time unit of CHARMM and NAMD files (48.888 fs).
        unit: Time,
    },
}

/// DCD reader policy.
#[derive(Debug, Clone, PartialEq)]
pub struct DcdReadOptions {
    /// How frame times are derived; [`DcdTimePolicy::Absent`] by default.
    /// The unit of [`DcdTimePolicy::HeaderDelta`] must be a finite, positive
    /// time, which the reader checks when it opens.
    pub time_policy: DcdTimePolicy,
}

impl Default for DcdReadOptions {
    fn default() -> Self {
        Self {
            time_policy: DcdTimePolicy::Absent,
        }
    }
}

/// Canonical DCD writer policy.
///
/// The writer checks these options when it opens: the step interval must
/// be positive, the first step and the step interval must fit the header's
/// `i32`, the unit of [`DcdTimePolicy::HeaderDelta`] must be a finite,
/// positive time, and `DELTA` must be finite and nonnegative as an `f32`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DcdWriteOptions {
    /// The byte order written; [`DcdEndian::Little`] by default.
    pub endian: DcdEndian,
    /// Whether the header's unit-cell flag is set, so that every frame
    /// carries a cell; `false` by default. Cells are written in the
    /// canonical DCD orientation: `a` along positive x, `b` in the xy plane
    /// with positive y, and `c` with positive z. Other orientations are
    /// rejected because DCD lengths and angles cannot preserve their
    /// relation to the stored Cartesian coordinates. Angles are written
    /// using the unambiguous supported cosine convention.
    pub unit_cells: bool,
    /// The step of the first frame (`ISTART`); 0 by default. Frame `n` must
    /// carry step `start_step + n * step_interval`, or is numbered with it
    /// under [`FrameTimingPolicy::Number`].
    pub start_step: u64,
    /// The step increment between frames (`NSAVC`); 1 by default.
    pub step_interval: u64,
    /// The duration of one step that `DELTA` stores; 1 ps by default.
    /// `DELTA` is stored as an `f32` counted in the unit of
    /// [`DcdTimePolicy::HeaderDelta`], or in ps for
    /// [`DcdTimePolicy::Absent`]. With `HeaderDelta`, every frame time
    /// must equal its step times `DELTA` to f32 precision, the precision
    /// `DELTA` has in the file.
    pub delta: Time,
    /// How frame times relate to `DELTA`; [`DcdTimePolicy::Absent`] by
    /// default, under which a frame's time follows
    /// [`Self::geometry_metadata`].
    pub time_policy: DcdTimePolicy,
    /// How a frame whose step or time is missing or off the header's
    /// sequence is written; [`FrameTimingPolicy::Require`], under which
    /// such a frame fails, by default.
    pub frame_timing: FrameTimingPolicy,
    /// A frame's velocities, forces, occupancies, and B-factors, and its
    /// time under [`DcdTimePolicy::Absent`], which DCD cannot carry; by
    /// default a frame with any of them fails to write.
    pub geometry_metadata: UnrepresentablePolicy,
    /// A frame's atom, bond, and own properties, which DCD cannot carry; by
    /// default a frame with any of them fails to write.
    pub properties: UnrepresentablePolicy,
    /// The periodic cell of a frame written without [`Self::unit_cells`];
    /// by default such a frame fails to write.
    pub cell: UnrepresentablePolicy,
}

impl Default for DcdWriteOptions {
    fn default() -> Self {
        Self {
            endian: DcdEndian::Little,
            unit_cells: false,
            start_step: 0,
            step_interval: 1,
            delta: Time::from_ps(1.0),
            time_policy: DcdTimePolicy::Absent,
            frame_timing: FrameTimingPolicy::Require,
            geometry_metadata: UnrepresentablePolicy::Fail,
            properties: UnrepresentablePolicy::Fail,
            cell: UnrepresentablePolicy::Fail,
        }
    }
}

impl DcdWriteOptions {
    /// The header's `DELTA` once the options are checked.
    ///
    /// # Errors
    ///
    /// Returns [`TrajectoryIoErrorKind::InconsistentMetadata`] when the
    /// step interval is zero, the first step or the step interval exceeds
    /// the header's `i32`, the time-policy unit is not a finite, positive
    /// time, or `DELTA` is not finite and nonnegative as an `f32`.
    pub(super) fn header_delta(&self) -> Result<f32, TrajectoryIoError> {
        if self.step_interval == 0 {
            return Err(writer_option_error(Reason::new(
                "The step interval is zero.",
            )));
        }
        if self.start_step > i32::MAX as u64 || self.step_interval > i32::MAX as u64 {
            return Err(writer_option_error(Reason::new(
                "The first step or the step interval exceeds the 32-bit header field.",
            )));
        }
        validate_time_policy(self.time_policy, "DCD writer options")?;
        let delta = (self.delta / header_delta_unit(self.time_policy)) as f32;
        if !delta.is_finite() || delta < 0.0 {
            return Err(writer_option_error(Reason::owned(format!(
                "The time step DELTA is {delta}. It is not a finite, nonnegative number."
            ))));
        }
        Ok(delta)
    }

    /// The policies of the shared check: a frame's cell is carried with
    /// unit cells, and its time under [`DcdTimePolicy::HeaderDelta`].
    pub(super) const fn state_policies(&self) -> StatePolicies {
        let carries = Carries {
            cell: self.unit_cells,
            time: matches!(self.time_policy, DcdTimePolicy::HeaderDelta { .. }),
            ..FIELDS.carries()
        };
        StatePolicies {
            carries,
            geometry_metadata: self.geometry_metadata,
            annotations: self.geometry_metadata,
            properties: self.properties,
            cell: self.cell,
        }
    }
}

/// The time one unit of `DELTA` stands for under a time policy.
pub(super) const fn header_delta_unit(policy: DcdTimePolicy) -> Time {
    match policy {
        DcdTimePolicy::HeaderDelta { unit } => unit,
        DcdTimePolicy::Absent => Time::from_ps(1.0),
    }
}

pub(super) fn validate_time_policy(
    policy: DcdTimePolicy,
    source_label: &str,
) -> Result<(), TrajectoryIoError> {
    if let DcdTimePolicy::HeaderDelta { unit } = policy
        && !(unit.is_finite() && unit > Time::ZERO)
    {
        return Err(codec_context(
            TrajectoryIoErrorKind::InconsistentMetadata,
            TrajectoryIoOperation::Open,
            Some(FORMAT),
            source_label,
            Reason::new("The DCD time-policy unit is not a finite, positive time."),
        ));
    }
    Ok(())
}

/// An invalid DCD writer option.
pub(super) fn writer_option_error(reason: impl Into<Option<Reason>>) -> TrajectoryIoError {
    codec_context(
        TrajectoryIoErrorKind::InconsistentMetadata,
        TrajectoryIoOperation::Open,
        Some(FORMAT),
        "DCD writer options",
        reason,
    )
}
