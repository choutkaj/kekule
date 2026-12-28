//! DCD byte order, time policy, and read and write options.

use super::super::{codec_context, FrameTimingPolicy};
use super::{FIELDS, FORMAT};
use crate::diagnostics::UnrepresentablePolicy;
use crate::io::write_policy::{Carries, StatePolicies};
use crate::traj::trajectory::reason::Reason;
use crate::traj::{TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation};
use crate::units::{Quantity, Unit, CANONICAL_TIME_UNIT};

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
#[non_exhaustive]
pub enum DcdTimePolicy {
    /// Preserve steps but do not synthesize per-frame time.
    Absent,
    /// Treat `DELTA` as the duration of one integration step in this unit.
    HeaderDelta {
        /// The time unit of `DELTA`.
        unit: Unit,
    },
}

/// DCD reader policy.
#[derive(Debug, Clone, PartialEq)]
pub struct DcdReadOptions {
    pub(super) time_policy: DcdTimePolicy,
}

impl Default for DcdReadOptions {
    fn default() -> Self {
        Self {
            time_policy: DcdTimePolicy::Absent,
        }
    }
}

impl DcdReadOptions {
    /// Sets [`Self::time_policy`].
    ///
    /// # Errors
    ///
    /// Returns [`TrajectoryIoErrorKind::InconsistentMetadata`] when the
    /// policy's unit is not a time.
    pub fn with_time_policy(
        mut self,
        time_policy: DcdTimePolicy,
    ) -> Result<Self, TrajectoryIoError> {
        validate_time_policy(time_policy, "DCD reader options")?;
        self.time_policy = time_policy;
        Ok(self)
    }

    /// How frame times are derived; [`DcdTimePolicy::Absent`] by default.
    pub const fn time_policy(&self) -> DcdTimePolicy {
        self.time_policy
    }
}

/// Canonical DCD writer policy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DcdWriteOptions {
    pub(super) endian: DcdEndian,
    pub(super) unit_cells: bool,
    pub(super) start_step: u64,
    pub(super) step_interval: u64,
    pub(super) delta: f32,
    pub(super) time_policy: DcdTimePolicy,
    pub(super) frame_timing: FrameTimingPolicy,
    pub(super) geometry_metadata: UnrepresentablePolicy,
    pub(super) properties: UnrepresentablePolicy,
    pub(super) cell: UnrepresentablePolicy,
}

impl Default for DcdWriteOptions {
    fn default() -> Self {
        Self {
            endian: DcdEndian::Little,
            unit_cells: false,
            start_step: 0,
            step_interval: 1,
            delta: 1.0,
            time_policy: DcdTimePolicy::Absent,
            frame_timing: FrameTimingPolicy::Require,
            geometry_metadata: UnrepresentablePolicy::Fail,
            properties: UnrepresentablePolicy::Fail,
            cell: UnrepresentablePolicy::Fail,
        }
    }
}

impl DcdWriteOptions {
    /// Sets [`Self::endian`].
    #[must_use]
    pub const fn with_endian(mut self, endian: DcdEndian) -> Self {
        self.endian = endian;
        self
    }

    /// Sets [`Self::unit_cells`].
    #[must_use]
    pub const fn with_unit_cells(mut self, unit_cells: bool) -> Self {
        self.unit_cells = unit_cells;
        self
    }

    /// Sets [`Self::cell`].
    #[must_use]
    pub const fn with_cell(mut self, cell: UnrepresentablePolicy) -> Self {
        self.cell = cell;
        self
    }

    /// Sets the header step sequence: frame `n` must carry step
    /// `start_step + n * step_interval`, or is numbered with it under
    /// [`FrameTimingPolicy::Number`].
    ///
    /// # Errors
    ///
    /// Returns [`TrajectoryIoErrorKind::InconsistentMetadata`] when the
    /// interval is zero or either exceeds the header's `i32`.
    pub fn with_step_sequence(
        mut self,
        start_step: u64,
        step_interval: u64,
    ) -> Result<Self, TrajectoryIoError> {
        if step_interval == 0 {
            return Err(writer_option_error(Reason::new(
                "The step interval is zero.",
            )));
        }
        if start_step > i32::MAX as u64 || step_interval > i32::MAX as u64 {
            return Err(writer_option_error(Reason::new(
                "The first step or the step interval exceeds the 32-bit header field.",
            )));
        }
        self.start_step = start_step;
        self.step_interval = step_interval;
        Ok(self)
    }

    /// Stores `DELTA`, the duration of one step, as an `f32` in the time
    /// unit of [`DcdTimePolicy::HeaderDelta`], or in the canonical time unit
    /// for [`DcdTimePolicy::Absent`]. With `HeaderDelta`, every frame time
    /// must equal its step times `DELTA` to f32 precision, the precision
    /// `DELTA` has in the file.
    ///
    /// # Errors
    ///
    /// Returns [`TrajectoryIoErrorKind::InconsistentMetadata`] when `delta`
    /// is not a time, or not finite and nonnegative as an `f32`, or the
    /// policy's unit is not a time.
    pub fn with_header_delta(
        mut self,
        delta: Quantity<f64>,
        time_policy: DcdTimePolicy,
    ) -> Result<Self, TrajectoryIoError> {
        validate_time_policy(time_policy, "DCD writer options")?;
        let unit = header_delta_unit(time_policy);
        let delta = delta.value_in(unit).map_err(|error| {
            writer_option_error(Reason::new("The DCD DELTA is not a time.")).with_source(error)
        })? as f32;
        if !delta.is_finite() || delta < 0.0 {
            return Err(writer_option_error(Reason::owned(format!(
                "The time step DELTA is {delta}. It is not a finite, nonnegative number."
            ))));
        }
        self.delta = delta;
        self.time_policy = time_policy;
        Ok(self)
    }

    /// Sets [`Self::frame_timing`].
    #[must_use]
    pub const fn with_frame_timing(mut self, frame_timing: FrameTimingPolicy) -> Self {
        self.frame_timing = frame_timing;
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

    /// A frame's velocities, forces, occupancies, and B-factors, and its
    /// time under [`DcdTimePolicy::Absent`], which DCD cannot carry; by
    /// default a frame with any of them fails to write.
    pub const fn geometry_metadata(&self) -> UnrepresentablePolicy {
        self.geometry_metadata
    }

    /// A frame's atom, bond, and own properties, which DCD cannot carry; by
    /// default a frame with any of them fails to write.
    pub const fn properties(&self) -> UnrepresentablePolicy {
        self.properties
    }

    /// The periodic cell of a frame written without [`Self::unit_cells`];
    /// by default such a frame fails to write.
    pub const fn cell(&self) -> UnrepresentablePolicy {
        self.cell
    }

    /// How a frame whose step or time is missing or off the header's
    /// sequence is written; [`FrameTimingPolicy::Require`], under which
    /// such a frame fails, by default.
    pub const fn frame_timing(&self) -> FrameTimingPolicy {
        self.frame_timing
    }

    /// The byte order written; [`DcdEndian::Little`] by default.
    pub const fn endian(&self) -> DcdEndian {
        self.endian
    }

    /// Whether the header's unit-cell flag is set, so that every frame
    /// carries a cell; `false` by default. Cells are written in the
    /// canonical DCD orientation: `a` along positive x, `b` in the xy plane
    /// with positive y, and `c` with positive z. Other orientations are
    /// rejected because DCD lengths and angles cannot preserve their
    /// relation to the stored Cartesian coordinates. Angles are written
    /// using the unambiguous supported cosine convention.
    pub const fn unit_cells(&self) -> bool {
        self.unit_cells
    }

    /// The step of the first frame (`ISTART`); 0 by default.
    pub const fn start_step(&self) -> u64 {
        self.start_step
    }

    /// The step increment between frames (`NSAVC`); 1 by default.
    pub const fn step_interval(&self) -> u64 {
        self.step_interval
    }

    /// `DELTA` in the unit [`Self::with_header_delta`] stores it in.
    pub fn delta(&self) -> Quantity<f64> {
        Quantity::new(f64::from(self.delta), header_delta_unit(self.time_policy))
    }

    /// How frame times relate to `DELTA`; [`DcdTimePolicy::Absent`] by
    /// default, under which a frame's time follows
    /// [`Self::geometry_metadata`].
    pub const fn time_policy(&self) -> DcdTimePolicy {
        self.time_policy
    }

    /// The policies of the shared check: a frame's cell is carried with
    /// unit cells, and its time under [`DcdTimePolicy::HeaderDelta`].
    pub(super) const fn state_policies(&self) -> StatePolicies {
        StatePolicies {
            carries: Carries {
                cell: self.unit_cells,
                time: matches!(self.time_policy, DcdTimePolicy::HeaderDelta { .. }),
                ..FIELDS.carries()
            },
            geometry_metadata: self.geometry_metadata,
            properties: self.properties,
            cell: self.cell,
        }
    }
}

/// The unit `DELTA` is written in under a time policy.
pub(super) const fn header_delta_unit(policy: DcdTimePolicy) -> Unit {
    match policy {
        DcdTimePolicy::HeaderDelta { unit } => unit,
        DcdTimePolicy::Absent => CANONICAL_TIME_UNIT,
    }
}

pub(super) fn validate_time_policy(
    policy: DcdTimePolicy,
    source_label: &str,
) -> Result<(), TrajectoryIoError> {
    if let DcdTimePolicy::HeaderDelta { unit } = policy {
        unit.conversion_factor_to(CANONICAL_TIME_UNIT)
            .map_err(|error| {
                codec_context(
                    TrajectoryIoErrorKind::InconsistentMetadata,
                    TrajectoryIoOperation::Open,
                    Some(FORMAT),
                    source_label,
                    Reason::new("The DCD time-policy unit is incompatible."),
                )
                .with_source(error)
            })?;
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
