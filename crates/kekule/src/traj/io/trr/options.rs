//! TRR precision, lambda policy, and read and write options.

use super::super::frame_state::frame_interval;
use super::super::{codec_context, FrameTimingPolicy, ZeroBoxPolicy};
use super::{FIELDS, FORMAT};
use crate::diagnostics::{UnrepresentablePolicy, UnsupportedContent};
use crate::io::write_policy::StatePolicies;
use crate::properties::PropertyKey;
use crate::traj::trajectory::reason::Reason;
use crate::traj::{
    TrajectoryFormat, TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation,
};
use crate::units::{Quantity, PICOSECOND};

/// Stable frame-property key used to preserve the GROMACS TRR lambda scalar.
pub const TRR_LAMBDA_PROPERTY: &str = "gromacs.trr.lambda";

/// Native scalar width used by one TRR writer or frame.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TrrScalarPrecision {
    /// IEEE 754 single precision (GROMACS mixed-precision builds).
    Float32,
    /// IEEE 754 double precision.
    Float64,
}

impl TrrScalarPrecision {
    pub(super) const fn bytes(self) -> usize {
        match self {
            Self::Float32 => 4,
            Self::Float64 => 8,
        }
    }

    /// The precision's name in messages.
    pub(super) const fn name(self) -> &'static str {
        match self {
            Self::Float32 => "single precision",
            Self::Float64 => "double precision",
        }
    }
}

/// Explicit policy for the TRR lambda scalar.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TrrLambdaPolicy {
    /// Preserve lambda in the `gromacs.trr.lambda` frame property.
    FrameProperty,
    /// Require lambda to be exactly zero and do not publish a property.
    RequireZero,
}

/// TRR reader policy.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TrrReadOptions {
    pub(super) lambda_policy: TrrLambdaPolicy,
    pub(super) zero_box: ZeroBoxPolicy,
    pub(super) frames_without_positions: UnsupportedContent,
}

impl Default for TrrReadOptions {
    fn default() -> Self {
        Self {
            lambda_policy: TrrLambdaPolicy::FrameProperty,
            zero_box: ZeroBoxPolicy::Reject,
            frames_without_positions: UnsupportedContent::Reject,
        }
    }
}

impl TrrReadOptions {
    /// Sets [`Self::lambda_policy`].
    #[must_use]
    pub const fn with_lambda_policy(mut self, lambda_policy: TrrLambdaPolicy) -> Self {
        self.lambda_policy = lambda_policy;
        self
    }

    /// Sets [`Self::zero_box`].
    #[must_use]
    pub const fn with_zero_box(mut self, zero_box: ZeroBoxPolicy) -> Self {
        self.zero_box = zero_box;
        self
    }

    /// Sets [`Self::frames_without_positions`].
    #[must_use]
    pub const fn with_frames_without_positions(mut self, policy: UnsupportedContent) -> Self {
        self.frames_without_positions = policy;
        self
    }

    /// How lambda is published; [`TrrLambdaPolicy::FrameProperty`] by default.
    pub const fn lambda_policy(&self) -> TrrLambdaPolicy {
        self.lambda_policy
    }

    /// How a box of zeros reads; [`ZeroBoxPolicy::Reject`] by default. A
    /// frame without a box block has no cell, and every other box must be a
    /// finite, nondegenerate cell.
    pub const fn zero_box(&self) -> ZeroBoxPolicy {
        self.zero_box
    }

    /// The frames without positions, which GROMACS writes when it saves
    /// velocities or forces at steps it saves no positions at;
    /// [`UnsupportedContent::Reject`] by default, which fails at the first.
    /// [`UnsupportedContent::Report`] skips them: the frames read are those
    /// with positions, each with its own velocities and forces, and an
    /// indexed reader's open report counts the frames skipped
    /// ([`TrajectoryOpenNote::TrrFramesWithoutPositions`]). Skipped frames
    /// count against [`TrajectoryIoLimits::max_frames`].
    ///
    /// [`TrajectoryIoLimits::max_frames`]: super::super::TrajectoryIoLimits::max_frames
    /// [`TrajectoryOpenNote::TrrFramesWithoutPositions`]: super::super::TrajectoryOpenNote::TrrFramesWithoutPositions
    pub const fn frames_without_positions(&self) -> UnsupportedContent {
        self.frames_without_positions
    }
}

/// TRR writer policy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TrrWriteOptions {
    pub(super) precision: TrrScalarPrecision,
    pub(super) lambda_policy: TrrLambdaPolicy,
    pub(super) geometry_metadata: UnrepresentablePolicy,
    pub(super) properties: UnrepresentablePolicy,
    pub(super) frame_timing: FrameTimingPolicy,
    pub(super) frame_interval: Quantity<f64>,
}

impl Default for TrrWriteOptions {
    fn default() -> Self {
        Self {
            precision: TrrScalarPrecision::Float32,
            lambda_policy: TrrLambdaPolicy::FrameProperty,
            geometry_metadata: UnrepresentablePolicy::Fail,
            properties: UnrepresentablePolicy::Fail,
            frame_timing: FrameTimingPolicy::Require,
            frame_interval: Quantity::new(1.0, PICOSECOND),
        }
    }
}

impl TrrWriteOptions {
    /// Selects the precision for every scalar, including periodic-cell vectors.
    /// Cells that become degenerate at that precision are rejected before any
    /// frame bytes are written; use Float64 when Float32 cannot preserve a cell.
    #[must_use]
    pub const fn with_precision(mut self, precision: TrrScalarPrecision) -> Self {
        self.precision = precision;
        self
    }

    /// Sets [`Self::lambda_policy`].
    #[must_use]
    pub const fn with_lambda_policy(mut self, lambda_policy: TrrLambdaPolicy) -> Self {
        self.lambda_policy = lambda_policy;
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
        self.frame_interval = frame_interval(TrajectoryFormat::Trr, interval)?;
        Ok(self)
    }

    /// The scalar width written; [`TrrScalarPrecision::Float32`] by default.
    pub const fn precision(&self) -> TrrScalarPrecision {
        self.precision
    }

    /// Where lambda comes from; [`TrrLambdaPolicy::FrameProperty`] by default,
    /// which requires every frame to carry exactly the
    /// [`TRR_LAMBDA_PROPERTY`] frame property.
    pub const fn lambda_policy(&self) -> TrrLambdaPolicy {
        self.lambda_policy
    }

    /// A frame's occupancies and B-factors, which TRR cannot carry; by
    /// default a frame with either fails to write.
    pub const fn geometry_metadata(&self) -> UnrepresentablePolicy {
        self.geometry_metadata
    }

    /// A frame's atom and bond properties, and its own properties other than
    /// the [`TRR_LAMBDA_PROPERTY`] the [`TrrLambdaPolicy::FrameProperty`]
    /// lambda policy writes, which TRR cannot carry; by default a frame with
    /// any of them fails to write. The lambda policy's own requirements are
    /// never omitted.
    pub const fn properties(&self) -> UnrepresentablePolicy {
        self.properties
    }

    /// The time and step of a frame without them, which TRR records for
    /// every frame; [`FrameTimingPolicy::Require`] by default.
    pub const fn frame_timing(&self) -> FrameTimingPolicy {
        self.frame_timing
    }

    /// The time between frames [`FrameTimingPolicy::Number`] gives; 1 ps by
    /// default.
    pub const fn frame_interval(&self) -> Quantity<f64> {
        self.frame_interval
    }

    /// The policies of the shared check; the lambda policy decides about
    /// frame properties.
    pub(super) const fn state_policies(&self) -> StatePolicies {
        StatePolicies {
            carries: FIELDS.carries(),
            geometry_metadata: self.geometry_metadata,
            properties: self.properties,
            cell: UnrepresentablePolicy::Fail,
        }
    }
}

pub(super) fn trr_lambda_key() -> PropertyKey {
    PropertyKey::new(TRR_LAMBDA_PROPERTY).expect("TRR lambda property key is valid")
}

pub(super) fn writer_unit(
    source_label: &str,
    unit: &'static str,
    error: impl std::error::Error + Send + Sync + 'static,
) -> TrajectoryIoError {
    codec_context(
        TrajectoryIoErrorKind::InconsistentMetadata,
        TrajectoryIoOperation::WriteFrame,
        Some(FORMAT),
        source_label,
        Reason::owned(format!("The {unit} unit is incompatible.")),
    )
    .with_source(error)
}
