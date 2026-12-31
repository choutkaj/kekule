//! TRR precision, lambda policy, and read and write options.

use super::super::{FrameTimingPolicy, ZeroBoxPolicy};
use super::FIELDS;
use kekule_core::diagnostics::StatePolicies;
use kekule_core::diagnostics::{UnrepresentablePolicy, UnsupportedContent};
use kekule_core::properties::PropertyKey;
use kekule_core::units::Time;

/// Stable frame-property key used to preserve the GROMACS TRR lambda scalar.
pub const TRR_LAMBDA_PROPERTY: &str = "gromacs.trr.lambda";

/// Native scalar width used by one TRR writer or frame.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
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
pub enum TrrLambdaPolicy {
    /// Preserve lambda in the `gromacs.trr.lambda` frame property.
    FrameProperty,
    /// Require lambda to be exactly zero and do not publish a property.
    RequireZero,
}

/// TRR reader policy.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TrrReadOptions {
    /// How lambda is published; [`TrrLambdaPolicy::FrameProperty`] by default.
    pub lambda_policy: TrrLambdaPolicy,
    /// How a box of zeros reads; [`ZeroBoxPolicy::Reject`] by default. A
    /// frame without a box block has no cell, and every other box must be a
    /// finite, nondegenerate cell.
    pub zero_box: ZeroBoxPolicy,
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
    pub frames_without_positions: UnsupportedContent,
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

/// TRR writer policy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TrrWriteOptions {
    /// The scalar width written, for every scalar including periodic-cell
    /// vectors; [`TrrScalarPrecision::Float32`] by default. Cells that
    /// become degenerate at that precision are rejected before any frame
    /// bytes are written; use Float64 when Float32 cannot preserve a cell.
    pub precision: TrrScalarPrecision,
    /// Where lambda comes from; [`TrrLambdaPolicy::FrameProperty`] by default,
    /// which requires every frame to carry exactly the
    /// [`TRR_LAMBDA_PROPERTY`] frame property.
    pub lambda_policy: TrrLambdaPolicy,
    /// A frame's occupancies and B-factors, which TRR cannot carry; by
    /// default a frame with either fails to write.
    pub geometry_metadata: UnrepresentablePolicy,
    /// A frame's atom properties, and its own properties other than
    /// the [`TRR_LAMBDA_PROPERTY`] the [`TrrLambdaPolicy::FrameProperty`]
    /// lambda policy writes, which TRR cannot carry; by default a frame with
    /// any of them fails to write. The lambda policy's own requirements are
    /// never omitted.
    pub properties: UnrepresentablePolicy,
    /// The time and step of a frame without them, which TRR records for
    /// every frame; [`FrameTimingPolicy::Require`] by default.
    pub frame_timing: FrameTimingPolicy,
    /// The time between frames [`FrameTimingPolicy::Number`] gives; 1 ps by
    /// default. The writer checks that it is a finite, nonnegative time when
    /// it opens.
    pub frame_interval: Time,
}

impl Default for TrrWriteOptions {
    fn default() -> Self {
        Self {
            precision: TrrScalarPrecision::Float32,
            lambda_policy: TrrLambdaPolicy::FrameProperty,
            geometry_metadata: UnrepresentablePolicy::Fail,
            properties: UnrepresentablePolicy::Fail,
            frame_timing: FrameTimingPolicy::Require,
            frame_interval: Time::from_ps(1.0),
        }
    }
}

impl TrrWriteOptions {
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
