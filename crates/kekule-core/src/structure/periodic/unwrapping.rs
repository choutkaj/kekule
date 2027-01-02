//! Unwrapping through time in fractional coordinates.

use std::fmt;
use std::sync::Arc;

use crate::diagnostics::{GeometryError, TopologyMismatch};
use crate::structure::{Geometry, Positions, StructureSet, StructureView};
use crate::topology::{AtomIndex, Topology};
use crate::units::Time;

use super::imaging::{bound_frame, frame_lattice, positions, publish, publish_frame};

/// Unwraps the frames of a set through time, using fractional-coordinate
/// continuity.
///
/// The geometries are the frames, in set order, with their own times. Frame
/// zero is unchanged. For each later frame, integer periodic images are chosen
/// so each atom moves less than half a cell in each periodic fractional
/// coordinate relative to the previous unwrapped frame. For changing cells,
/// previous fractional coordinates are retained and the current cell maps the
/// new fractional coordinates back to Cartesian space. This is the lattice
/// convention in Kulke & Vermaas (2022), equation B6, DOI:
/// 10.1021/acs.jctc.2c00327.
///
/// Available times must not decrease. Requires fixed periodic-axis flags and
/// sequential, sufficiently closely sampled frames. Multiple crossings between
/// saved frames cannot be inferred; exact half-cell displacements are rejected
/// as ambiguous. Initial split molecules are not repaired: call
/// [`make_molecules_whole`](super::make_molecules_whole) first when necessary.
/// Apply before frame-dependent alignment. This convention is not a universal
/// prescription for diffusion analysis under a fluctuating simulation cell.
/// [`FrameUnwrapper`] does the same one geometry at a time, such as a
/// streamed frame.
///
/// # Errors
///
/// Returns a [`GeometryError`] of kind [`MissingCell`](Kind::MissingCell)
/// for a frame without a cell,
/// [`PeriodicAxesChanged`](Kind::PeriodicAxesChanged) when the periodic axes
/// change, [`NonMonotonicTime`](Kind::NonMonotonicTime) when an available
/// time decreases, [`AmbiguousDisplacement`](Kind::AmbiguousDisplacement)
/// for an exact half-cell move, [`NumericalFailure`](Kind::NumericalFailure)
/// for out-of-range coordinates, and
/// [`InvalidPositions`](Kind::InvalidPositions) or
/// [`Publication`](Kind::Publication) when the result cannot be stored. On
/// error the set is unchanged.
pub fn unwrap_frames(trajectory: &mut StructureSet) -> Result<(), GeometryError> {
    let mut unwrapper = FrameUnwrapper::new(trajectory.shared_topology());
    let positions = trajectory
        .iter()
        .enumerate()
        .map(|(index, geometry)| unwrapper.next_positions(index, geometry))
        .collect::<Result<Vec<_>, _>>()?;
    publish(trajectory, positions)
}

/// Sequential fractional-coordinate unwrapping with memory proportional to
/// atom count.
///
/// Retain this object across frames and processing chunks. The first source
/// index may be any value; subsequent indices must be consecutive. Failed
/// operations change neither the caller's frame nor the unwrapping state, so a
/// corrected frame can be retried. Use [`Self::reset`] for a new independent
/// sequence. Available times must not decrease; missing times are allowed.
/// This follows the scientific convention and sampling assumptions of
/// [`unwrap_frames`].
pub struct FrameUnwrapper {
    topology: Arc<Topology>,
    previous: Option<PreviousFrame>,
}

impl fmt::Debug for FrameUnwrapper {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("FrameUnwrapper")
            .field("atom_count", &self.topology.atom_count())
            .field(
                "previous_frame",
                &self.previous.as_ref().map(|previous| previous.index),
            )
            .finish_non_exhaustive()
    }
}

struct PreviousFrame {
    index: usize,
    fractional: Vec<[f64; 3]>,
    periodic: [bool; 3],
    last_time: Option<f64>,
}

struct UnwrapStep {
    positions: Positions,
    previous: PreviousFrame,
}

impl FrameUnwrapper {
    /// An unwrapper for frames of `topology` that has seen no frame yet.
    pub fn new(topology: impl Into<Arc<Topology>>) -> Self {
        Self {
            topology: topology.into(),
            previous: None,
        }
    }

    /// The topology whose layout every frame must share.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// The source index of the last successfully unwrapped frame; `None`
    /// before the first frame or after [`Self::reset`].
    pub fn last_frame_index(&self) -> Option<usize> {
        self.previous.as_ref().map(|frame| frame.index)
    }

    /// Forgets the previous frame, so the next frame starts a new sequence
    /// and keeps its coordinates.
    pub fn reset(&mut self) {
        self.previous = None;
    }

    /// Transactionally unwraps `frame`, using its time, and advances the
    /// sequence only on success.
    ///
    /// # Errors
    ///
    /// Returns a [`GeometryError`] of kind
    /// [`TopologyMismatch`](Kind::TopologyMismatch) when the frame is not
    /// bound to the unwrapper's layout,
    /// [`NonSequentialFrame`](Kind::NonSequentialFrame) when `frame_index`
    /// does not follow [`Self::last_frame_index`], and otherwise the
    /// per-frame errors of [`unwrap_frames`].
    pub fn unwrap(
        &mut self,
        frame_index: usize,
        frame: &mut Geometry,
    ) -> Result<(), GeometryError> {
        let view = bound_frame(&self.topology, frame, frame_index)?;
        let step = self.prepare(frame_index, view)?;
        publish_frame(frame, &step.positions)?;
        self.commit(step);
        Ok(())
    }

    fn next_positions(
        &mut self,
        frame_index: usize,
        source: StructureView<'_>,
    ) -> Result<Positions, GeometryError> {
        let step = self.prepare(frame_index, source)?;
        Ok(self.commit(step))
    }

    fn commit(&mut self, step: UnwrapStep) -> Positions {
        self.previous = Some(step.previous);
        step.positions
    }

    fn prepare(
        &self,
        frame_index: usize,
        source: StructureView<'_>,
    ) -> Result<UnwrapStep, GeometryError> {
        if !self.topology().shares_layout(source.topology()) {
            return Err(GeometryError::topology_mismatch(TopologyMismatch::Frame(
                frame_index,
            )));
        }
        if let Some(previous) = &self.previous
            && previous.index.checked_add(1) != Some(frame_index)
        {
            return Err(GeometryError::non_sequential_frame(
                previous.index,
                frame_index,
            ));
        }
        let lattice = frame_lattice(source.cell().copied(), frame_index)?;
        let time = source.time().map(Time::as_ps);
        let mut last_time = time;
        if let Some(previous) = &self.previous {
            if previous.periodic != lattice.periodic_axes() {
                return Err(GeometryError::periodic_axes_changed(frame_index));
            }
            if let (Some(before), Some(now)) = (previous.last_time, time)
                && now < before
            {
                return Err(GeometryError::non_monotonic_time(frame_index));
            }
            last_time = time.or(previous.last_time);
        }
        let mut fractional = Vec::with_capacity(self.topology.atom_count());
        let mut points = Vec::with_capacity(self.topology.atom_count());
        for (atom, point) in source.positions().values().iter().copied().enumerate() {
            let mut current = lattice
                .fractional_point(point)
                .map_err(|_| GeometryError::frame_numerical_failure(frame_index))?;
            let mut images = [0.0; 3];
            if let Some(previous) = &self.previous {
                for axis in 0..3 {
                    if lattice.periodic_axes()[axis] {
                        let delta = current[axis] - previous.fractional[atom][axis];
                        let image = checked_image(delta, frame_index)?;
                        if ((delta - image).abs() - 0.5).abs() <= 32.0 * f64::EPSILON {
                            return Err(GeometryError::ambiguous_displacement(
                                frame_index,
                                AtomIndex::new(atom as u32),
                                axis,
                            ));
                        }
                        images[axis] = image;
                        current[axis] -= image;
                    }
                }
            }
            // Preserve the first frame without an inverse/forward round trip.
            points.push(point - lattice.cartesian(images));
            fractional.push(current);
        }
        Ok(UnwrapStep {
            positions: positions(points, frame_index)?,
            previous: PreviousFrame {
                index: frame_index,
                fractional,
                periodic: lattice.periodic_axes(),
                last_time,
            },
        })
    }
}

fn checked_image(value: f64, frame: usize) -> Result<f64, GeometryError> {
    if !value.is_finite() || value.abs() >= 2.0_f64.powi(52) {
        return Err(GeometryError::frame_numerical_failure(frame));
    }
    Ok(value.round())
}

#[cfg(doc)]
use crate::diagnostics::GeometryErrorKind as Kind;
