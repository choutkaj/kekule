//! Unwrapping through time in fractional coordinates, and its error type.

use std::fmt;
use std::sync::Arc;

use kekule_core::diagnostics::TopologyMismatch;
use kekule_core::math::{Lattice, PeriodicCell, Point3};
use kekule_core::structure::{Geometry, Positions, StructureSet, StructureView};
use kekule_core::topology::{AtomIndex, Topology};
use kekule_core::units::Time;

kekule_core::error_type!(
    /// Failure to unwrap a trajectory or publish its coordinates.
    /// [`kind`](Self::kind) classifies it; `Display` is the message;
    /// `source()` is the typed cause.
    UnwrapError,
    UnwrapErrorKind
);

/// What kind of unwrapping failure an [`UnwrapError`] reports.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum UnwrapErrorKind {
    /// A frame has no periodic cell.
    MissingCell {
        /// The frame index.
        frame: usize,
    },
    /// A frame ([`TopologyMismatch::Frame`]) belongs to another topology
    /// layout.
    TopologyMismatch(TopologyMismatch),
    /// Stateful unwrapping requires consecutive source-frame indices.
    NonSequentialFrame {
        /// The previously unwrapped frame index.
        previous: usize,
        /// The frame index that does not follow it.
        frame: usize,
    },
    /// Available time values must not decrease, including across missing values.
    NonMonotonicTime {
        /// The frame index whose time decreases.
        frame: usize,
    },
    /// The periodic axes of the cell change between unwrapped frames.
    PeriodicAxesChanged {
        /// The frame index whose axes differ.
        frame: usize,
    },
    /// A displacement lies on a half-cell boundary, with no unique temporal image.
    AmbiguousDisplacement {
        /// The frame index.
        frame: usize,
        /// The atom whose displacement is ambiguous.
        atom: AtomIndex,
        /// The cell axis (0, 1 or 2) of the ambiguity.
        axis: usize,
    },
    /// A periodic coordinate calculation exceeds numerical precision or
    /// range.
    NumericalFailure {
        /// The frame index.
        frame: usize,
    },
    /// A frame's positions are invalid; the position failure is the source.
    Position {
        /// The frame index.
        frame: usize,
    },
    /// Valid positions could not be published into the destination; the
    /// publication failure is the source.
    Publication,
}

impl UnwrapError {
    fn missing_cell(frame: usize) -> Self {
        Self::new(
            UnwrapErrorKind::MissingCell { frame },
            format!("Frame {frame} has no periodic cell."),
        )
    }

    fn topology_mismatch(frame: usize) -> Self {
        let mismatch = TopologyMismatch::Frame(frame);
        Self::new(
            UnwrapErrorKind::TopologyMismatch(mismatch),
            mismatch.to_string(),
        )
    }

    fn non_sequential_frame(previous: usize, frame: usize) -> Self {
        Self::new(
            UnwrapErrorKind::NonSequentialFrame { previous, frame },
            format!("Frame {frame} does not follow frame {previous}."),
        )
    }

    fn non_monotonic_time(frame: usize) -> Self {
        Self::new(
            UnwrapErrorKind::NonMonotonicTime { frame },
            format!("Time decreases at frame {frame}."),
        )
    }

    fn periodic_axes_changed(frame: usize) -> Self {
        Self::new(
            UnwrapErrorKind::PeriodicAxesChanged { frame },
            format!("The periodic axes change at frame {frame}."),
        )
    }

    fn ambiguous_displacement(frame: usize, atom: AtomIndex, axis: usize) -> Self {
        let axis_name = ["a", "b", "c"].get(axis).copied().unwrap_or("?");
        Self::new(
            UnwrapErrorKind::AmbiguousDisplacement { frame, atom, axis },
            format!(
                "The displacement of {atom} along cell axis {axis_name} in frame {frame} is half a cell. Its image is ambiguous."
            ),
        )
    }

    fn numerical_failure(frame: usize) -> Self {
        Self::new(
            UnwrapErrorKind::NumericalFailure { frame },
            format!(
                "A periodic coordinate in frame {frame} exceeds the precision or range of double-precision numbers."
            ),
        )
    }

    fn position(frame: usize, source: impl std::error::Error + Send + Sync + 'static) -> Self {
        Self::new(
            UnwrapErrorKind::Position { frame },
            format!("Frame {frame} has invalid positions."),
        )
        .with_source(source)
    }

    fn publication(source: impl std::error::Error + Send + Sync + 'static) -> Self {
        Self::new(
            UnwrapErrorKind::Publication,
            "Cannot publish the periodic coordinates.",
        )
        .with_source(source)
    }
}

/// Unwraps a trajectory through time using fractional-coordinate continuity.
///
/// The geometries are the frames, in set order, with their own times. Frame zero
/// is unchanged. For each subsequent frame, integer periodic images
/// are chosen so each atom moves less than half a cell in each periodic
/// fractional coordinate relative to the previous unwrapped frame. For changing
/// cells, previous fractional coordinates are retained and the current cell maps
/// the new fractional coordinates back to Cartesian space. This is the lattice
/// convention in Kulke & Vermaas (2022), equation B6, DOI: 10.1021/acs.jctc.2c00327.
///
/// Available times must not decrease. Requires fixed periodic-axis flags and
/// sequential, sufficiently closely sampled frames. Multiple crossings between
/// saved frames cannot be inferred; exact half-cell displacements are rejected
/// as ambiguous. Initial split molecules are not repaired: call
/// [`make_molecules_whole`](kekule_core::structure::periodic::make_molecules_whole)
/// first when necessary. Apply before frame-dependent
/// alignment. This convention is not a universal prescription for diffusion
/// analysis under a fluctuating simulation cell.
///
/// # Errors
///
/// Returns [`UnwrapErrorKind::MissingCell`] for a frame without a cell,
/// [`UnwrapErrorKind::PeriodicAxesChanged`] when the periodic axes change,
/// [`UnwrapErrorKind::NonMonotonicTime`] when an available time decreases,
/// [`UnwrapErrorKind::AmbiguousDisplacement`] for an exact half-cell move,
/// [`UnwrapErrorKind::NumericalFailure`] for out-of-range coordinates, and
/// [`UnwrapErrorKind::Position`] or [`UnwrapErrorKind::Publication`] when the
/// result cannot be stored. On error the set is unchanged.
pub fn unwrap_trajectory(trajectory: &mut StructureSet) -> Result<(), UnwrapError> {
    let mut unwrapper = TrajectoryUnwrapper::new(trajectory.shared_topology());
    let positions = trajectory
        .iter()
        .enumerate()
        .map(|(index, geometry)| unwrapper.next_positions(index, geometry))
        .collect::<Result<Vec<_>, _>>()?;
    trajectory
        .replace_positions(positions)
        .map_err(UnwrapError::publication)
}

/// Sequential fractional-coordinate unwrapping with memory proportional to atom count.
///
/// Retain this object across frames and processing chunks. The first source index
/// may be any value; subsequent indices must be consecutive. Failed operations
/// change neither the caller's frame nor the unwrapping state, so a corrected
/// frame can be retried. Use [`Self::reset`] for a new independent sequence.
/// Available times must not decrease; missing times are allowed. This follows the
/// scientific convention and sampling assumptions of [`unwrap_trajectory`].
pub struct TrajectoryUnwrapper {
    topology: Arc<Topology>,
    previous: Option<PreviousFrame>,
}

impl fmt::Debug for TrajectoryUnwrapper {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("TrajectoryUnwrapper")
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

impl TrajectoryUnwrapper {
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
    /// Returns [`UnwrapErrorKind::TopologyMismatch`] when the frame is not
    /// bound to the unwrapper's layout, [`UnwrapErrorKind::NonSequentialFrame`]
    /// when `frame_index` does not follow [`Self::last_frame_index`], and
    /// otherwise the per-frame errors of [`unwrap_trajectory`].
    pub fn unwrap(&mut self, frame_index: usize, frame: &mut Geometry) -> Result<(), UnwrapError> {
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
    ) -> Result<Positions, UnwrapError> {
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
    ) -> Result<UnwrapStep, UnwrapError> {
        if !self.topology().shares_layout(source.topology()) {
            return Err(UnwrapError::topology_mismatch(frame_index));
        }
        if let Some(previous) = &self.previous {
            if previous.index.checked_add(1) != Some(frame_index) {
                return Err(UnwrapError::non_sequential_frame(
                    previous.index,
                    frame_index,
                ));
            }
        }
        let lattice = frame_lattice(source.cell().copied(), frame_index)?;
        let time = source.time().map(Time::as_ps);
        let mut last_time = time;
        if let Some(previous) = &self.previous {
            if previous.periodic != lattice.periodic_axes() {
                return Err(UnwrapError::periodic_axes_changed(frame_index));
            }
            if let (Some(before), Some(now)) = (previous.last_time, time) {
                if now < before {
                    return Err(UnwrapError::non_monotonic_time(frame_index));
                }
            }
            last_time = time.or(previous.last_time);
        }
        let mut fractional = Vec::with_capacity(self.topology.atom_count());
        let mut points = Vec::with_capacity(self.topology.atom_count());
        for (atom, point) in source.positions().values().iter().copied().enumerate() {
            let mut current = lattice
                .fractional_point(point)
                .map_err(|_| UnwrapError::numerical_failure(frame_index))?;
            let mut images = [0.0; 3];
            if let Some(previous) = &self.previous {
                for axis in 0..3 {
                    if lattice.periodic_axes()[axis] {
                        let delta = current[axis] - previous.fractional[atom][axis];
                        let image = checked_image(delta, frame_index)?;
                        if ((delta - image).abs() - 0.5).abs() <= 32.0 * f64::EPSILON {
                            return Err(UnwrapError::ambiguous_displacement(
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

/// The lattice of frame `frame`'s cell. Neither preparing a lattice nor
/// fractional coordinates search images, so every lattice failure is
/// numerical.
fn frame_lattice(cell: Option<PeriodicCell>, frame: usize) -> Result<Lattice, UnwrapError> {
    let cell = cell.ok_or_else(|| UnwrapError::missing_cell(frame))?;
    Lattice::new(cell).map_err(|_| UnwrapError::numerical_failure(frame))
}

fn positions(points: Vec<Point3>, frame: usize) -> Result<Positions, UnwrapError> {
    Positions::from_nm(points).map_err(|source| UnwrapError::position(frame, source))
}

fn checked_image(value: f64, frame: usize) -> Result<f64, UnwrapError> {
    if !value.is_finite() || value.abs() >= 2.0_f64.powi(52) {
        return Err(UnwrapError::numerical_failure(frame));
    }
    Ok(value.round())
}

/// `frame` viewed under `topology`, or a topology mismatch of frame
/// `frame_index` when it is not bound to it.
fn bound_frame<'a>(
    topology: &'a Arc<Topology>,
    frame: &'a Geometry,
    frame_index: usize,
) -> Result<StructureView<'a>, UnwrapError> {
    StructureView::new(topology, frame).map_err(|_| UnwrapError::topology_mismatch(frame_index))
}

fn publish_frame(frame: &mut Geometry, positions: &Positions) -> Result<(), UnwrapError> {
    frame
        .set_positions(positions.values())
        .map_err(UnwrapError::publication)
}
