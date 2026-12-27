//! Whole-molecule imaging and trajectory unwrapping over periodic cells, and
//! the periodic error type.

use crate::diagnostics::TopologyMismatch;
use std::fmt;

use crate::math::{Lattice, PeriodicCell, PeriodicCellError, Point3, Vector3};
use crate::structure::{
    AsStructureView, CoordinateError, DenseArrayError, MoleculePlan, OrderPlace, Positions,
    SetRequirement, StructureSet, StructureSetError,
};
use crate::topology::{AtomSelection, InstanceBondId, TopologyAtomIndex};
use crate::traj::FrameView;
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};

use super::{MoleculeImager, TrajectoryUnwrapper};

/// Failure to reconstruct or publish periodic coordinates.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PeriodicError {
    /// A frame has no periodic cell.
    MissingCell {
        /// The frame index.
        frame: usize,
    },
    /// The anchor selection ([`TopologyMismatch::Selection`]), the
    /// reference structure ([`TopologyMismatch::Reference`]), or a frame
    /// ([`TopologyMismatch::Frame`]) belongs to another topology layout.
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
    /// Imaging was requested with no anchor atom.
    EmptyAnchors,
    /// Selected shortest bond images do not form a consistent finite molecule (e.g. a winding ring).
    InconsistentBondImages {
        /// The frame index.
        frame: usize,
        /// The bond whose images are inconsistent.
        bond: InstanceBondId,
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
        atom: TopologyAtomIndex,
        /// The cell axis (0, 1 or 2) of the ambiguity.
        axis: usize,
    },
    /// An ill-conditioned cell requires more lattice images than the bounded
    /// nearest-image search examines.
    LimitExceeded {
        /// The frame whose cell is ill-conditioned.
        frame: usize,
        /// The exceeded bound of lattice images.
        limit: crate::diagnostics::LimitExceeded,
    },
    /// A periodic coordinate calculation exceeds numerical precision or
    /// range.
    NumericalFailure {
        /// The frame index.
        frame: usize,
    },
    /// A frame's positions are invalid; see the source.
    Position {
        /// The frame index.
        frame: usize,
        /// The position failure.
        source: Box<DenseArrayError>,
    },
    /// Valid positions could not be published into the destination.
    Publication(StructureSetError),
}

impl fmt::Display for PeriodicError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingCell { frame } => write!(f, "Frame {frame} has no periodic cell."),
            Self::TopologyMismatch(mismatch) => mismatch.fmt(f),
            Self::NonSequentialFrame { previous, frame } => write!(
                f,
                "Frame {frame} does not follow frame {previous}."
            ),
            Self::NonMonotonicTime { frame } => {
                write!(f, "Time decreases at frame {frame}.")
            }
            Self::EmptyAnchors => f.write_str("No anchor atom is selected."),
            Self::InconsistentBondImages { frame, bond } => write!(
                f,
                "The periodic images around {bond} in frame {frame} are inconsistent."
            ),
            Self::PeriodicAxesChanged { frame } => {
                write!(f, "The periodic axes change at frame {frame}.")
            }
            Self::AmbiguousDisplacement { frame, atom, axis } => write!(
                f,
                "The displacement of {atom} along cell axis {} in frame {frame} is half a cell. Its image is ambiguous.",
                ["a", "b", "c"].get(*axis).copied().unwrap_or("?")
            ),
            Self::LimitExceeded { frame, limit } => write!(
                f,
                "The nearest-image search in frame {frame} exceeded its {}.",
                limit.describe()
            ),
            Self::NumericalFailure { frame } => write!(
                f,
                "A periodic coordinate in frame {frame} exceeds the precision or range of double-precision numbers."
            ),
            Self::Position { frame, .. } => write!(f, "Frame {frame} has invalid positions."),
            Self::Publication(_) => f.write_str("Cannot publish the periodic coordinates."),
        }
    }
}

impl std::error::Error for PeriodicError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Position { source, .. } => Some(source.as_ref()),
            Self::Publication(source) => Some(source),
            _ => None,
        }
    }
}

/// Makes each bonded molecule whole independently in every frame.
///
/// The first atom of each molecule stays at its original position; other atoms
/// are placed using shortest Cartesian bond images. All bonds, including ring
/// closures, must agree with the reconstruction. Molecules are neither centered
/// nor joined to other molecules. This does not establish continuity across time.
/// [`Structure::make_molecules_whole`](crate::structure::Structure::make_molecules_whole)
/// does the same to one structure.
///
/// # Errors
///
/// Returns [`PeriodicError::MissingCell`] for a frame without a cell,
/// [`PeriodicError::InconsistentBondImages`] when bond images disagree,
/// [`PeriodicError::LimitExceeded`] or [`PeriodicError::NumericalFailure`] for
/// an ill-conditioned cell or out-of-range coordinates, and
/// [`PeriodicError::Position`] or [`PeriodicError::Publication`] when the
/// result cannot be stored. On error the set is unchanged.
pub fn make_molecules_whole(trajectory: &mut StructureSet) -> Result<(), PeriodicError> {
    require_in_memory(trajectory)?;
    let positions = whole_positions(trajectory, None)?;
    publish(trajectory, positions)
}

/// Images whole molecules around explicitly selected anchors in every frame.
///
/// Every molecule containing a selected atom becomes an anchor. Other anchors
/// are placed at their nearest centroid image to the first anchor in topology
/// order. The combined geometric center of all atoms in the anchor molecules
/// is moved to the cell center along periodic axes. Other whole molecules are
/// placed at their nearest centroid image to that combined center. No anchor
/// heuristics are used.
///
/// This includes making molecules whole. It is a per-frame centering operation,
/// not temporal unwrapping. Coordinates along nonperiodic fractional axes remain
/// unchanged; a molecule may extend outside the primary cell.
///
/// # Errors
///
/// Returns [`PeriodicError::TopologyMismatch`] when `anchors`
/// belongs to another layout, [`PeriodicError::EmptyAnchors`] when it selects
/// no atom, and the errors of [`make_molecules_whole`]. On error the set is
/// unchanged.
pub fn image_molecules(
    trajectory: &mut StructureSet,
    anchors: &AtomSelection,
) -> Result<(), PeriodicError> {
    require_in_memory(trajectory)?;
    let positions = whole_positions(trajectory, Some(anchors))?;
    publish(trajectory, positions)
}

/// Moves each molecule of every frame to its periodic image nearest the same
/// molecule in `reference`.
///
/// Each bonded molecule of a frame is translated as a whole by the lattice
/// vector of the frame's own cell that brings its geometric center nearest,
/// by the exact Cartesian nearest-image search, to the center of the same
/// molecule in `reference`. Positions change only by lattice vectors, so each
/// frame stays the same periodic system; the frame's cell, velocities, forces,
/// time, step, and properties are retained.
///
/// Molecules rather than atoms are imaged, as in [`image_molecules`], so that
/// molecules made whole by earlier steps stay whole: per-atom images would
/// split a molecule whose atoms lie on either side of a half-cell distance from
/// the reference. Make molecules whole in both structures first (see
/// [`make_molecules_whole`]), or the centers are not meaningful; this function
/// does not repair split molecules.
///
/// The frame's cell defines the images. The reference's cell is not used, so
/// the reference may have a different cell or none; with a changing cell, the
/// nearest image is the nearest under the frame's cell. A frame without a cell
/// is an error. Ties between equally near images are resolved
/// deterministically. This is a per-frame operation, independent of frame
/// order and unlike [`unwrap_trajectory`] free of temporal state. To image onto
/// a frame of the same set, retain a copy of it first, for example with
/// `trajectory.get(0).unwrap().to_structure()`.
///
/// # Errors
///
/// Returns [`PeriodicError::TopologyMismatch`] when `reference` does
/// not share the set's layout, [`PeriodicError::MissingCell`] for a
/// frame without a cell, [`PeriodicError::LimitExceeded`] or
/// [`PeriodicError::NumericalFailure`] for an ill-conditioned cell or
/// out-of-range coordinates, and [`PeriodicError::Position`] or
/// [`PeriodicError::Publication`] when the result cannot be stored. On error
/// the set is unchanged.
pub fn image_onto(
    trajectory: &mut StructureSet,
    reference: &(impl AsStructureView + ?Sized),
) -> Result<(), PeriodicError> {
    require_in_memory(trajectory)?;
    let imager = MoleculeImager::new(trajectory.shared_topology());
    let reference = reference.as_structure_view();
    let positions = trajectory
        .iter()
        .enumerate()
        .map(|(index, item)| imager.reference_positions(index, item.as_structure_view(), reference))
        .collect::<Result<Vec<_>, _>>()?;
    publish(trajectory, positions)
}

/// Unwraps a trajectory through time using fractional-coordinate continuity.
///
/// The geometries are the frames, in set order, and the times of a time order
/// are their times; a set of another order or none has no times. Frame zero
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
/// [`make_molecules_whole`] first when necessary. Apply before frame-dependent
/// alignment. This convention is not a universal prescription for diffusion
/// analysis under a fluctuating simulation cell.
///
/// # Errors
///
/// Returns [`PeriodicError::MissingCell`] for a frame without a cell,
/// [`PeriodicError::PeriodicAxesChanged`] when the periodic axes change,
/// [`PeriodicError::NonMonotonicTime`] when an available time decreases,
/// [`PeriodicError::AmbiguousDisplacement`] for an exact half-cell move,
/// [`PeriodicError::NumericalFailure`] for out-of-range coordinates, and
/// [`PeriodicError::Position`] or [`PeriodicError::Publication`] when the
/// result cannot be stored. On error the set is unchanged.
pub fn unwrap_trajectory(trajectory: &mut StructureSet) -> Result<(), PeriodicError> {
    require_in_memory(trajectory)?;
    let mut unwrapper = TrajectoryUnwrapper::new(trajectory.shared_topology());
    let positions = trajectory
        .iter()
        .enumerate()
        .map(|(index, geometry)| {
            let time = match geometry.place() {
                Some(OrderPlace::Time { time, .. }) => time,
                _ => None,
            };
            let frame =
                FrameView::bound(geometry.topology_handle(), geometry.payload(), time, None);
            unwrapper.next_positions(index, frame)
        })
        .collect::<Result<Vec<_>, _>>()?;
    publish(trajectory, positions)
}

fn whole_positions(
    trajectory: &StructureSet,
    anchors: Option<&AtomSelection>,
) -> Result<Vec<Positions>, PeriodicError> {
    let imager = MoleculeImager::new(trajectory.shared_topology());
    let anchors = anchors
        .map(|selection| imager.anchor_groups(selection))
        .transpose()?;
    trajectory
        .iter()
        .enumerate()
        .map(|(index, item)| {
            imager.frame_positions(index, item.as_structure_view(), anchors.as_deref())
        })
        .collect()
}

/// Imaging rewrites every geometry in place, so a set over a file fails
/// before any is read, as its publication would.
fn require_in_memory(trajectory: &StructureSet) -> Result<(), PeriodicError> {
    if trajectory.is_in_memory() {
        Ok(())
    } else {
        Err(PeriodicError::Publication(SetRequirement::InMemory.into()))
    }
}

fn publish(trajectory: &mut StructureSet, positions: Vec<Positions>) -> Result<(), PeriodicError> {
    trajectory
        .replace_positions(positions)
        .map_err(PeriodicError::Publication)
}

pub(super) fn positions(points: Vec<Point3>, frame: usize) -> Result<Positions, PeriodicError> {
    Positions::new(Quantity::new(points, CANONICAL_LENGTH_UNIT)).map_err(|source| {
        PeriodicError::Position {
            frame,
            source: Box::new(source),
        }
    })
}

/// Imaging whole molecules. The frame of an operation only names the one its
/// errors report.
impl MoleculePlan {
    /// Adds each atom of `points`, its molecule moved to the periodic image
    /// nearest the same molecule in `reference` as [`Self::image_onto`]
    /// moves it, to the atom's entry of `sum`. An imaged atom that is not
    /// finite fails as the frame's position, and `sum` is then partly added.
    pub(super) fn add_imaged_onto(
        &self,
        points: &[Point3],
        reference: &[Point3],
        lattice: &Lattice,
        frame: usize,
        sum: &mut [Vector3],
    ) -> Result<(), PeriodicError> {
        for group in &self.groups {
            let delta = center(points, group, frame)? - center(reference, group, frame)?;
            let (_, images) = lattice
                .nearest_image_canonical(delta)
                .map_err(|error| cell_error(error, frame))?;
            let shift = lattice.cartesian_canonical(images.map(|n| n as f64));
            for &atom in group {
                let imaged = points[atom] - shift;
                if !imaged.is_finite() {
                    return Err(PeriodicError::Position {
                        frame,
                        source: Box::new(DenseArrayError::NonFinite { index: atom }),
                    });
                }
                sum[atom] += imaged - Point3::origin();
            }
        }
        Ok(())
    }

    pub(super) fn image_onto(
        &self,
        points: &mut [Point3],
        reference: &[Point3],
        lattice: &Lattice,
        frame: usize,
    ) -> Result<(), PeriodicError> {
        for group in &self.groups {
            let delta = center(points, group, frame)? - center(reference, group, frame)?;
            let (_, images) = lattice
                .nearest_image_canonical(delta)
                .map_err(|error| cell_error(error, frame))?;
            let shift = lattice.cartesian_canonical(images.map(|n| n as f64));
            for &atom in group {
                points[atom] = points[atom] - shift;
            }
        }
        Ok(())
    }

    pub(super) fn image(
        &self,
        points: &mut [Point3],
        lattice: &Lattice,
        frame: usize,
        anchors: &[bool],
    ) -> Result<(), PeriodicError> {
        let first = anchors
            .iter()
            .position(|selected| *selected)
            .expect("nonempty checked anchors");
        let first_center = center(points, &self.groups[first], frame)?;
        for (group, &anchor) in self.groups.iter().zip(anchors) {
            if anchor {
                let delta = center(points, group, frame)? - first_center;
                let shift = lattice
                    .minimum_image_canonical(delta)
                    .map_err(|error| cell_error(error, frame))?
                    - delta;
                for &atom in group {
                    points[atom] = points[atom] + shift;
                }
            }
        }
        let anchor_atoms: Vec<_> = self
            .groups
            .iter()
            .zip(anchors)
            .filter(|(_, anchor)| **anchor)
            .flat_map(|(atoms, _)| atoms.iter().copied())
            .collect();
        let anchor_center = center(points, &anchor_atoms, frame)?;
        let fractional = lattice
            .fractional_point_canonical(anchor_center)
            .map_err(|error| cell_error(error, frame))?;
        let periodic = lattice.periodic_axes();
        let shift = lattice.cartesian_canonical(std::array::from_fn(|axis| {
            if periodic[axis] {
                0.5 - fractional[axis]
            } else {
                0.0
            }
        }));
        for point in points.iter_mut() {
            *point = *point + shift;
        }
        let anchor_center = anchor_center + shift;
        for (group, &anchor) in self.groups.iter().zip(anchors) {
            if !anchor {
                let delta = center(points, group, frame)? - anchor_center;
                let shift = lattice
                    .minimum_image_canonical(delta)
                    .map_err(|error| cell_error(error, frame))?
                    - delta;
                for &atom in group {
                    points[atom] = points[atom] + shift;
                }
            }
        }
        Ok(())
    }
}

fn center(points: &[Point3], atoms: &[usize], frame: usize) -> Result<Point3, PeriodicError> {
    let scale = 1.0 / atoms.len() as f64;
    let mut mean = Vector3::zero();
    for &atom in atoms {
        mean += (points[atom] - Point3::origin()) * scale;
    }
    if !mean.is_finite() {
        return Err(PeriodicError::NumericalFailure { frame });
    }
    Ok(Point3::origin() + mean)
}

/// The lattice of frame `frame`'s cell.
pub(super) fn frame_lattice(
    cell: Option<PeriodicCell>,
    frame: usize,
) -> Result<Lattice, PeriodicError> {
    let cell = cell.ok_or(PeriodicError::MissingCell { frame })?;
    Lattice::new(cell).map_err(|error| cell_error(error, frame))
}

/// A lattice failure of frame `frame`. Canonical lengths cannot fail on
/// units, so every other failure is numerical.
pub(super) fn cell_error(error: PeriodicCellError, frame: usize) -> PeriodicError {
    match error {
        PeriodicCellError::LimitExceeded(limit) => PeriodicError::LimitExceeded { frame, limit },
        _ => PeriodicError::NumericalFailure { frame },
    }
}

/// A failure to make the molecules of frame `frame` whole.
pub(super) fn whole_error(error: CoordinateError, frame: usize) -> PeriodicError {
    match error {
        CoordinateError::InconsistentBondImages(bond) => {
            PeriodicError::InconsistentBondImages { frame, bond }
        }
        CoordinateError::LimitExceeded(limit) => PeriodicError::LimitExceeded { frame, limit },
        _ => PeriodicError::NumericalFailure { frame },
    }
}

pub(super) fn checked_image(value: f64, frame: usize) -> Result<f64, PeriodicError> {
    if !value.is_finite() || value.abs() >= 2.0_f64.powi(52) {
        return Err(PeriodicError::NumericalFailure { frame });
    }
    Ok(value.round())
}

#[cfg(test)]
mod tests;
