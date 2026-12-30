//! Whole-molecule imaging over periodic cells, and the periodic error type.

use std::fmt;
use std::sync::Arc;

use crate::diagnostics::TopologyMismatch;
use crate::math::{Lattice, PeriodicCell, PeriodicCellError, Point3, Vector3};
use crate::topology::{AtomSelection, BondIndex, Topology};

use crate::structure::{
    AsStructureView, DenseArrayError, Geometry, Positions, Structure, StructureSet,
    StructureSetError, StructureView,
};

use super::plan::MoleculePlan;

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
    /// Imaging was requested with no anchor atom.
    EmptyAnchors,
    /// Selected shortest bond images do not form a consistent finite molecule (e.g. a winding ring).
    InconsistentBondImages {
        /// The frame index.
        frame: usize,
        /// The bond whose images are inconsistent.
        bond: BondIndex,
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
            Self::EmptyAnchors => f.write_str("No anchor atom is selected."),
            Self::InconsistentBondImages { frame, bond } => write!(
                f,
                "The periodic images around {bond} in frame {frame} are inconsistent."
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
/// [`make_structure_whole`] does the same to one structure, and
/// [`MoleculeImager::make_whole`] to one geometry.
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
/// order and unlike unwrapping free of temporal state. To image onto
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
    let imager = MoleculeImager::new(trajectory.shared_topology());
    let reference = reference.as_structure_view();
    let positions = trajectory
        .iter()
        .enumerate()
        .map(|(index, item)| imager.reference_positions(index, item.as_structure_view(), reference))
        .collect::<Result<Vec<_>, _>>()?;
    publish(trajectory, positions)
}

/// Makes each bonded molecule of `structure` whole, as
/// [`make_molecules_whole`] does to every frame of a set.
///
/// ```
/// use kekule::math::{PeriodicCell, Point3, Vector3};
/// use kekule::smiles;
/// use kekule::structure::{periodic, Positions, Structure};
///
/// // The C-C bond of an ethane crosses the boundary of a 1 nm cell.
/// let points = [Point3::new(0.125, 0.0, 0.0), Point3::new(0.875, 0.0, 0.0)];
/// let positions = Positions::from_nm(points)?;
/// let mut structure = Structure::new(smiles::to_topology("CC")?, positions)?;
/// let lengths = Vector3::new(1.0, 1.0, 1.0);
/// let cell = PeriodicCell::orthorhombic(lengths, [true; 3])?;
/// structure.geometry_mut().set_cell(Some(cell));
///
/// periodic::make_structure_whole(&mut structure)?;
/// let moved = structure.positions().get(1).unwrap();
/// assert_eq!(moved, Point3::new(-0.125, 0.0, 0.0));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// The errors of [`make_molecules_whole`], naming the structure frame 0. On
/// error the structure is unchanged.
pub fn make_structure_whole(structure: &mut Structure) -> Result<(), PeriodicError> {
    let imager = MoleculeImager::new(structure.shared_topology());
    let positions = imager.frame_positions(0, structure.as_structure_view(), None)?;
    publish_structure(structure, &positions)
}

/// Images the whole molecules of `structure` around the selected anchors, as
/// [`image_molecules`] does to every frame of a set.
///
/// # Errors
///
/// The errors of [`image_molecules`], naming the structure frame 0. On error
/// the structure is unchanged.
pub fn image_structure(
    structure: &mut Structure,
    anchors: &AtomSelection,
) -> Result<(), PeriodicError> {
    let imager = MoleculeImager::new(structure.shared_topology());
    let anchors = imager.anchor_groups(anchors)?;
    let positions = imager.frame_positions(0, structure.as_structure_view(), Some(&anchors))?;
    publish_structure(structure, &positions)
}

/// Moves each molecule of `structure` to its periodic image nearest the same
/// molecule in `reference`, as [`image_onto`] does to every frame of a set.
///
/// # Errors
///
/// The errors of [`image_onto`], naming the structure frame 0. On error the
/// structure is unchanged.
pub fn image_structure_onto(
    structure: &mut Structure,
    reference: &(impl AsStructureView + ?Sized),
) -> Result<(), PeriodicError> {
    let imager = MoleculeImager::new(structure.shared_topology());
    let positions = imager.reference_positions(
        0,
        structure.as_structure_view(),
        reference.as_structure_view(),
    )?;
    publish_structure(structure, &positions)
}

fn publish_structure(
    structure: &mut Structure,
    positions: &Positions,
) -> Result<(), PeriodicError> {
    structure
        .geometry_mut()
        .set_positions(positions.values())
        .map_err(|error| PeriodicError::Publication(StructureSetError::Geometry(error)))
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

fn publish(trajectory: &mut StructureSet, positions: Vec<Positions>) -> Result<(), PeriodicError> {
    trajectory
        .replace_positions(positions)
        .map_err(PeriodicError::Publication)
}

fn positions(points: Vec<Point3>, frame: usize) -> Result<Positions, PeriodicError> {
    Positions::from_nm(points).map_err(|source| PeriodicError::Position {
        frame,
        source: Box::new(source),
    })
}

/// Imaging whole molecules. The frame of an operation only names the one its
/// errors report.
impl MoleculePlan {
    fn image_onto(
        &self,
        points: &mut [Point3],
        reference: &[Point3],
        lattice: &Lattice,
        frame: usize,
    ) -> Result<(), PeriodicError> {
        for group in &self.groups {
            let delta = center(points, group, frame)? - center(reference, group, frame)?;
            let (_, images) = lattice
                .nearest_image(delta)
                .map_err(|error| cell_error(error, frame))?;
            let shift = lattice.cartesian(images.map(|n| n as f64));
            for &atom in group {
                points[atom] = points[atom] - shift;
            }
        }
        Ok(())
    }

    fn image(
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
                    .minimum_image(delta)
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
            .fractional_point(anchor_center)
            .map_err(|error| cell_error(error, frame))?;
        let periodic = lattice.periodic_axes();
        let shift = lattice.cartesian(std::array::from_fn(|axis| {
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
                    .minimum_image(delta)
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
fn frame_lattice(cell: Option<PeriodicCell>, frame: usize) -> Result<Lattice, PeriodicError> {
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

/// A reusable bond traversal for making molecules whole and imaging them.
///
/// The plan binds one topology layout. Operations are independent between frames;
/// `frame_index` is the caller's zero-based source index for error reporting.
/// All non-position state is retained. These are the same operations used by
/// [`make_molecules_whole`], [`image_molecules`], and [`image_onto`].
pub struct MoleculeImager {
    topology: Arc<Topology>,
    plan: MoleculePlan,
}

impl fmt::Debug for MoleculeImager {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("MoleculeImager")
            .field("atom_count", &self.topology.atom_count())
            .finish_non_exhaustive()
    }
}

impl MoleculeImager {
    /// Plans the bonded molecules of `topology` once for reuse across frames.
    pub fn new(topology: impl Into<Arc<Topology>>) -> Self {
        let topology = topology.into();
        let plan = MoleculePlan::new(&topology);
        Self { topology, plan }
    }

    /// The topology whose layout every frame must share.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// Makes every bonded molecule of `frame` whole.
    ///
    /// # Errors
    ///
    /// Returns [`PeriodicError::TopologyMismatch`] when the frame is not
    /// bound to the imager's layout, and otherwise the per-frame errors of
    /// [`make_molecules_whole`]. On error the frame is unchanged.
    pub fn make_whole(
        &self,
        frame_index: usize,
        frame: &mut Geometry,
    ) -> Result<(), PeriodicError> {
        let view = bound_frame(&self.topology, frame, frame_index)?;
        let positions = self.frame_positions(frame_index, view, None)?;
        publish_frame(frame, &positions)
    }

    /// Images whole molecules of `frame` around the selected anchors.
    ///
    /// # Errors
    ///
    /// Returns [`PeriodicError::TopologyMismatch`] or
    /// [`PeriodicError::EmptyAnchors`] for mismatched inputs, and otherwise the per-frame errors of
    /// [`image_molecules`]. On error the frame is unchanged.
    pub fn image(
        &self,
        frame_index: usize,
        frame: &mut Geometry,
        anchors: &AtomSelection,
    ) -> Result<(), PeriodicError> {
        let anchors = self.anchor_groups(anchors)?;
        let view = bound_frame(&self.topology, frame, frame_index)?;
        let positions = self.frame_positions(frame_index, view, Some(&anchors))?;
        publish_frame(frame, &positions)
    }

    /// Moves each molecule of `frame` to its periodic image nearest the same
    /// molecule in `reference`, as [`image_onto`] does.
    ///
    /// The reference is any borrowed structure of the same layout, such as a
    /// geometry of a set or a view of another streamed frame, from
    /// before or after this frame: frames can be imaged onto each other in any
    /// order. To image a window of frames onto frame `i`, image each of them
    /// onto a view of frame `i`.
    ///
    /// ```
    /// use std::sync::Arc;
    ///
    /// use kekule::math::{PeriodicCell, Point3, Vector3};
    /// use kekule::structure::{Positions, Geometry, StructureSet};
    /// use kekule::smiles;
    /// use kekule::structure::periodic::MoleculeImager;
    ///
    /// let topology = Arc::new(smiles::to_topology("[He]")?);
    /// let lengths = Vector3::new(1.0, 1.0, 1.0);
    /// let cell = PeriodicCell::orthorhombic(lengths, [true; 3])?;
    /// // Between two frames, a helium atom crosses the x boundary of a 1 nm cell.
    /// let frames = [0.95, 0.05].map(|x| {
    ///     let points = vec![Point3::new(x, 0.5, 0.5)];
    ///     let positions = Positions::from_nm(points).unwrap();
    ///     Geometry::new(positions).with_cell(cell)
    /// });
    /// let trajectory = StructureSet::from_geometries(Arc::clone(&topology), frames)?;
    ///
    /// let imager = MoleculeImager::new(Arc::clone(&topology));
    /// let mut frame = trajectory.geometries()[1].clone();
    /// imager.image_onto(1, &mut frame, &trajectory.get(0).unwrap())?;
    /// let x = frame.positions().get(0).unwrap().x;
    /// assert!((x - 1.05).abs() < 1.0e-12);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`PeriodicError::TopologyMismatch`] when the frame is not
    /// bound to the imager's layout, and otherwise the errors of
    /// [`image_onto`]. On error the frame is unchanged.
    pub fn image_onto(
        &self,
        frame_index: usize,
        frame: &mut Geometry,
        reference: &(impl AsStructureView + ?Sized),
    ) -> Result<(), PeriodicError> {
        let view = bound_frame(&self.topology, frame, frame_index)?;
        let positions =
            self.reference_positions(frame_index, view, reference.as_structure_view())?;
        publish_frame(frame, &positions)
    }

    fn reference_positions(
        &self,
        frame_index: usize,
        source: StructureView<'_>,
        reference: StructureView<'_>,
    ) -> Result<Positions, PeriodicError> {
        if !self.topology().shares_layout(reference.topology()) {
            return Err(PeriodicError::TopologyMismatch(TopologyMismatch::Reference));
        }
        if !self.topology().shares_layout(source.topology()) {
            return Err(PeriodicError::TopologyMismatch(TopologyMismatch::Frame(
                frame_index,
            )));
        }
        let lattice = frame_lattice(source.cell().copied(), frame_index)?;
        let source = source.positions().values();
        let reference = reference.positions().values();
        let mut points = source.to_vec();
        self.plan
            .image_onto(&mut points, reference, &lattice, frame_index)?;
        positions(points, frame_index)
    }

    fn anchor_groups(&self, anchors: &AtomSelection) -> Result<Vec<bool>, PeriodicError> {
        if !self.topology().shares_layout(anchors.topology()) {
            return Err(PeriodicError::TopologyMismatch(TopologyMismatch::Selection));
        }
        if anchors.indices().is_empty() {
            return Err(PeriodicError::EmptyAnchors);
        }
        let mut selected = vec![false; self.plan.groups.len()];
        for index in anchors.indices() {
            selected[self.plan.atom_group[index.index()]] = true;
        }
        Ok(selected)
    }

    fn frame_positions(
        &self,
        frame_index: usize,
        source: StructureView<'_>,
        anchors: Option<&[bool]>,
    ) -> Result<Positions, PeriodicError> {
        if !self.topology().shares_layout(source.topology()) {
            return Err(PeriodicError::TopologyMismatch(TopologyMismatch::Frame(
                frame_index,
            )));
        }
        let lattice = frame_lattice(source.cell().copied(), frame_index)?;
        let mut points = source.positions().values().to_vec();
        self.plan.make_whole(&mut points, &lattice, frame_index)?;
        if let Some(anchors) = anchors {
            self.plan
                .image(&mut points, &lattice, frame_index, anchors)?;
        }
        positions(points, frame_index)
    }
}

/// `frame` viewed under `topology`, or a topology mismatch of frame
/// `frame_index` when it is not bound to it.
fn bound_frame<'a>(
    topology: &'a Arc<Topology>,
    frame: &'a Geometry,
    frame_index: usize,
) -> Result<StructureView<'a>, PeriodicError> {
    StructureView::new(topology, frame)
        .map_err(|_| PeriodicError::TopologyMismatch(TopologyMismatch::Frame(frame_index)))
}

fn publish_frame(frame: &mut Geometry, positions: &Positions) -> Result<(), PeriodicError> {
    frame
        .set_positions(positions.values())
        .map_err(|error| PeriodicError::Publication(StructureSetError::Geometry(error)))
}

#[cfg(test)]
mod tests;
