//! The atoms of a crystal's other copies that lie near a structure.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use crate::diagnostics::{Cancellation, LimitExceeded, Resource};
use crate::math::{bounding_box, Point3, PointGrid};
use crate::parallel::{map_ranges, Run};
use crate::structure::{Positions, Structure};
use crate::topology::{Topology, TopologyAtomIndex};
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};

use super::lattice::Placement;
use super::{Crystal, CrystalError, SymmetryCopy};

/// The most copies of a structure a search considers: operations times the
/// cell translations that can reach it.
const MAX_COPIES: usize = 1_000_000;

/// The fewest atoms a thread places: fewer, some ten milliseconds of work,
/// are not worth starting one.
const MIN_ATOMS_PER_THREAD: usize = 500_000;

/// An atom whose copy lies this near to the atom itself, in nm, sits on a
/// symmetry element: both are one atom, as a water or an ion on a twofold
/// axis is, and the copy is no neighbour. Atoms cannot be this close.
const SPECIAL_POSITION_DISTANCE: f64 = 0.05;

/// The symmetry mates of a structure: the atoms of the crystal's other
/// copies within a distance of an atom of the structure, found by
/// [`symmetry_mates`].
///
/// Mates are ordered by copy, operation first and then the cells along a, b
/// and c, and within a copy by source atom, whatever threads found them.
#[derive(Debug, Clone)]
pub struct SymmetryMates {
    topology: Arc<Topology>,
    crystal: Crystal,
    copies: Vec<SymmetryCopy>,
    atoms: Vec<TopologyAtomIndex>,
    atom_copies: Vec<usize>,
    positions: Positions,
    special_positions: Vec<SpecialPosition>,
}

impl SymmetryMates {
    /// The crystal the mates are copies of.
    pub const fn crystal(&self) -> &Crystal {
        &self.crystal
    }

    /// The topology of the structure the mates were found for.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// The copies that hold a mate, in order.
    pub fn copies(&self) -> &[SymmetryCopy] {
        &self.copies
    }

    /// The number of mates.
    pub fn atom_count(&self) -> usize {
        self.atoms.len()
    }

    /// The source atom of each mate: the atom of the structure it is a copy
    /// of.
    pub fn atoms(&self) -> &[TopologyAtomIndex] {
        &self.atoms
    }

    /// The copy of each mate, as its index in [`Self::copies`].
    pub fn atom_copies(&self) -> &[usize] {
        &self.atom_copies
    }

    /// The position of each mate.
    pub const fn positions(&self) -> &Positions {
        &self.positions
    }

    /// The mates, in order.
    pub fn mates(&self) -> impl ExactSizeIterator<Item = SymmetryMate> + '_ {
        let positions = self.positions.values().into_value();
        self.atoms.iter().zip(&self.atom_copies).zip(positions).map(
            |((&atom, &copy), &position)| SymmetryMate {
                atom,
                copy: self.copies[copy],
                position,
            },
        )
    }

    /// The atoms on special positions: each atom that a copy other than the
    /// structure itself places within 0.5 Å of where it is, with that copy.
    /// Such a copy of the atom is the atom, and is not among the mates.
    pub fn special_positions(&self) -> &[SpecialPosition] {
        &self.special_positions
    }

    pub(crate) fn shared_topology(&self) -> &Arc<Topology> {
        &self.topology
    }
}

/// One symmetry mate: a copy of an atom of the structure.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SymmetryMate {
    atom: TopologyAtomIndex,
    copy: SymmetryCopy,
    position: Point3,
}

impl SymmetryMate {
    /// The atom of the structure the mate is a copy of.
    pub const fn atom(&self) -> TopologyAtomIndex {
        self.atom
    }

    /// The copy that holds the mate.
    pub const fn copy(&self) -> SymmetryCopy {
        self.copy
    }

    /// Where the mate is.
    pub fn position(&self) -> Quantity<Point3> {
        Quantity::new(self.position, CANONICAL_LENGTH_UNIT)
    }
}

/// An atom on a special position: a symmetry operation places it onto
/// itself.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct SpecialPosition {
    atom: TopologyAtomIndex,
    copy: SymmetryCopy,
}

impl SpecialPosition {
    /// The atom.
    pub const fn atom(&self) -> TopologyAtomIndex {
        self.atom
    }

    /// A copy that places the atom onto itself.
    pub const fn copy(&self) -> SymmetryCopy {
        self.copy
    }
}

/// The symmetry mates of `structure` in `crystal`: every atom of another
/// copy of the structure, under an operation of the space group and a
/// translation of whole cells, that lies within `distance` of an atom of
/// the structure.
///
/// The structure's own cell, if it has one, plays no part: the crystal's
/// cell places the copies. An atom on a special position does not come back
/// as its own neighbour; see [`SymmetryMates::special_positions`].
///
/// # Errors
///
/// [`CrystalError::Distance`] when `distance` is not a positive, finite
/// length, and [`CrystalError::CopyLimit`] when more than a million copies
/// can reach the structure.
pub fn symmetry_mates(
    structure: &Structure,
    crystal: &Crystal,
    distance: Quantity<f64>,
) -> Result<SymmetryMates, CrystalError> {
    symmetry_mates_with(structure, crystal, distance, Run::default())
}

/// [`symmetry_mates`] under a [`Run`]: copies are searched on the run's
/// executor, and the result is the same for every executor.
///
/// # Errors
///
/// As [`symmetry_mates`], and [`CrystalError::Cancelled`] once the run's
/// cancellation is requested.
pub fn symmetry_mates_with(
    structure: &Structure,
    crystal: &Crystal,
    distance: Quantity<f64>,
    run: Run<'_>,
) -> Result<SymmetryMates, CrystalError> {
    let cutoff = distance
        .value_in(CANONICAL_LENGTH_UNIT)
        .map_err(|error| CrystalError::Distance(Some(error)))?;
    if !cutoff.is_finite() || cutoff <= 0.0 {
        return Err(CrystalError::Distance(None));
    }
    let points = structure.positions().values().into_value();
    let found = search(points, crystal, cutoff, run, MIN_ATOMS_PER_THREAD)?;
    let mut copies = Vec::new();
    let mut atoms = Vec::new();
    let mut atom_copies = Vec::new();
    let mut positions = Vec::new();
    let mut special_positions = Vec::new();
    // The copies of an atom on a special position coincide in groups, each
    // one atom of the crystal: the first copy of a group stands for it.
    let special = found
        .iter()
        .flat_map(|copy| copy.special.iter().copied())
        .collect::<HashSet<_>>();
    let mut coincident = HashMap::<TopologyAtomIndex, Vec<Point3>>::new();
    let special_squared = SPECIAL_POSITION_DISTANCE * SPECIAL_POSITION_DISTANCE;
    for copy in found {
        special_positions.extend(copy.special.iter().map(|&atom| SpecialPosition {
            atom,
            copy: copy.copy,
        }));
        let first = atoms.len();
        for (atom, position) in copy.mates {
            if special.contains(&atom) {
                let seen = coincident.entry(atom).or_default();
                if seen
                    .iter()
                    .any(|earlier| squared_distance(earlier, &position) <= special_squared)
                {
                    continue;
                }
                seen.push(position);
            }
            atoms.push(atom);
            atom_copies.push(copies.len());
            positions.push(position);
        }
        if atoms.len() > first {
            copies.push(copy.copy);
        }
    }
    let positions = Positions::from_vec(Quantity::new(positions, CANONICAL_LENGTH_UNIT))
        .expect("images of finite positions within a distance are finite");
    Ok(SymmetryMates {
        topology: structure.shared_topology(),
        crystal: crystal.clone(),
        copies,
        atoms,
        atom_copies,
        positions,
        special_positions,
    })
}

/// What one copy holds near the structure.
#[derive(Debug, PartialEq)]
pub(super) struct FoundCopy {
    pub(super) copy: SymmetryCopy,
    /// Source atom and position of each mate, by source atom.
    pub(super) mates: Vec<(TopologyAtomIndex, Point3)>,
    /// The atoms the copy places onto themselves.
    pub(super) special: Vec<TopologyAtomIndex>,
}

/// The copies with a mate or an atom on a special position, in order. A
/// thread of the run's executor takes copies that place at least
/// `min_atoms_per_thread` atoms between them.
pub(super) fn search(
    points: &[Point3],
    crystal: &Crystal,
    cutoff: f64,
    run: Run<'_>,
    min_atoms_per_thread: usize,
) -> Result<Vec<FoundCopy>, CrystalError> {
    if points.is_empty() {
        return Ok(Vec::new());
    }
    let lattice = crystal.lattice();
    let fractional = points
        .iter()
        .map(|&point| {
            lattice
                .fractional_point_canonical(point)
                .expect("finite positions have finite fractional coordinates")
        })
        .collect::<Vec<_>>();
    let (low, high) = fractional.iter().fold(
        ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
        |(low, high), point| {
            (
                std::array::from_fn(|axis| low[axis].min(point[axis])),
                std::array::from_fn(|axis| high[axis].max(point[axis])),
            )
        },
    );
    // A sphere of the cutoff spans this much of each fractional coordinate.
    let reach = lattice.reciprocal_norms().map(|norm| norm * cutoff);
    let candidates = candidates(crystal, low, high, reach)?;
    let bounds = bounding_box(points.iter().copied());
    let mut grid = PointGrid::default();
    grid.build(
        points
            .iter()
            .copied()
            .zip((0_u32..).map(TopologyAtomIndex::new)),
        bounds,
        cutoff,
        points.len(),
    );
    let (box_low, box_high) = (
        Point3::new(
            bounds.0.x - cutoff,
            bounds.0.y - cutoff,
            bounds.0.z - cutoff,
        ),
        Point3::new(
            bounds.1.x + cutoff,
            bounds.1.y + cutoff,
            bounds.1.z + cutoff,
        ),
    );
    let inside = |point: &Point3| {
        point.x >= box_low.x
            && point.x <= box_high.x
            && point.y >= box_low.y
            && point.y <= box_high.y
            && point.z >= box_low.z
            && point.z <= box_high.z
    };
    let placements = crystal
        .space_group()
        .operations()
        .iter()
        .map(|operation| Placement::new(&lattice, operation))
        .collect::<Vec<_>>();
    let corners = corners(bounds);
    let cutoff_squared = cutoff * cutoff;
    let special_squared = SPECIAL_POSITION_DISTANCE * SPECIAL_POSITION_DISTANCE;
    let cancellation = run.cancellation();
    // The copies whose image of the structure's box reaches the box.
    let mut reaching = Vec::new();
    for (step, &copy) in candidates.iter().enumerate() {
        if step % 4096 == 0 {
            Cancellation::poll(cancellation).map_err(CrystalError::Cancelled)?;
        }
        let cells = copy.translation().map(f64::from);
        let placement = placements[copy.operation()].shifted(lattice.cartesian_canonical(cells));
        let (image_low, image_high) =
            bounding_box(corners.iter().map(|&corner| placement.place(corner)));
        if image_low.x <= box_high.x
            && image_high.x >= box_low.x
            && image_low.y <= box_high.y
            && image_high.y >= box_low.y
            && image_low.z <= box_high.z
            && image_high.z >= box_low.z
        {
            reaching.push((copy, placement));
        }
    }
    let min_copies = min_atoms_per_thread.div_ceil(points.len()).max(1);
    let chunks = map_ranges(run.executor(), reaching.len(), min_copies, |range| {
        let mut found = Vec::new();
        for &(copy, placement) in &reaching[range] {
            Cancellation::poll(cancellation)?;
            let mut mates = Vec::new();
            let mut special = Vec::new();
            for (atom, &point) in (0_u32..).map(TopologyAtomIndex::new).zip(points) {
                let image = placement.place(point);
                if !inside(&image) {
                    continue;
                }
                if squared_distance(&image, &point) <= special_squared {
                    special.push(atom);
                    continue;
                }
                if grid.any_near(&image, |near, _| {
                    squared_distance(near, &image) <= cutoff_squared
                }) {
                    mates.push((atom, image));
                }
            }
            if !mates.is_empty() || !special.is_empty() {
                found.push(FoundCopy {
                    copy,
                    mates,
                    special,
                });
            }
        }
        Ok(found)
    });
    let mut found = Vec::new();
    for chunk in chunks {
        found.extend(chunk.map_err(CrystalError::Cancelled)?);
    }
    Ok(found)
}

fn squared_distance(a: &Point3, b: &Point3) -> f64 {
    let (x, y, z) = (a.x - b.x, a.y - b.y, a.z - b.z);
    x * x + y * y + z * z
}

fn corners((low, high): (Point3, Point3)) -> [Point3; 8] {
    std::array::from_fn(|corner| {
        Point3::new(
            if corner & 1 == 0 { low.x } else { high.x },
            if corner & 2 == 0 { low.y } else { high.y },
            if corner & 4 == 0 { low.z } else { high.z },
        )
    })
}

/// Every copy, other than the structure itself, whose box of fractional
/// coordinates comes within `reach` of the structure's, from `low` to
/// `high`; by operation, then by cells along a, b and c.
fn candidates(
    crystal: &Crystal,
    low: [f64; 3],
    high: [f64; 3],
    reach: [f64; 3],
) -> Result<Vec<SymmetryCopy>, CrystalError> {
    let mut candidates = Vec::new();
    for (index, operation) in crystal.space_group().operations().iter().enumerate() {
        let rotation = operation.rotation();
        let shift = operation.translation();
        // The box of the operation's image of the structure's box.
        let mut image_low = shift;
        let mut image_high = shift;
        for row in 0..3 {
            for column in 0..3 {
                let entry = f64::from(rotation[row][column]);
                let (a, b) = (entry * low[column], entry * high[column]);
                image_low[row] += a.min(b);
                image_high[row] += a.max(b);
            }
        }
        // Cells t with image_low + t <= high + reach and image_high + t >=
        // low - reach, widened by rounding's worth.
        let range = |axis: usize| {
            let first = (low[axis] - reach[axis] - image_high[axis] - 1e-9).ceil();
            let last = (high[axis] + reach[axis] - image_low[axis] + 1e-9).floor();
            (first, last)
        };
        let ranges = [range(0), range(1), range(2)];
        let count = ranges
            .iter()
            .map(|&(first, last)| (last - first + 1.0).max(0.0))
            .product::<f64>();
        // A count beyond the bound is far below 2^53.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let total = candidates.len() as f64 + count;
        if total > MAX_COPIES as f64 {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let observed = total.min(usize::MAX as f64) as usize;
            return Err(CrystalError::CopyLimit(LimitExceeded::new(
                Resource::LatticeImages,
                MAX_COPIES,
                observed,
            )));
        }
        // Whole numbers within the bound.
        #[allow(clippy::cast_possible_truncation)]
        let whole = |value: f64| value as i32;
        // The cells that undo a whole-cell translation give the structure
        // itself.
        let itself = (operation.is_translation()
            && operation.within_cell().translation_parts() == [0; 3])
            .then(|| operation.whole_cells().map(|cell| -cell));
        for a in whole(ranges[0].0)..=whole(ranges[0].1) {
            for b in whole(ranges[1].0)..=whole(ranges[1].1) {
                for c in whole(ranges[2].0)..=whole(ranges[2].1) {
                    if itself == Some([a, b, c]) {
                        continue;
                    }
                    candidates.push(SymmetryCopy::new(index, [a, b, c]));
                }
            }
        }
    }
    Ok(candidates)
}
