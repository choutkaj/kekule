//! Searches for atoms within a cutoff of points and of each other, through a
//! grid of cells as wide as the cutoff.

use crate::diagnostics::TopologyMismatch;
use crate::fixed_u32_id::FixedId;
use crate::math::{bounding_box, Point3, PointGrid};
use crate::structure::{CoordinateError, StructureView};
use crate::topology::{AtomSelection, TopologyAtomIndex};
use crate::units::{Length, Quantity, CANONICAL_LENGTH_UNIT};

use super::norm;

/// Atoms of one structure binned into a grid for searches within a cutoff:
/// the atoms near a point, or every pair of atoms within the cutoff of each
/// other.
///
/// A search costs what it finds plus a constant, so finding every close pair
/// of a structure is linear in its atoms. The search holds copies of the
/// positions at construction and reports atoms by dense index of the view's
/// topology; build it again for another frame. Distances are Cartesian and
/// include the cutoff (`<=`); periodic cells are ignored, as in every
/// [measurement](super).
///
/// ```
/// use kekule::{math::Point3, smiles, units::{Length, Quantity, ANGSTROM}};
/// use kekule::structure::{measure::NeighborSearch, Positions, Structure};
///
/// let positions = Positions::new(Quantity::new(
///     [Point3::origin(), Point3::new(1.5, 0.0, 0.0), Point3::new(4.0, 0.0, 0.0)],
///     ANGSTROM,
/// ))?;
/// let structure = Structure::new(smiles::to_topology("C.C.C")?, positions)?;
/// let search = NeighborSearch::new(
///     structure.as_structure_view(), None, Length::from_angstrom(2.0),
/// )?;
/// let pairs = search.pairs();
/// assert_eq!(pairs.len(), 1);
/// assert_eq!(pairs[0].0.map(|atom| atom.index()), [0, 1]);
/// assert!((pairs[0].1.as_angstrom() - 1.5).abs() < 1e-12);
///
/// let near = search.near(Quantity::new(Point3::new(3.0, 0.0, 0.0), ANGSTROM))?;
/// let atoms = near.iter().map(|(atom, _)| atom.index()).collect::<Vec<_>>();
/// assert_eq!(atoms, [1, 2]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct NeighborSearch {
    /// The indexed atoms, each with its position in `atoms`.
    grid: PointGrid<u32>,
    /// The indexed atoms with their positions, in dense order.
    atoms: Vec<(TopologyAtomIndex, Point3)>,
    /// The cutoff in the canonical length unit.
    cutoff: f64,
}

impl NeighborSearch {
    /// Indexes the atoms of `atoms`, or every atom of the view when `None`,
    /// at the view's positions, for searches within `cutoff`.
    ///
    /// # Errors
    ///
    /// [`CoordinateError::TopologyMismatch`] when `atoms` belongs to another
    /// topology layout, and [`CoordinateError::InvalidCutoff`] when `cutoff`
    /// is negative or not finite.
    pub fn new(
        view: StructureView<'_>,
        atoms: Option<&AtomSelection>,
        cutoff: Length,
    ) -> Result<Self, CoordinateError> {
        let cutoff = cutoff.as_nm();
        if !cutoff.is_finite() || cutoff < 0.0 {
            return Err(CoordinateError::InvalidCutoff);
        }
        let positions = view.positions().values().into_value();
        let atoms = match atoms {
            Some(selection) => {
                selection
                    .ensure_compatible(view.topology())
                    .map_err(|_| CoordinateError::TopologyMismatch(TopologyMismatch::Selection))?;
                selection
                    .indices()
                    .iter()
                    .map(|&atom| (atom, positions[atom.index()]))
                    .collect::<Vec<_>>()
            }
            None => positions
                .iter()
                .enumerate()
                .map(|(index, &point)| (TopologyAtomIndex::from_index(index), point))
                .collect(),
        };
        let mut grid = PointGrid::default();
        grid.build(
            atoms.iter().enumerate().map(|(slot, &(_, point))| {
                (
                    point,
                    u32::try_from(slot).expect("topology atom counts fit in u32"),
                )
            }),
            bounding_box(atoms.iter().map(|&(_, point)| point)),
            cutoff,
            atoms.len(),
        );
        Ok(Self {
            grid,
            atoms,
            cutoff,
        })
    }

    /// The cutoff.
    pub const fn cutoff(&self) -> Length {
        Length::from_nm(self.cutoff)
    }

    /// The number of indexed atoms.
    pub fn atom_count(&self) -> usize {
        self.atoms.len()
    }

    /// The indexed atoms within the cutoff of `point`, with their distances
    /// in the canonical length unit, by ascending atom index. A point that
    /// is not finite has none.
    ///
    /// # Errors
    ///
    /// [`CoordinateError::Unit`] when `point` is not a length.
    pub fn near(
        &self,
        point: Quantity<Point3>,
    ) -> Result<Vec<(TopologyAtomIndex, Length)>, CoordinateError> {
        let point = point
            .value_in(CANONICAL_LENGTH_UNIT)
            .map_err(CoordinateError::Unit)?;
        let mut found = Vec::new();
        if point.is_finite() {
            self.grid.for_each_near(&point, |other, slot| {
                if let Some(distance) = self.within(point, *other) {
                    found.push((self.atoms[slot as usize].0, distance));
                }
            });
        }
        found.sort_by_key(|(atom, _)| *atom);
        Ok(found
            .into_iter()
            .map(|(atom, distance)| (atom, Length::from_nm(distance)))
            .collect())
    }

    /// Every pair of distinct indexed atoms within the cutoff of each other,
    /// once, the lower atom index first, with their distance, by ascending
    /// atom indices.
    pub fn pairs(&self) -> Vec<([TopologyAtomIndex; 2], Length)> {
        let mut found = Vec::new();
        for (slot, &(atom, point)) in self.atoms.iter().enumerate() {
            self.grid.for_each_near(&point, |other, other_slot| {
                if other_slot as usize > slot {
                    if let Some(distance) = self.within(point, *other) {
                        found.push(([atom, self.atoms[other_slot as usize].0], distance));
                    }
                }
            });
        }
        found.sort_by_key(|(atoms, _)| *atoms);
        found
            .into_iter()
            .map(|(atoms, distance)| (atoms, Length::from_nm(distance)))
            .collect()
    }

    /// The distance between `a` and `b` when it is within the cutoff. A
    /// distance too large for a number lies beyond any cutoff.
    fn within(&self, a: Point3, b: Point3) -> Option<f64> {
        norm(b - a).ok().filter(|distance| *distance <= self.cutoff)
    }
}
