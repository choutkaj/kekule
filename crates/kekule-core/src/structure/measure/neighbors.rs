//! Searches for atoms within a cutoff of points and of each other, through a
//! grid of cells as wide as the cutoff.

use crate::diagnostics::{GeometryError, TopologyMismatch};
use crate::fixed_u32_id::FixedId;
use crate::math::{bounding_box, Point3, PointGrid};
use crate::structure::StructureView;
use crate::topology::{AtomIndex, AtomSelection};
use crate::units::Length;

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
/// use kekule::{math::Point3, smiles, units::Length};
/// use kekule::structure::{measure::NeighborSearch, Positions, Structure};
///
/// let positions = Positions::from_angstrom([Point3::origin(), Point3::new(1.5, 0.0, 0.0), Point3::new(4.0, 0.0, 0.0)])?;
/// let structure = Structure::new(smiles::read("C.C.C")?, positions)?;
/// let search = NeighborSearch::new(
///     structure.as_structure_view(), None, Length::from_angstrom(2.0),
/// )?;
/// let pairs = search.pairs();
/// assert_eq!(pairs.len(), 1);
/// assert_eq!(pairs[0].0.map(|atom| atom.index()), [0, 1]);
/// assert!((pairs[0].1.as_angstrom() - 1.5).abs() < 1e-12);
///
/// let near = search.near(Point3::new(3.0, 0.0, 0.0).scaled(Length::from_angstrom(1.0).as_nm()));
/// let atoms = near.iter().map(|(atom, _)| atom.index()).collect::<Vec<_>>();
/// assert_eq!(atoms, [1, 2]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct NeighborSearch {
    /// The indexed atoms, each with its position in `atoms`.
    grid: PointGrid<u32>,
    /// The indexed atoms with their positions, in dense order.
    atoms: Vec<(AtomIndex, Point3)>,
    /// The cutoff in nm.
    cutoff: f64,
}

impl NeighborSearch {
    /// Indexes the atoms of `atoms`, or every atom of the view when `None`,
    /// at the view's positions, for searches within `cutoff`.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind [`TopologyMismatch`] when `atoms` belongs
    /// to another topology layout, and of kind [`InvalidCutoff`] when `cutoff`
    /// is negative or not finite.
    ///
    /// [`TopologyMismatch`]: crate::diagnostics::GeometryErrorKind::TopologyMismatch
    /// [`InvalidCutoff`]: crate::diagnostics::GeometryErrorKind::InvalidCutoff
    pub fn new<'v>(
        view: impl Into<StructureView<'v>>,
        atoms: Option<&AtomSelection>,
        cutoff: Length,
    ) -> Result<Self, GeometryError> {
        let view = view.into();
        let cutoff = cutoff.as_nm();
        if !cutoff.is_finite() || cutoff < 0.0 {
            return Err(GeometryError::invalid_distance_cutoff());
        }
        let positions = view.positions().values();
        let atoms = match atoms {
            Some(selection) => {
                selection
                    .ensure_compatible(view.topology())
                    .map_err(|_| GeometryError::topology_mismatch(TopologyMismatch::Selection))?;
                selection
                    .indices()
                    .iter()
                    .map(|&atom| (atom, positions[atom.index()]))
                    .collect::<Vec<_>>()
            }
            None => positions
                .iter()
                .enumerate()
                .map(|(index, &point)| (AtomIndex::from_index(index), point))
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
    /// in nm, by ascending atom index. A point that
    /// is not finite has none.
    pub fn near(&self, point: Point3) -> Vec<(AtomIndex, Length)> {
        let mut found = Vec::new();
        if point.is_finite() {
            self.grid.for_each_near(&point, |other, slot| {
                if let Some(distance) = self.within(point, *other) {
                    found.push((self.atoms[slot as usize].0, distance));
                }
            });
        }
        found.sort_by_key(|(atom, _)| *atom);
        found
            .into_iter()
            .map(|(atom, distance)| (atom, Length::from_nm(distance)))
            .collect()
    }

    /// Every pair of distinct indexed atoms within the cutoff of each other,
    /// once, the lower atom index first, with their distance, by ascending
    /// atom indices.
    pub fn pairs(&self) -> Vec<([AtomIndex; 2], Length)> {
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
