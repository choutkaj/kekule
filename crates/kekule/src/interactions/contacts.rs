//! Weighted contact occupancy of atom pairs and of atom groups:
//! [`ContactOccupancyAccumulator`], [`GroupContactOccupancyAccumulator`],
//! their results, and the structure-set methods that run them.

use std::collections::BTreeSet;
use std::sync::Arc;

use crate::diagnostics::TopologyMismatch;
use crate::math::{Point3, PointGrid};
use crate::structure::observation::{merged_total, next_total, observations, observe_each};
use crate::structure::{
    AsStructureView, GeometryStorage, MergeMismatch, ObservationError, StructureSet,
    StructureSetRead,
};
use crate::topology::{AtomSelection, InstanceAtomId, SelectionError, Topology, TopologyAtomIndex};
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};

/// The relative margin around the squared cutoff within which a contact is
/// decided by the distance rather than its square: far more than the few
/// rounding errors by which the two can disagree.
const SQUARED_MARGIN: f64 = 1e-12;

/// Weighted occupancy of contacts between specified atom pairs: the fraction
/// of the total observed weight in which a pair is at Cartesian distance
/// **<= cutoff**. This is a geometric contact, not a hydrogen-bond definition.
///
/// Pairs retain input order and must be nonempty, distinct, and non-self;
/// reversed duplicates are rejected. Each structure is measured anew. Cells
/// are ignored; apply periodic preprocessing first. With equal weights of one,
/// the weight in contact is the number of observations in contact. State uses
/// O(pairs) memory; failed observations preserve every sum. Cutoff
/// comparisons use canonical floating-point values without a tolerance.
/// Accumulators of the same pairs and cutoff [merge](Self::merge), so ranges
/// of observations can be observed in parallel, as shown for
/// [`RmsfAccumulator`](crate::alignment::RmsfAccumulator).
#[derive(Debug, Clone)]
pub struct ContactOccupancyAccumulator {
    topology: Arc<Topology>,
    pairs: Vec<(InstanceAtomId, InstanceAtomId)>,
    indices: Vec<(TopologyAtomIndex, TopologyAtomIndex)>,
    contact_weights: Vec<f64>,
    scratch: Vec<bool>,
    cutoff: Quantity<f64>,
    total_weight: f64,
    observations: usize,
}

impl ContactOccupancyAccumulator {
    /// An empty accumulator for `pairs` of `topology` atoms in contact at
    /// distances up to `cutoff`, a length.
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::Unit`] when `cutoff` is not a length,
    /// [`ObservationError::InvalidCutoff`] when it is not finite and
    /// nonnegative, [`ObservationError::EmptySelection`] for no pairs,
    /// [`ObservationError::Selection`] for an atom not in `topology`,
    /// [`ObservationError::SelfPair`] for a pair naming one atom twice, and
    /// [`ObservationError::DuplicatePair`] for a repeated unordered pair.
    pub fn new(
        topology: &Arc<Topology>,
        pairs: impl IntoIterator<Item = (InstanceAtomId, InstanceAtomId)>,
        cutoff: Quantity<f64>,
    ) -> Result<Self, ObservationError> {
        let cutoff = cutoff
            .into_unit(CANONICAL_LENGTH_UNIT)
            .map_err(ObservationError::Unit)?;
        if !cutoff.value().is_finite() || *cutoff.value() < 0.0 {
            return Err(ObservationError::InvalidCutoff);
        }
        let pairs = pairs.into_iter().collect::<Vec<_>>();
        if pairs.is_empty() {
            return Err(ObservationError::EmptySelection);
        }
        let mut seen = BTreeSet::new();
        let mut indices = Vec::with_capacity(pairs.len());
        for (pair, &(a, b)) in pairs.iter().enumerate() {
            let index = |atom| {
                topology.atom_index(atom).ok_or(ObservationError::Selection(
                    SelectionError::InvalidAtomId(atom),
                ))
            };
            let (a_index, b_index) = (index(a)?, index(b)?);
            if a == b {
                return Err(ObservationError::SelfPair { pair });
            }
            if !seen.insert((a.min(b), a.max(b))) {
                return Err(ObservationError::DuplicatePair { pair });
            }
            indices.push((a_index, b_index));
        }
        let count = pairs.len();
        Ok(Self {
            topology: Arc::clone(topology),
            pairs,
            indices,
            contact_weights: vec![0.0; count],
            scratch: vec![false; count],
            cutoff,
            total_weight: 0.0,
            observations: 0,
        })
    }

    /// Observes one structure with a relative `weight`; failure preserves
    /// every sum. `index` is the caller's label for the observation, used
    /// only in error diagnostics.
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::InvalidWeight`] when `weight` is not finite
    /// and positive, [`ObservationError::WeightOverflow`] when the total weight
    /// would leave the finite range, [`ObservationError::TopologyMismatch`]
    /// when the structure does not share the accumulator's layout, and
    /// [`ObservationError::NumericalFailure`] when a distance is not finite.
    pub fn observe(
        &mut self,
        index: usize,
        structure: &(impl AsStructureView + ?Sized),
        weight: f64,
    ) -> Result<(), ObservationError> {
        let structure = structure.as_structure_view();
        let total = next_total(index, self.total_weight, weight)?;
        if !self.topology.shares_layout(structure.topology()) {
            return Err(ObservationError::TopologyMismatch(
                TopologyMismatch::Observation(index),
            ));
        }
        let positions = structure.positions().values();
        let positions = *positions.value();
        let cutoff = *self.cutoff.value();
        // Squared distances decide pairs clearly inside or outside the
        // cutoff; a pair near it, or whose square is not a normal number, is
        // decided by the distance itself.
        let squared_cutoff = cutoff * cutoff;
        let (inside, outside) = if squared_cutoff.is_normal() {
            (
                squared_cutoff * (1.0 - SQUARED_MARGIN),
                squared_cutoff * (1.0 + SQUARED_MARGIN),
            )
        } else {
            (f64::NAN, f64::NAN)
        };
        for ((&(a, b), pair), hit) in self.indices.iter().zip(&self.pairs).zip(&mut self.scratch) {
            let delta = positions[a.index()] - positions[b.index()];
            let squared = delta.x * delta.x + delta.y * delta.y + delta.z * delta.z;
            *hit = if squared.is_normal() && squared < inside {
                true
            } else if squared.is_normal() && squared > outside {
                false
            } else {
                let distance = delta.x.hypot(delta.y).hypot(delta.z);
                if !distance.is_finite() {
                    return Err(ObservationError::NumericalFailure {
                        index,
                        atom: pair.0,
                    });
                }
                distance <= cutoff
            };
        }
        // A pair's weight in contact sums a subsequence of the same weights
        // as the total, so with monotone rounding it never exceeds it.
        for (sum, hit) in self.contact_weights.iter_mut().zip(&self.scratch) {
            if *hit {
                *sum += weight;
            }
        }
        self.total_weight = total;
        self.observations += 1;
        Ok(())
    }

    /// The number of structures observed so far.
    pub fn observation_count(&self) -> usize {
        self.observations
    }

    /// The total weight observed so far.
    pub fn total_weight(&self) -> f64 {
        self.total_weight
    }

    /// Merges the observations of `other`, an accumulator of the same pairs
    /// at the same cutoff, as if they were observed after this accumulator's
    /// own; failure changes nothing, and `other` is left as it was.
    ///
    /// Weights in contact and total weights add, so observations split into
    /// ranges, observed into one accumulator each and merged in range order
    /// give the same result whichever threads observed them. It equals
    /// observing every structure in one accumulator up to rounding, and
    /// exactly when the weights are integers totalling less than 2⁵³, such as
    /// weights of one.
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::MergeMismatch`] when `other` measures atoms
    /// of another topology layout ([`MergeMismatch::Topology`]), other pairs
    /// or the same pairs in another order ([`MergeMismatch::Pairs`]), or at
    /// another cutoff ([`MergeMismatch::Cutoff`]), and
    /// [`ObservationError::MergeWeightOverflow`] when the total weight would
    /// leave the finite range.
    pub fn merge(&mut self, other: &Self) -> Result<(), ObservationError> {
        if !self.topology.shares_layout(&other.topology) {
            return Err(ObservationError::MergeMismatch(MergeMismatch::Topology));
        }
        if self.pairs != other.pairs {
            return Err(ObservationError::MergeMismatch(MergeMismatch::Pairs));
        }
        if self.cutoff.value() != other.cutoff.value() {
            return Err(ObservationError::MergeMismatch(MergeMismatch::Cutoff));
        }
        let total = merged_total(self.total_weight, other.total_weight)?;
        // Each sum stays at most its total, as for observations, so a finite
        // total keeps every sum finite.
        for (sum, theirs) in self.contact_weights.iter_mut().zip(&other.contact_weights) {
            *sum += theirs;
        }
        self.total_weight = total;
        self.observations += other.observations;
        Ok(())
    }

    /// Finishes with sums in input pair order.
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::NoObservations`] when nothing was observed.
    pub fn finish(self) -> Result<ContactOccupancyResult, ObservationError> {
        if self.observations == 0 {
            return Err(ObservationError::NoObservations);
        }
        Ok(ContactOccupancyResult {
            topology: self.topology,
            pairs: self.pairs,
            contact_weights: self.contact_weights,
            cutoff: self.cutoff,
            total_weight: self.total_weight,
            observations: self.observations,
        })
    }
}

/// Contact weights and occupancies associated with the original atom pairs.
#[derive(Debug, Clone)]
pub struct ContactOccupancyResult {
    topology: Arc<Topology>,
    pairs: Vec<(InstanceAtomId, InstanceAtomId)>,
    contact_weights: Vec<f64>,
    cutoff: Quantity<f64>,
    total_weight: f64,
    observations: usize,
}

impl ContactOccupancyResult {
    /// The topology the pairs belong to.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }
    /// The atom pairs in input order.
    pub fn pairs(&self) -> &[(InstanceAtomId, InstanceAtomId)] {
        &self.pairs
    }
    /// The total weight of the structures in which each pair was in contact,
    /// in pair order. With weights of one it is the number of structures.
    pub fn contact_weights(&self) -> &[f64] {
        &self.contact_weights
    }
    /// The number of structures reduced.
    pub fn observation_count(&self) -> usize {
        self.observations
    }
    /// The total weight of the structures reduced.
    pub fn total_weight(&self) -> f64 {
        self.total_weight
    }
    /// The contact cutoff in the canonical length unit (nm).
    pub fn cutoff(&self) -> Quantity<f64> {
        self.cutoff
    }

    /// Returns (source atom pair, occupancy): the fraction of the total weight
    /// in which the pair was in contact, between zero and one.
    pub fn contacts(
        &self,
    ) -> impl ExactSizeIterator<Item = ((InstanceAtomId, InstanceAtomId), f64)> + '_ {
        self.pairs.iter().copied().zip(
            self.contact_weights
                .iter()
                .map(|weight| weight / self.total_weight),
        )
    }
}

/// Group pairs whose atom pair counts are at most this are measured pair by
/// pair; larger ones search a grid of the larger group.
const DIRECT_PAIRS: usize = 256;

/// Weighted occupancy of contacts between specified pairs of atom groups: the
/// fraction of the total observed weight in which a pair of groups is in
/// contact, meaning that some atom of one group is at Cartesian distance
/// **<= cutoff** from some atom of the other. A residue is in contact with a
/// ligand in an observation when any of its atoms is near any ligand atom,
/// which the atom pairs' occupancies cannot give, since their contacts overlap
/// across observations.
///
/// Groups are atom selections of the topology, such as a pocket's residues and
/// a ligand, or the residues on both sides of an interface. Each must be
/// nonempty; they may overlap, and groups no pair names are ignored. Pairs name
/// groups by their input index, retain input order, and must be nonempty,
/// distinct, and between disjoint groups; reversed duplicates are rejected.
/// A pair of groups of one atom each has the occupancy that
/// [`ContactOccupancyAccumulator`] gives the atom pair.
///
/// Each structure is measured anew, reading only the grouped atoms: a pair is
/// rejected when the groups' bounding boxes lie farther apart than the cutoff,
/// and a pair of large groups searches a grid of the larger group, built at
/// most once per observation, so the cost does not grow with the structure's
/// other atoms or with every atom pair of the groups. Cells are ignored; apply
/// periodic preprocessing first. With equal weights of one, the weight in
/// contact is the number of observations in contact. State uses O(pairs)
/// sums and O(grouped atoms) scratch, independent of the observation count;
/// failed observations preserve every sum. Distances are compared with the
/// cutoff as [`ContactOccupancyAccumulator`] compares them, without a
/// tolerance. Accumulators of the same groups, pairs, and cutoff
/// [merge](Self::merge), so ranges of observations can be observed in
/// parallel, as shown for [`RmsfAccumulator`](crate::alignment::RmsfAccumulator).
///
/// ```
/// use kekule::math::Point3;
/// use kekule::interactions::GroupContactOccupancyAccumulator;
/// use kekule::structure::{Positions, Geometry, StructureSet};
/// use kekule::topology::AtomSelection;
/// use kekule::units::{Quantity, NANOMETER};
///
/// let topology = kekule::smiles::to_topology("CCCC")?;
/// let atoms = topology.atom_ids();
/// let group = |members: &[usize]| {
///     AtomSelection::from_atoms(topology.clone(), members.iter().map(|&atom| atoms[atom]))
/// };
/// // Atoms 0 and 1 against atoms 2 and 3. In the first frame atom 1 touches
/// // atom 2; in the second atom 0 touches atom 3; in the third none touches.
/// let frames = [[0.0, 1.0, 1.1, 3.0], [0.0, 1.0, 2.0, 0.1], [0.0, 1.0, 2.0, 3.0]];
/// let trajectory = StructureSet::from_geometries(
///     topology.clone(),
///     frames.iter().map(|xs| {
///         let points = xs.map(|x| Point3::new(x, 0.0, 0.0));
///         Geometry::new(Positions::new(Quantity::new(points, NANOMETER)).unwrap())
///     }),
/// )?;
/// let cutoff = Quantity::new(0.2, NANOMETER);
///
/// let mut contacts = GroupContactOccupancyAccumulator::new(
///     &topology,
///     [group(&[0, 1])?, group(&[2, 3])?],
///     [(0, 1)],
///     cutoff,
/// )?;
/// for (index, frame) in trajectory.iter().enumerate() {
///     contacts.observe(index, &frame, 1.0)?;
/// }
/// let result = contacts.finish()?;
/// assert_eq!(result.contact_weights(), [2.0]);
/// assert_eq!(result.contacts().next(), Some(((0, 1), 2.0 / 3.0)));
///
/// // Each atom pair is in contact a third of the time; whether in the same
/// // frames or not, which decides the groups' occupancy, they do not say.
/// let pairs =
///     trajectory.contact_occupancy([(atoms[1], atoms[2]), (atoms[0], atoms[3])], cutoff, None)?;
/// assert!(pairs.contacts().all(|(_, occupancy)| occupancy == 1.0 / 3.0));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct GroupContactOccupancyAccumulator {
    topology: Arc<Topology>,
    groups: Vec<AtomSelection>,
    pairs: Vec<(usize, usize)>,
    contact_weights: Vec<f64>,
    cutoff: Quantity<f64>,
    total_weight: f64,
    observations: usize,
    scratch: GroupScratch,
}

/// Per-observation working memory, sized by the groups that pairs name.
#[derive(Debug, Clone)]
struct GroupScratch {
    /// Whether some pair names each group.
    paired: Vec<bool>,
    /// The coordinates of each group's atoms in selection order, group after
    /// group: group `g` is `points[starts[g]..starts[g + 1]]`.
    points: Vec<Point3>,
    starts: Vec<usize>,
    /// Each group's bounding box in this observation.
    bounds: Vec<(Point3, Point3)>,
    /// Each group's grid, valid in this observation when `built` says so.
    grids: Vec<PointGrid<()>>,
    built: Vec<bool>,
    hits: Vec<bool>,
}

/// The contact test of [`ContactOccupancyAccumulator`].
fn within(a: &Point3, b: &Point3, cutoff: f64) -> bool {
    let delta = *a - *b;
    delta.x.hypot(delta.y).hypot(delta.z) <= cutoff
}

/// The bounding box of nonempty `points`.
fn bounds(points: &[Point3]) -> (Point3, Point3) {
    points
        .iter()
        .fold((points[0], points[0]), |(low, high), point| {
            (
                Point3::new(low.x.min(point.x), low.y.min(point.y), low.z.min(point.z)),
                Point3::new(
                    high.x.max(point.x),
                    high.y.max(point.y),
                    high.z.max(point.z),
                ),
            )
        })
}

/// The length of the diagonal of the bounding box of two bounding boxes.
fn diagonal((low, high): (Point3, Point3), (other_low, other_high): (Point3, Point3)) -> f64 {
    let side = |low: f64, high: f64, other_low: f64, other_high: f64| {
        high.max(other_high) - low.min(other_low)
    };
    side(low.x, high.x, other_low.x, other_high.x)
        .hypot(side(low.y, high.y, other_low.y, other_high.y))
        .hypot(side(low.z, high.z, other_low.z, other_high.z))
}

/// Whether two bounding boxes lie farther apart than `cutoff` along an axis,
/// so that no two of their points are within it: a coordinate difference
/// rounds to at least the boxes' gap, and a distance to at least each
/// coordinate difference.
fn apart(
    (low, high): (Point3, Point3),
    (other_low, other_high): (Point3, Point3),
    cutoff: f64,
) -> bool {
    let gap = |low: f64, high: f64, other_low: f64, other_high: f64| {
        (other_low - high).max(low - other_high)
    };
    gap(low.x, high.x, other_low.x, other_high.x) > cutoff
        || gap(low.y, high.y, other_low.y, other_high.y) > cutoff
        || gap(low.z, high.z, other_low.z, other_high.z) > cutoff
}

impl GroupContactOccupancyAccumulator {
    /// An empty accumulator for `pairs` of `groups`, atom selections of
    /// `topology` named by their index in `groups`, in contact at distances up
    /// to `cutoff`, a length.
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::Unit`] when `cutoff` is not a length,
    /// [`ObservationError::InvalidCutoff`] when it is not finite and
    /// nonnegative, [`ObservationError::Selection`] for a group whose topology
    /// does not share `topology`'s layout, [`ObservationError::EmptyGroup`] for
    /// a group with no atom, [`ObservationError::EmptySelection`] for no pairs,
    /// [`ObservationError::UnknownGroup`] for a pair naming a group past the
    /// last, [`ObservationError::SelfPair`] for a pair naming one group twice,
    /// [`ObservationError::DuplicatePair`] for a repeated unordered pair, and
    /// [`ObservationError::OverlappingGroups`] for a pair of groups sharing an
    /// atom.
    pub fn new(
        topology: &Arc<Topology>,
        groups: impl IntoIterator<Item = AtomSelection>,
        pairs: impl IntoIterator<Item = (usize, usize)>,
        cutoff: Quantity<f64>,
    ) -> Result<Self, ObservationError> {
        let cutoff = cutoff
            .into_unit(CANONICAL_LENGTH_UNIT)
            .map_err(ObservationError::Unit)?;
        if !cutoff.value().is_finite() || *cutoff.value() < 0.0 {
            return Err(ObservationError::InvalidCutoff);
        }
        let groups = groups.into_iter().collect::<Vec<_>>();
        for (group, selection) in groups.iter().enumerate() {
            selection
                .ensure_compatible(topology)
                .map_err(ObservationError::Selection)?;
            if selection.is_empty() {
                return Err(ObservationError::EmptyGroup { group });
            }
        }
        let pairs = pairs.into_iter().collect::<Vec<_>>();
        if pairs.is_empty() {
            return Err(ObservationError::EmptySelection);
        }
        let mut seen = BTreeSet::new();
        let mut paired = vec![false; groups.len()];
        for (pair, &(a, b)) in pairs.iter().enumerate() {
            if a >= groups.len() || b >= groups.len() {
                return Err(ObservationError::UnknownGroup { pair });
            }
            if a == b {
                return Err(ObservationError::SelfPair { pair });
            }
            if !seen.insert((a.min(b), a.max(b))) {
                return Err(ObservationError::DuplicatePair { pair });
            }
            if !groups[a]
                .is_disjoint(&groups[b])
                .map_err(ObservationError::Selection)?
            {
                return Err(ObservationError::OverlappingGroups { pair });
            }
            paired[a] = true;
            paired[b] = true;
        }
        let mut starts = Vec::with_capacity(groups.len() + 1);
        let mut start = 0;
        starts.push(start);
        for (selection, paired) in groups.iter().zip(&paired) {
            if *paired {
                start += selection.len();
            }
            starts.push(start);
        }
        let count = pairs.len();
        let scratch = GroupScratch {
            paired,
            points: Vec::with_capacity(start),
            starts,
            bounds: vec![(Point3::default(), Point3::default()); groups.len()],
            grids: std::iter::repeat_with(PointGrid::default)
                .take(groups.len())
                .collect(),
            built: vec![false; groups.len()],
            hits: vec![false; count],
        };
        Ok(Self {
            topology: Arc::clone(topology),
            groups,
            pairs,
            contact_weights: vec![0.0; count],
            cutoff,
            total_weight: 0.0,
            observations: 0,
            scratch,
        })
    }

    /// Observes one structure with a relative `weight`; failure preserves
    /// every sum. `index` is the caller's label for the observation, used
    /// only in error diagnostics.
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::InvalidWeight`] when `weight` is not finite
    /// and positive, [`ObservationError::WeightOverflow`] when the total weight
    /// would leave the finite range, [`ObservationError::TopologyMismatch`]
    /// when the structure does not share the accumulator's layout, and
    /// [`ObservationError::NumericalFailure`], naming the first atom of the
    /// pair's first group, when distances between a pair's groups may leave
    /// the finite range: when the diagonal of their joint bounding box is not
    /// finite. For groups of one atom each, that diagonal is their distance.
    pub fn observe(
        &mut self,
        index: usize,
        structure: &(impl AsStructureView + ?Sized),
        weight: f64,
    ) -> Result<(), ObservationError> {
        let structure = structure.as_structure_view();
        let total = next_total(index, self.total_weight, weight)?;
        if !self.topology.shares_layout(structure.topology()) {
            return Err(ObservationError::TopologyMismatch(
                TopologyMismatch::Observation(index),
            ));
        }
        let positions = structure.positions().values();
        let positions = positions.value();
        let cutoff = *self.cutoff.value();
        let scratch = &mut self.scratch;
        scratch.points.clear();
        for (group, selection) in self.groups.iter().enumerate() {
            if !scratch.paired[group] {
                continue;
            }
            scratch.points.extend(
                selection
                    .indices()
                    .iter()
                    .map(|atom| positions[atom.index()]),
            );
            let points = &scratch.points[scratch.starts[group]..];
            scratch.bounds[group] = bounds(points);
            scratch.built[group] = false;
        }
        for (&(a, b), hit) in self.pairs.iter().zip(&mut scratch.hits) {
            // Every distance between the groups is at most the diagonal of
            // their joint bounding box, as rounded.
            if !diagonal(scratch.bounds[a], scratch.bounds[b]).is_finite() {
                return Err(ObservationError::NumericalFailure {
                    index,
                    atom: self
                        .topology
                        .atom_id(self.groups[a].indices()[0])
                        .expect("validated selection"),
                });
            }
            *hit = if apart(scratch.bounds[a], scratch.bounds[b], cutoff) {
                false
            } else {
                let group = |g: usize| &scratch.points[scratch.starts[g]..scratch.starts[g + 1]];
                // The smaller group probes the larger.
                let (small, large) = if group(a).len() <= group(b).len() {
                    (a, b)
                } else {
                    (b, a)
                };
                if group(small).len().saturating_mul(group(large).len()) <= DIRECT_PAIRS {
                    group(small).iter().any(|point| {
                        group(large)
                            .iter()
                            .any(|other| within(point, other, cutoff))
                    })
                } else {
                    if !scratch.built[large] {
                        let points =
                            &scratch.points[scratch.starts[large]..scratch.starts[large + 1]];
                        scratch.grids[large].build(
                            points.iter().map(|point| (*point, ())),
                            scratch.bounds[large],
                            cutoff,
                            0,
                        );
                        scratch.built[large] = true;
                    }
                    let points = &scratch.points[scratch.starts[small]..scratch.starts[small + 1]];
                    let grid = &scratch.grids[large];
                    points
                        .iter()
                        .any(|point| grid.any_near(point, |other, ()| within(point, other, cutoff)))
                }
            };
        }
        // A pair's weight in contact sums a subsequence of the same weights
        // as the total, so with monotone rounding it never exceeds it.
        for (sum, hit) in self.contact_weights.iter_mut().zip(&scratch.hits) {
            if *hit {
                *sum += weight;
            }
        }
        self.total_weight = total;
        self.observations += 1;
        Ok(())
    }

    /// The number of structures observed so far.
    pub fn observation_count(&self) -> usize {
        self.observations
    }

    /// The total weight observed so far.
    pub fn total_weight(&self) -> f64 {
        self.total_weight
    }

    /// Merges the observations of `other`, an accumulator of the same groups
    /// and pairs at the same cutoff, as if they were observed after this
    /// accumulator's own; failure changes nothing, and `other` is left as it
    /// was. Weights add as for [`ContactOccupancyAccumulator::merge`].
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::MergeMismatch`] when `other` measures atoms
    /// of another topology layout ([`MergeMismatch::Topology`]), other groups
    /// or the same groups in another order ([`MergeMismatch::Groups`]), other
    /// pairs or the same pairs in another order or orientation
    /// ([`MergeMismatch::Pairs`]), or at another cutoff
    /// ([`MergeMismatch::Cutoff`]), and
    /// [`ObservationError::MergeWeightOverflow`] when the total weight would
    /// leave the finite range.
    pub fn merge(&mut self, other: &Self) -> Result<(), ObservationError> {
        if !self.topology.shares_layout(&other.topology) {
            return Err(ObservationError::MergeMismatch(MergeMismatch::Topology));
        }
        if self.groups != other.groups {
            return Err(ObservationError::MergeMismatch(MergeMismatch::Groups));
        }
        if self.pairs != other.pairs {
            return Err(ObservationError::MergeMismatch(MergeMismatch::Pairs));
        }
        if self.cutoff.value() != other.cutoff.value() {
            return Err(ObservationError::MergeMismatch(MergeMismatch::Cutoff));
        }
        let total = merged_total(self.total_weight, other.total_weight)?;
        for (sum, theirs) in self.contact_weights.iter_mut().zip(&other.contact_weights) {
            *sum += theirs;
        }
        self.total_weight = total;
        self.observations += other.observations;
        Ok(())
    }

    /// Finishes with sums in input pair order.
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::NoObservations`] when nothing was observed.
    pub fn finish(self) -> Result<GroupContactOccupancyResult, ObservationError> {
        if self.observations == 0 {
            return Err(ObservationError::NoObservations);
        }
        Ok(GroupContactOccupancyResult {
            topology: self.topology,
            groups: self.groups,
            pairs: self.pairs,
            contact_weights: self.contact_weights,
            cutoff: self.cutoff,
            total_weight: self.total_weight,
            observations: self.observations,
        })
    }
}

/// Contact weights and occupancies associated with the original pairs of atom
/// groups.
#[derive(Debug, Clone)]
pub struct GroupContactOccupancyResult {
    topology: Arc<Topology>,
    groups: Vec<AtomSelection>,
    pairs: Vec<(usize, usize)>,
    contact_weights: Vec<f64>,
    cutoff: Quantity<f64>,
    total_weight: f64,
    observations: usize,
}

impl GroupContactOccupancyResult {
    /// The topology the groups belong to.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }
    /// The atom groups in input order, which pairs name by index.
    pub fn groups(&self) -> &[AtomSelection] {
        &self.groups
    }
    /// The pairs of group indices in input order.
    pub fn pairs(&self) -> &[(usize, usize)] {
        &self.pairs
    }
    /// The total weight of the structures in which each pair of groups was
    /// in contact, in pair order. With weights of one it is the number of
    /// structures.
    pub fn contact_weights(&self) -> &[f64] {
        &self.contact_weights
    }
    /// The number of structures reduced.
    pub fn observation_count(&self) -> usize {
        self.observations
    }
    /// The total weight of the structures reduced.
    pub fn total_weight(&self) -> f64 {
        self.total_weight
    }
    /// The contact cutoff in the canonical length unit (nm).
    pub fn cutoff(&self) -> Quantity<f64> {
        self.cutoff
    }

    /// Returns (pair of group indices, occupancy): the fraction of the total
    /// weight in which the groups were in contact, between zero and one.
    pub fn contacts(&self) -> impl ExactSizeIterator<Item = ((usize, usize), f64)> + '_ {
        self.pairs.iter().copied().zip(
            self.contact_weights
                .iter()
                .map(|weight| weight / self.total_weight),
        )
    }
}

impl<S: GeometryStorage> StructureSet<S>
where
    Self: StructureSetRead,
{
    /// Cartesian contact occupancies, as defined by
    /// [`ContactOccupancyAccumulator`], over the geometries
    /// [`StructureSet::rmsf`] observes, with the same weights. Without
    /// weights, each contact weight is a geometry count.
    ///
    /// ```
    /// use kekule::math::Point3;
    /// use kekule::structure::{Geometry, Positions, StructureSet};
    /// use kekule::units::{Quantity, NANOMETER};
    ///
    /// let topology = kekule::smiles::to_topology("CC")?;
    /// let mut set = StructureSet::new(topology.clone());
    /// for x in [0.0, 1.0] {
    ///     let points = [Point3::new(x, 0.0, 0.0), Point3::new(0.15, 0.0, 0.0)];
    ///     set.push(Geometry::new(Positions::new(Quantity::new(points, NANOMETER))?), None)?;
    /// }
    /// // The pair is within 0.2 nm only in the first geometry, carrying 3/4
    /// // of the weight.
    /// let atoms = topology.atom_ids();
    /// let cutoff = Quantity::new(0.2, NANOMETER);
    /// let log_weights = [Some(3.0_f64.ln()), Some(0.0)];
    /// let contacts = set.contact_occupancy([(atoms[0], atoms[1])], cutoff, Some(&log_weights))?;
    /// // ln 3 is not exact in binary, so the share is 3/4 up to rounding.
    /// let ((first, second), occupancy) = contacts.contacts().next().unwrap();
    /// assert_eq!((first, second), (atoms[0], atoms[1]));
    /// assert!((occupancy - 0.75).abs() < 1e-15);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::LogWeights`] when `log_weights` do not fit
    /// the set, [`ObservationError::NoObservations`] when no geometry is
    /// observed, [`ObservationError::Read`] when a geometry cannot be read,
    /// and the errors of [`ContactOccupancyAccumulator::new`] and
    /// [`ContactOccupancyAccumulator::observe`].
    pub fn contact_occupancy(
        &self,
        pairs: impl IntoIterator<Item = (InstanceAtomId, InstanceAtomId)>,
        cutoff: Quantity<f64>,
        log_weights: Option<&[Option<f64>]>,
    ) -> Result<ContactOccupancyResult, ObservationError> {
        let observations = observations(self.len(), log_weights)?;
        let mut accumulator =
            ContactOccupancyAccumulator::new(StructureSetRead::topology(self), pairs, cutoff)?;
        observe_each(self, &observations, |index, structure, weight| {
            accumulator.observe(index, &structure, weight)
        })?;
        accumulator.finish()
    }

    /// Cartesian contact occupancies of pairs of atom groups, as defined by
    /// [`GroupContactOccupancyAccumulator`], over the geometries
    /// [`StructureSet::rmsf`] observes, with the same weights.
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::LogWeights`] when `log_weights` do not fit
    /// the set, [`ObservationError::NoObservations`] when no geometry is
    /// observed, [`ObservationError::Read`] when a geometry cannot be read,
    /// and the errors of [`GroupContactOccupancyAccumulator::new`] and
    /// [`GroupContactOccupancyAccumulator::observe`].
    pub fn group_contact_occupancy(
        &self,
        groups: impl IntoIterator<Item = AtomSelection>,
        pairs: impl IntoIterator<Item = (usize, usize)>,
        cutoff: Quantity<f64>,
        log_weights: Option<&[Option<f64>]>,
    ) -> Result<GroupContactOccupancyResult, ObservationError> {
        let observations = observations(self.len(), log_weights)?;
        let mut accumulator = GroupContactOccupancyAccumulator::new(
            StructureSetRead::topology(self),
            groups,
            pairs,
            cutoff,
        )?;
        observe_each(self, &observations, |index, structure, weight| {
            accumulator.observe(index, &structure, weight)
        })?;
        accumulator.finish()
    }
}
