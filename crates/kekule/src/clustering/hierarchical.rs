//! Pairwise distance matrices and agglomerative hierarchical clustering.

use crate::alignment::{
    best_kabsch, best_measure, check_fit_count, check_measurement_count, sealed,
    AlignedRmsdOptions, AlignmentError, AlignmentOptions, Coordinates, FitAtoms, NormalizedWeights,
    Pairs, PeriodicPolicy, RmsdScope,
};
use crate::math::DisjointSets;
use crate::parallel::{map_ranges, FirstFailure, Run, Stop};
use crate::structure::{StructureSet, StructureSetRead};
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};

use super::driver::{undirected, Clustered, FittedAtoms};
use super::run::Tracker;
use super::{Clustering, ClusteringError};

/// Symmetric pairwise distances between the members of one clustering,
/// stored once per unordered pair in [`CANONICAL_LENGTH_UNIT`].
///
/// Members are numbered by member position, from zero. The condensed order
/// lists the pairs `(i, j)` with `i < j` row by row:
/// `(0, 1), (0, 2), ..., (0, n - 1), (1, 2), ...`, the order SciPy's
/// `squareform` uses. Build one from RMSDs over [`AllPairs`] with
/// [`fitted_rmsd`](crate::alignment::fitted_rmsd) or its siblings, or from
/// any other distances with
/// [`Self::from_condensed`]. It stores `n (n - 1) / 2` values, so memory
/// grows quadratically with the member count.
#[derive(Debug, Clone, PartialEq)]
pub struct DistanceMatrix {
    members: usize,
    values: Vec<f64>,
}

impl DistanceMatrix {
    /// Validates condensed distances between `members` members: exactly
    /// `members (members - 1) / 2` finite, nonnegative lengths.
    ///
    /// # Errors
    ///
    /// - [`ClusteringError::MatrixTooLarge`] when the pair count overflows.
    /// - [`ClusteringError::Unit`] when `distances` are not lengths.
    /// - [`ClusteringError::CondensedLength`] for the wrong number of
    ///   distances, and [`ClusteringError::InvalidDistance`] naming the first
    ///   negative or non-finite one.
    pub fn from_condensed(
        members: usize,
        distances: Quantity<Vec<f64>>,
    ) -> Result<Self, ClusteringError> {
        let expected = condensed_len(members)?;
        let values = distances.into_unit(CANONICAL_LENGTH_UNIT)?.into_value();
        if values.len() != expected {
            return Err(ClusteringError::CondensedLength {
                members,
                expected,
                actual: values.len(),
            });
        }
        if let Some(index) = values
            .iter()
            .position(|value| !(value.is_finite() && *value >= 0.0))
        {
            return Err(ClusteringError::InvalidDistance { index });
        }
        Ok(Self { members, values })
    }

    /// The number of members.
    pub fn member_count(&self) -> usize {
        self.members
    }

    /// Whether the matrix covers no members.
    pub fn is_empty(&self) -> bool {
        self.members == 0
    }

    /// The distance between two members in either order; zero for a member
    /// and itself, and `None` outside the matrix.
    pub fn get(&self, first: usize, second: usize) -> Option<Quantity<f64>> {
        if first >= self.members || second >= self.members {
            return None;
        }
        Some(Quantity::new(self.at(first, second), CANONICAL_LENGTH_UNIT))
    }

    /// Every distance in condensed order.
    pub fn condensed(&self) -> Quantity<&[f64]> {
        Quantity::new(self.values.as_slice(), CANONICAL_LENGTH_UNIT)
    }

    /// Agglomerative clustering of the members under `linkage`.
    ///
    /// Repeatedly merges the two closest clusters until one remains, using
    /// the nearest-neighbor chain algorithm in `O(n^2)` time on a copy of
    /// the distances. Every supported linkage is monotone, so merges come
    /// out in nondecreasing height. Equal distances are resolved
    /// deterministically: a nearest-neighbor search keeps the previous chain
    /// member, then the lowest index, and equal heights keep merge order.
    pub fn dendrogram(&self, linkage: Linkage) -> Dendrogram {
        let joins = nearest_neighbor_chain(self, linkage);
        Dendrogram::from_joins(self.members, joins)
    }

    /// The distance between two members in canonical units.
    pub(super) fn at(&self, first: usize, second: usize) -> f64 {
        match first.cmp(&second) {
            std::cmp::Ordering::Equal => 0.0,
            std::cmp::Ordering::Less => self.values[condensed_index(self.members, first, second)],
            std::cmp::Ordering::Greater => {
                self.values[condensed_index(self.members, second, first)]
            }
        }
    }
}

/// Distances rescaled for summing weighted objectives over the members.
///
/// Every distance is multiplied by one power of two, the largest that keeps
/// `4 n` times the largest distance finite: one unless distances come within
/// that factor of `f64::MAX`. Objectives sum at most `3 n` distances
/// weighted by at most one, so they stay finite with room for rounding.
/// Scaling by a power of two is exact barring underflow, and rounding
/// commutes with it, so scaled objectives compare and tie exactly as
/// unscaled ones would without overflow. Scaled values are not lengths in
/// any unit and only ever compare with one another.
#[derive(Debug, Clone, Copy)]
pub(super) struct ObjectiveDistances<'a> {
    matrix: &'a DistanceMatrix,
    scale: f64,
}

impl<'a> ObjectiveDistances<'a> {
    pub(super) fn new(matrix: &'a DistanceMatrix) -> Self {
        let largest = matrix.values.iter().copied().fold(0.0, f64::max);
        let terms = 4.0 * matrix.members as f64;
        let mut scale = 1.0;
        while largest * scale * terms > f64::MAX {
            scale *= 0.5;
        }
        Self { matrix, scale }
    }

    /// The number of members.
    pub(super) fn len(&self) -> usize {
        self.matrix.members
    }

    /// The scaled distance between two members in either order.
    pub(super) fn at(&self, first: usize, second: usize) -> f64 {
        self.matrix.at(first, second) * self.scale
    }
}

/// How the distance between two clusters follows from member distances.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Linkage {
    /// The closest pair of members; clusters chain through close neighbors.
    Single,
    /// The farthest pair of members; a cut at height `h` leaves clusters
    /// whose members are all within `h` of one another.
    Complete,
    /// The mean over all member pairs (UPGMA), counting each member once
    /// regardless of its weight.
    Average,
}

/// Where to cut a [`Dendrogram`] into flat clusters.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Cut {
    /// Apply every merge at most this finite, nonnegative height.
    Height(Quantity<f64>),
    /// Apply merges in order until this many clusters remain, from one to
    /// the member count (zero only for no members).
    Count(usize),
}

/// The merge tree of an agglomerative clustering.
///
/// Members are clusters `0..member_count`; merge `k` creates cluster
/// `member_count + k`, the numbering SciPy's linkage matrices use. Merges
/// are in nondecreasing height.
#[derive(Debug, Clone, PartialEq)]
pub struct Dendrogram {
    members: usize,
    merges: Vec<DendrogramMerge>,
}

/// One merge of two clusters in a [`Dendrogram`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DendrogramMerge {
    clusters: [usize; 2],
    height: f64,
    size: usize,
    /// One member of each merged cluster.
    members: [usize; 2],
}

impl DendrogramMerge {
    /// The two merged clusters, lower number first.
    pub const fn clusters(&self) -> [usize; 2] {
        self.clusters
    }

    /// The linkage distance between them in [`CANONICAL_LENGTH_UNIT`].
    pub fn height(&self) -> Quantity<f64> {
        Quantity::new(self.height, CANONICAL_LENGTH_UNIT)
    }

    /// The number of members in the merged cluster.
    pub const fn size(&self) -> usize {
        self.size
    }
}

impl Dendrogram {
    /// The number of clustered members, the leaves of the tree.
    pub fn member_count(&self) -> usize {
        self.members
    }

    /// Every merge, in nondecreasing height.
    pub fn merges(&self) -> &[DendrogramMerge] {
        &self.merges
    }

    /// The flat cluster of every member after `cut`. Clusters are numbered
    /// in order of their lowest member.
    ///
    /// # Errors
    ///
    /// For [`Cut::Height`], [`ClusteringError::Unit`] when the height is not a
    /// length and [`ClusteringError::InvalidHeight`] when it is negative or not
    /// finite; for [`Cut::Count`], [`ClusteringError::InvalidClusterCount`]
    /// when the count is outside one to the member count (zero only for no
    /// members).
    pub fn cut(&self, cut: Cut) -> Result<Vec<usize>, ClusteringError> {
        let applied = match cut {
            Cut::Height(height) => {
                let height = height.value_in(CANONICAL_LENGTH_UNIT)?;
                if !(height.is_finite() && height >= 0.0) {
                    return Err(ClusteringError::InvalidHeight);
                }
                self.merges
                    .iter()
                    .take_while(|merge| merge.height <= height)
                    .count()
            }
            Cut::Count(count) => {
                let valid = if self.members == 0 {
                    count == 0
                } else {
                    (1..=self.members).contains(&count)
                };
                if !valid {
                    return Err(ClusteringError::InvalidClusterCount {
                        requested: count,
                        members: self.members,
                    });
                }
                self.members.saturating_sub(count)
            }
        };
        let mut sets = DisjointSets::new(self.members);
        for merge in &self.merges[..applied] {
            sets.union(merge.members[0], merge.members[1]);
        }
        let mut labels = vec![usize::MAX; self.members];
        let mut assignments = Vec::with_capacity(self.members);
        let mut clusters = 0;
        for member in 0..self.members {
            let root = sets.find(member);
            if labels[root] == usize::MAX {
                labels[root] = clusters;
                clusters += 1;
            }
            assignments.push(labels[root]);
        }
        Ok(assignments)
    }

    /// The clustering of a set after `cut`, each cluster represented by its
    /// heaviest member, the lowest of equal weights. The members are the
    /// geometries with a log weight in `log_weights` by increasing index, and
    /// the clustering covers every geometry of `log_weights`; without log
    /// weights, the members are the
    /// geometries `0..member_count`. It needs no distances, so a dendrogram
    /// kept from [`DistanceMatrix::dendrogram`] cuts again cheaply.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::cut`], and
    /// [`ClusteringError::MatrixMismatch`] when the dendrogram has another
    /// number of members than `log_weights` has log weights, and
    /// [`ClusteringError::LogWeights`] for a log weight that is not finite.
    pub fn clustering(
        &self,
        cut: Cut,
        log_weights: Option<&[Option<f64>]>,
    ) -> Result<Clustering, ClusteringError> {
        let clustered = Clustered::new(log_weights.map_or(self.members, <[_]>::len), log_weights)?;
        clustered.check_matrix(self.members)?;
        let assignments = self.cut(cut)?;
        let clusters = assignments.iter().max().map_or(0, |last| last + 1);
        let mut members = vec![Vec::new(); clusters];
        for (member, cluster) in assignments.iter().enumerate() {
            members[*cluster].push(member);
        }
        let representatives = members
            .iter()
            .map(|members| clustered.heaviest(members))
            .collect::<Vec<_>>();
        Ok(clustered.clustering(&assignments, &representatives))
    }

    /// Numbers merges found in any order, given as joined members and
    /// heights, after a stable sort by height.
    fn from_joins(members: usize, mut joins: Vec<(usize, usize, f64)>) -> Self {
        joins.sort_by(|a, b| a.2.total_cmp(&b.2));
        let mut sets = DisjointSets::new(members);
        let mut cluster = (0..members).collect::<Vec<_>>();
        let mut size = vec![1; members];
        let merges = joins
            .into_iter()
            .enumerate()
            .map(|(index, (first, second, height))| {
                let (a, b) = (sets.find(first), sets.find(second));
                let mut clusters = [cluster[a], cluster[b]];
                clusters.sort_unstable();
                let root = sets.union(a, b);
                cluster[root] = members + index;
                size[root] = size[a] + size[b];
                DendrogramMerge {
                    clusters,
                    height,
                    size: size[root],
                    members: [first, second],
                }
            })
            .collect();
        Self { members, merges }
    }
}

impl Clustered {
    fn cluster_hierarchical(
        &self,
        distances: &DistanceMatrix,
        linkage: Linkage,
        cut: Cut,
    ) -> Result<Clustering, ClusteringError> {
        self.check_matrix(distances.member_count())?;
        let assignments = distances.dendrogram(linkage).cut(cut)?;
        let representatives = weighted_medoids(&self.scaled_weights(), distances, &assignments);
        Ok(self.clustering(&assignments, &representatives))
    }
}

/// What each pair of a pairwise matrix measures, over pair sets that index
/// the members' loaded coordinates.
#[derive(Clone, Copy)]
enum PairKernel<'s, 'w> {
    Direct {
        sets: &'s [Pairs],
        weights: NormalizedWeights<'w>,
    },
    Fitted {
        sets: &'s [Pairs],
        weights: NormalizedWeights<'w>,
    },
    Aligned {
        fit_sets: &'s [Pairs],
        fit_weights: NormalizedWeights<'w>,
        measurement_sets: &'s [Pairs],
        measurement_weights: NormalizedWeights<'w>,
    },
}

/// The RMSDs between members: what each pair measures and the periodic
/// policy.
struct PairFits<'s, 'w> {
    kernel: PairKernel<'s, 'w>,
    policy: PeriodicPolicy,
}

impl PairFits<'_, '_> {
    /// The RMSD of `moving` to `reference`.
    fn value(
        &self,
        moving: Coordinates<'_>,
        reference: Coordinates<'_>,
    ) -> Result<f64, AlignmentError> {
        match self.kernel {
            PairKernel::Direct { sets, weights } => {
                best_measure(moving, reference, sets, weights, self.policy, None)
            }
            PairKernel::Fitted { sets, weights } => {
                Ok(best_kabsch(moving, reference, sets, weights, self.policy)?
                    .rmsd()
                    .into_value())
            }
            PairKernel::Aligned {
                fit_sets,
                fit_weights,
                measurement_sets,
                measurement_weights,
            } => {
                let fit = best_kabsch(moving, reference, fit_sets, fit_weights, self.policy)?;
                best_measure(
                    moving,
                    reference,
                    measurement_sets,
                    measurement_weights,
                    self.policy,
                    Some(fit.transform()),
                )
            }
        }
    }

    /// The RMSD of every unordered pair of `members`, in condensed order,
    /// with failures naming the geometries `geometries` lists; the one loop
    /// behind every pairwise matrix.
    fn all_pairs(
        &self,
        members: &[Coordinates<'_>],
        geometries: &[usize],
        tracker: &Tracker<'_>,
    ) -> Result<Vec<f64>, ClusteringError> {
        let count = members.len();
        let expected = condensed_len(count)?;
        let failure = FirstFailure::new();
        let ranges = map_ranges(
            tracker.executor(),
            expected,
            tracker.fits_per_work_item(),
            |pairs| {
                let (mut moving, mut reference) = condensed_pair(count, pairs.start);
                let mut values = Vec::with_capacity(pairs.len());
                let mut fits = 0;
                for pair in pairs {
                    if failure.precedes(pair) {
                        return Err(Stop::Superseded);
                    }
                    let value =
                        self.value(members[moving], members[reference])
                            .map_err(|source| {
                                failure.record(pair);
                                ClusteringError::PairRmsd {
                                    first: geometries[moving],
                                    second: geometries[reference],
                                    source: Box::new(source),
                                }
                            })?;
                    values.push(value);
                    fits += 1;
                    if fits == tracker.fits_per_checkpoint() {
                        tracker.checkpoint(fits)?;
                        fits = 0;
                    }
                    reference += 1;
                    if reference == count {
                        moving += 1;
                        reference = moving + 1;
                    }
                }
                tracker.finish(fits);
                Ok(values)
            },
        );
        let mut values = Vec::with_capacity(expected);
        for range in ranges {
            values.extend(range.map_err(Stop::into_error)?);
        }
        Ok(values)
    }
}

/// Every unordered pair of listed geometries of a set, the scope of a
/// pairwise RMSD matrix: [`rmsd`](crate::alignment::rmsd),
/// [`fitted_rmsd`](crate::alignment::fitted_rmsd) or
/// [`aligned_rmsd`](crate::alignment::aligned_rmsd) over it gives a
/// [`DistanceMatrix`].
///
/// `reader` is a [`StructureSet`] or any other [`StructureSetRead`], such as
/// a set read from a file or a [`Processed`](crate::traj::Processed) reader.
/// Every geometry is a member unless [`Self::indices`] lists some; member
/// `i` of the matrix is the `i`th listed geometry. To match
/// [`StructureSet::cluster_hierarchical`] or
/// [`StructureSet::cluster_k_medoids`] under log weights, list the
/// geometries that have one, by increasing index.
///
/// The pairing is a selection or a
/// [`SymmetricSelection`](crate::alignment::SymmetricSelection) of the set's
/// layout, so each distance is the same whichever member moves; an
/// [`AtomCorrespondence`](crate::alignment::AtomCorrespondence) is rejected.
/// Each unordered pair is measured once, lower member moving, so the cost is
/// `n (n - 1) / 2` measurements (times symmetry permutations). Each member is
/// lent or read once and only its paired atoms are kept, so memory grows with
/// the members times the paired atoms, and a set over a file works too.
///
/// Under a [`Run`] (the `_with` functions), members load in ranges on its
/// executor, and the pairs split, in condensed order, into contiguous ranges
/// whose distances join in order. Each distance is one measurement whatever
/// thread makes it, and a failure reports the first failing pair in
/// condensed order, so the matrix and any error do not depend on the
/// executor. Progress counts pairs measured, of `n (n - 1) / 2`; cancellation
/// is also polled before each member is loaded.
///
/// ```
/// use std::num::NonZeroUsize;
/// use std::sync::atomic::{AtomicU64, Ordering};
/// use kekule::alignment::{fitted_rmsd, fitted_rmsd_with};
/// use kekule::clustering::{AllPairs, Cut, Linkage};
/// use kekule::math::Point3;
/// use kekule::parallel::{Progress, Run, ScopedThreads};
/// use kekule::structure::{Geometry, Positions, StructureSet};
/// use kekule::topology::AtomSelection;
/// use kekule::units::{Quantity, ANGSTROM};
///
/// let topology = kekule::smiles::to_topology("CCO")?;
/// let mut set = StructureSet::new(topology.clone());
/// for stretch in [1.0, 1.0, 1.01, 1.3, 1.31] {
///     let points = [
///         Point3::new(0.0, 0.0, 0.0),
///         Point3::new(1.5 * stretch, 0.0, 0.0),
///         Point3::new(2.0, 1.2, 0.0),
///     ];
///     set.push(Geometry::new(Positions::new(Quantity::new(points, ANGSTROM))?), None)?;
/// }
/// // Geometries 1 to 4 weigh the same; geometry 0 is left out.
/// let log_weights = [None, Some(0.0), Some(0.0), Some(0.0), Some(0.0)];
/// let weighted = (0..set.len()).filter(|&index| log_weights[index].is_some());
///
/// let atoms = AtomSelection::all(topology);
/// let pairs = AllPairs::new(&set).indices(weighted);
/// let matrix = fitted_rmsd(pairs.clone(), &atoms, Default::default())?;
/// assert_eq!(matrix.member_count(), 4);
/// let cut = Cut::Height(Quantity::new(0.1, ANGSTROM));
/// let clustering =
///     set.cluster_hierarchical(&matrix, Some(&log_weights), Linkage::Complete, cut)?;
/// // By geometry: geometries 1 and 2, then 3 and 4.
/// assert_eq!(clustering.cluster_of(2), Some(0));
/// assert_eq!(clustering.cluster_of(3), Some(1));
/// assert_eq!(clustering.cluster_of(0), None);
///
/// // The same matrix on two threads, counting the pairs fitted.
/// let threads = ScopedThreads::new(NonZeroUsize::new(2).unwrap());
/// let fitted = AtomicU64::new(0);
/// let progress = |progress: Progress| {
///     fitted.store(progress.completed(), Ordering::Relaxed);
/// };
/// let run = Run::default().with_executor(&threads).with_progress(&progress);
/// assert_eq!(fitted_rmsd_with(pairs, &atoms, Default::default(), run)?, matrix);
/// assert_eq!(fitted.into_inner(), 6);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// Over this scope the RMSD functions fail with
/// - [`ClusteringError::DirectedCorrespondence`] when a pairing is an
///   [`AtomCorrespondence`](crate::alignment::AtomCorrespondence);
/// - [`ClusteringError::Alignment`] when a pairing does not belong to the
///   set's layout, has too few pairs, or the explicit weights are invalid;
/// - [`ClusteringError::PairRmsd`] naming both geometries when one pair's
///   fit or measurement fails;
/// - [`ClusteringError::MatrixTooLarge`] when the pair count overflows;
/// - [`ClusteringError::Read`] when a member cannot be read, the first
///   failing member in order;
/// - [`ClusteringError::Cancelled`] once a run's cancellation is requested.
#[derive(Clone)]
pub struct AllPairs<'a> {
    reader: &'a dyn StructureSetRead,
    indices: Option<Vec<usize>>,
}

impl<'a> AllPairs<'a> {
    /// Every pair of `reader`'s geometries.
    pub fn new(reader: &'a dyn StructureSetRead) -> Self {
        Self {
            reader,
            indices: None,
        }
    }

    /// Pairs only the geometries `indices` lists; member `i` of the matrix
    /// is the `i`th of them.
    #[must_use]
    pub fn indices(mut self, indices: impl IntoIterator<Item = usize>) -> Self {
        self.indices = Some(indices.into_iter().collect());
        self
    }

    /// The pairwise matrix of what `measured` measures.
    fn matrix(
        self,
        measured: PairMeasured<'_, '_>,
        run: Run<'_>,
    ) -> Result<DistanceMatrix, ClusteringError> {
        let members = self
            .indices
            .unwrap_or_else(|| (0..self.reader.len()).collect());
        let pairings = match measured {
            PairMeasured::Direct(atoms, _) | PairMeasured::Fitted(atoms, _) => {
                vec![undirected(atoms)?]
            }
            PairMeasured::Aligned(fit, measurement, _) => {
                vec![undirected(fit)?, undirected(measurement)?]
            }
        };
        let count = members.len();
        let expected = condensed_len(count)?;
        let Some(&first) = members.first() else {
            Tracker::start(run, 0, 0)?;
            return Ok(DistanceMatrix {
                members: 0,
                values: Vec::new(),
            });
        };
        let fitted = FittedAtoms::new(self.reader, first, &pairings)?;
        let pair_count = pairings.iter().map(|atoms| atoms.pair_count()).sum();
        let (kernel, policy) = match measured {
            PairMeasured::Direct(atoms, options) => {
                check_measurement_count(atoms.pair_count())?;
                let weights = NormalizedWeights::new(options.weighting(), atoms.pair_count())?;
                let sets = &fitted.sets[0];
                (
                    PairKernel::Direct { sets, weights },
                    options.periodic_policy(),
                )
            }
            PairMeasured::Fitted(atoms, options) => {
                check_fit_count(atoms.pair_count())?;
                let weights = NormalizedWeights::new(options.weighting(), atoms.pair_count())?;
                let sets = &fitted.sets[0];
                (
                    PairKernel::Fitted { sets, weights },
                    options.periodic_policy(),
                )
            }
            PairMeasured::Aligned(fit, measurement, options) => {
                check_fit_count(fit.pair_count())?;
                check_measurement_count(measurement.pair_count())?;
                let kernel = PairKernel::Aligned {
                    fit_sets: &fitted.sets[0],
                    fit_weights: NormalizedWeights::new(
                        options.fit().weighting(),
                        fit.pair_count(),
                    )?,
                    measurement_sets: &fitted.sets[1],
                    measurement_weights: NormalizedWeights::new(
                        options.measurement_weighting(),
                        measurement.pair_count(),
                    )?,
                };
                (kernel, options.fit().periodic_policy())
            }
        };
        let tracker = Tracker::start(run, expected, pair_count)?;
        let loaded = fitted.load(self.reader, &members, &tracker)?;
        let coordinates = FittedAtoms::coordinates(&loaded);
        let fits = PairFits { kernel, policy };
        let values = fits.all_pairs(&coordinates, &members, &tracker)?;
        Ok(DistanceMatrix {
            members: count,
            values,
        })
    }
}

impl std::fmt::Debug for AllPairs<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("AllPairs")
            .field("len", &self.reader.len())
            .field("indices", &self.indices)
            .finish()
    }
}

/// What each pair of an [`AllPairs`] matrix measures.
#[derive(Clone, Copy)]
enum PairMeasured<'a, 'w> {
    Direct(FitAtoms<'a>, AlignmentOptions<'w>),
    Fitted(FitAtoms<'a>, AlignmentOptions<'w>),
    Aligned(FitAtoms<'a>, FitAtoms<'a>, AlignedRmsdOptions<'w>),
}

impl sealed::Sealed for AllPairs<'_> {}

impl<'a> RmsdScope<'a> for AllPairs<'a> {
    type Output = DistanceMatrix;
    type Error = ClusteringError;

    fn direct(
        self,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        run: Run<'_>,
        _: sealed::Token,
    ) -> Result<DistanceMatrix, ClusteringError> {
        self.matrix(PairMeasured::Direct(atoms, options), run)
    }

    fn fitted(
        self,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        run: Run<'_>,
        _: sealed::Token,
    ) -> Result<DistanceMatrix, ClusteringError> {
        self.matrix(PairMeasured::Fitted(atoms, options), run)
    }

    fn aligned(
        self,
        fit: FitAtoms<'a>,
        measurement: FitAtoms<'a>,
        options: AlignedRmsdOptions<'_>,
        run: Run<'_>,
        _: sealed::Token,
    ) -> Result<DistanceMatrix, ClusteringError> {
        self.matrix(PairMeasured::Aligned(fit, measurement, options), run)
    }
}

/// The weighted medoid of every cluster of `assignments`, whose clusters
/// are numbered densely from zero, with members weighted by `weights`.
fn weighted_medoids(
    weights: &[f64],
    distances: &DistanceMatrix,
    assignments: &[usize],
) -> Vec<usize> {
    let distances = ObjectiveDistances::new(distances);
    let clusters = assignments.iter().max().map_or(0, |last| last + 1);
    let mut members = vec![Vec::new(); clusters];
    for (member, cluster) in assignments.iter().enumerate() {
        members[*cluster].push(member);
    }
    members
        .iter()
        .map(|cluster| {
            let mut best = (cluster[0], f64::INFINITY);
            for candidate in cluster {
                let cost = cluster
                    .iter()
                    .map(|other| weights[*other] * distances.at(*candidate, *other))
                    .sum::<f64>();
                if cost < best.1 {
                    best = (*candidate, cost);
                }
            }
            best.0
        })
        .collect()
}

impl StructureSet {
    /// Hierarchical clustering of the members, on `distances` indexed by
    /// member position ([`AllPairs`] over the geometries with a log
    /// weight), cut into flat clusters, each represented by its weighted
    /// medoid: the geometries with a log weight in `log_weights`, or every
    /// geometry, each weighing the same, without log weights.
    ///
    /// The dendrogram depends on distances only; see
    /// [`DistanceMatrix::dendrogram`]. The representative of a cluster is
    /// the member minimizing the weight-summed distance to the cluster's
    /// members, `sum_j w_j d(i, j)`, with exact weights, ties to the lowest
    /// index. Clusters are numbered in order of their lowest member.
    /// Geometries without a log weight are in no cluster.
    ///
    /// # Errors
    ///
    /// [`ClusteringError::LogWeights`] when `log_weights` do not fit the
    /// set, [`ClusteringError::MatrixMismatch`] when the matrix
    /// covers a different member count, and the errors of
    /// [`Dendrogram::cut`] for `cut`.
    pub fn cluster_hierarchical(
        &self,
        distances: &DistanceMatrix,
        log_weights: Option<&[Option<f64>]>,
        linkage: Linkage,
        cut: Cut,
    ) -> Result<Clustering, ClusteringError> {
        Clustered::new(self.len(), log_weights)?.cluster_hierarchical(distances, linkage, cut)
    }
}

/// The number of unordered pairs of `members` members.
fn condensed_len(members: usize) -> Result<usize, ClusteringError> {
    members
        .checked_mul(members.saturating_sub(1))
        .map(|pairs| pairs / 2)
        .ok_or(ClusteringError::MatrixTooLarge { members })
}

/// The condensed position of the pair `(first, second)` with `first < second`.
fn condensed_index(members: usize, first: usize, second: usize) -> usize {
    first * members - first * (first + 1) / 2 + (second - first - 1)
}

/// The pair `(first, second)` at condensed position `index`, the inverse of
/// [`condensed_index`]; `(members - 1, members)` just past the last pair.
fn condensed_pair(members: usize, mut index: usize) -> (usize, usize) {
    let mut first = 0;
    while first + 1 < members && index >= members - 1 - first {
        index -= members - 1 - first;
        first += 1;
    }
    (first, first + 1 + index)
}

/// Joins of the nearest-neighbor chain algorithm (Müllner 2011, sec. 3.2),
/// as `(member, member, height)` in the order they are found.
///
/// Slot `s` always holds the cluster containing member `s`; a merge keeps
/// the lower slot and retires the higher one.
fn nearest_neighbor_chain(
    distances: &DistanceMatrix,
    linkage: Linkage,
) -> Vec<(usize, usize, f64)> {
    let members = distances.members;
    let mut working = distances.values.clone();
    let at = |working: &[f64], first: usize, second: usize| {
        let (low, high) = if first < second {
            (first, second)
        } else {
            (second, first)
        };
        working[condensed_index(members, low, high)]
    };
    let mut active = vec![true; members];
    let mut size = vec![1_usize; members];
    let mut joins = Vec::with_capacity(members.saturating_sub(1));
    let mut chain: Vec<usize> = Vec::new();
    for _ in 1..members {
        if chain.is_empty() {
            chain.push(
                active
                    .iter()
                    .position(|alive| *alive)
                    .expect("two clusters remain"),
            );
        }
        let (a, b) = loop {
            let current = *chain.last().expect("nonempty chain");
            let previous = chain.len().checked_sub(2).map(|index| chain[index]);
            // Keeping the previous chain member on ties guarantees progress.
            let mut nearest = previous.map(|slot| (slot, at(&working, current, slot)));
            for (slot, alive) in active.iter().enumerate() {
                if !*alive || slot == current {
                    continue;
                }
                let distance = at(&working, current, slot);
                if nearest.is_none_or(|(_, best)| distance < best) {
                    nearest = Some((slot, distance));
                }
            }
            let (next, _) = nearest.expect("another active cluster");
            if Some(next) == previous {
                chain.truncate(chain.len() - 2);
                break (current, next);
            }
            chain.push(next);
        };
        let (low, high) = if a < b { (a, b) } else { (b, a) };
        joins.push((low, high, at(&working, low, high)));
        for (slot, alive) in active.iter().enumerate() {
            if !*alive || slot == low || slot == high {
                continue;
            }
            let (to_low, to_high) = (at(&working, low, slot), at(&working, high, slot));
            let merged = match linkage {
                Linkage::Single => to_low.min(to_high),
                Linkage::Complete => to_low.max(to_high),
                Linkage::Average => {
                    // The size-weighted mean, stepped from one input towards
                    // the other so no intermediate exceeds the larger input;
                    // summing scaled inputs first overflows near `f64::MAX`.
                    // Clamping keeps rounding from leaving the inputs' range.
                    let (low_size, high_size) = (size[low] as f64, size[high] as f64);
                    let fraction = high_size / (low_size + high_size);
                    (to_low + (to_high - to_low) * fraction)
                        .clamp(to_low.min(to_high), to_low.max(to_high))
                }
            };
            let (first, second) = if low < slot { (low, slot) } else { (slot, low) };
            working[condensed_index(members, first, second)] = merged;
        }
        size[low] += size[high];
        active[high] = false;
    }
    joins
}

#[cfg(test)]
mod tests;
