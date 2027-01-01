//! Rigid superposition of paired atoms: fitting, RMSD, the weighted Kabsch
//! kernel, and their options and errors.

use crate::diagnostics::{AnalysisError, AnalysisErrorKind};
use kekule_core::diagnostics::{Count, Countable, LengthMismatch, TopologyMismatch};
use std::fmt;

use kekule_core::math::{Matrix3, Point3, RigidTransform, Vector3};
use kekule_core::structure::StructureView;
use kekule_core::topology::{AtomIndex, AtomSelection};
use kekule_core::units::Length;

use super::{AtomCorrespondence, LabelCorrespondence, SequenceCorrespondence, SymmetricSelection};

/// Moving/reference topology atom index pairs.
pub(crate) type Pairs = Vec<(AtomIndex, AtomIndex)>;

pub(super) const MIN_FIT_ATOMS: usize = 3;

/// Variance-relative rank threshold used for centered selected geometry.
///
/// Rank two requires `lambda_2 > lambda_1 * RANK_RELATIVE_TOLERANCE`, where
/// the lambdas are the two largest eigenvalues of the weighted scatter matrix.
const RANK_RELATIVE_TOLERANCE: f64 = 1.0e-12;
const JACOBI_RELATIVE_TOLERANCE: f64 = 64.0 * f64::EPSILON;
const JACOBI_MAX_SWEEPS: usize = 24;

/// The atoms paired between a moving and a reference view.
#[derive(Debug, Clone, Copy)]
pub enum FitAtoms<'a> {
    /// Each selected atom pairs with itself; both views and the selection share
    /// one topology layout. Pairs follow sorted selection order.
    Selection(&'a AtomSelection),
    /// Explicit ordered pairs between two topologies, in pair order.
    Correspondence(&'a AtomCorrespondence),
    /// A selection paired under every symmetry permutation, keeping the one
    /// with the smallest RMSD; both views and the selection share one
    /// topology layout. Pairs follow sorted selection order on the reference
    /// side.
    Symmetric(&'a SymmetricSelection),
}

impl<'a> From<&'a AtomSelection> for FitAtoms<'a> {
    fn from(selection: &'a AtomSelection) -> Self {
        Self::Selection(selection)
    }
}

impl<'a> From<&'a AtomCorrespondence> for FitAtoms<'a> {
    fn from(correspondence: &'a AtomCorrespondence) -> Self {
        Self::Correspondence(correspondence)
    }
}

impl<'a> From<&'a LabelCorrespondence> for FitAtoms<'a> {
    fn from(correspondence: &'a LabelCorrespondence) -> Self {
        Self::Correspondence(correspondence.correspondence())
    }
}

impl<'a> From<&'a SequenceCorrespondence> for FitAtoms<'a> {
    fn from(correspondence: &'a SequenceCorrespondence) -> Self {
        Self::Correspondence(correspondence.correspondence())
    }
}

impl<'a> From<&'a SymmetricSelection> for FitAtoms<'a> {
    fn from(selection: &'a SymmetricSelection) -> Self {
        Self::Symmetric(selection)
    }
}

impl FitAtoms<'_> {
    /// Number of atom pairs.
    pub fn pair_count(self) -> usize {
        match self {
            Self::Selection(selection) => selection.indices().len(),
            Self::Correspondence(correspondence) => correspondence.len(),
            Self::Symmetric(selection) => selection.len(),
        }
    }

    /// Whether there are no atom pairs.
    pub fn is_empty(self) -> bool {
        self.pair_count() == 0
    }

    /// Validates the pairing against both views and returns its candidate
    /// pair sets: one, or one per symmetry permutation with the identity
    /// first. Every set has the same length and reference order.
    pub(crate) fn pair_sets(
        self,
        moving: StructureView<'_>,
        reference: StructureView<'_>,
    ) -> Result<Vec<Pairs>, AnalysisError> {
        match self {
            Self::Selection(selection) => {
                check_selection(selection, moving, reference)?;
                Ok(vec![selection
                    .indices()
                    .iter()
                    .map(|index| (*index, *index))
                    .collect()])
            }
            Self::Correspondence(correspondence) => {
                correspondence.ensure_compatible(moving.topology(), reference.topology())?;
                Ok(vec![correspondence.index_pairs().to_vec()])
            }
            Self::Symmetric(symmetric) => {
                check_selection(symmetric.selection(), moving, reference)?;
                Ok(symmetric.pair_sets())
            }
        }
    }
}

fn check_selection(
    selection: &AtomSelection,
    moving: StructureView<'_>,
    reference: StructureView<'_>,
) -> Result<(), AnalysisError> {
    if !moving.topology().shares_layout(reference.topology()) {
        return Err(AnalysisError::topology_mismatch(
            TopologyMismatch::Reference,
        ));
    }
    selection
        .ensure_compatible(moving.topology_arc())
        .map_err(|_| AnalysisError::topology_mismatch(TopologyMismatch::Selection))
}

/// Fits `moving` onto `reference` with the Kabsch algorithm.
///
/// Uses the default options; [`fit_with()`] takes others.
///
/// The fit minimizes `sum(w_i * |R x_i + t - y_i|^2)` subject to a proper
/// right-handed rotation, over at least three pairs spanning two dimensions.
/// The options select the weights, which follow pair order, and the periodic
/// policy; the default weights are uniform. The result maps moving coordinates
/// into the reference coordinate system, and its RMSD is the weighted post-fit
/// value.
///
/// # Errors
///
/// - [`AnalysisErrorKind::TopologyMismatch`] when a selection's views, the
///   selection itself or a correspondence do not share one topology layout.
/// - [`AnalysisErrorKind::LengthMismatch`],
///   [`AnalysisErrorKind::NonFiniteWeight`], or
///   [`AnalysisErrorKind::NonPositiveWeight`] for invalid explicit weights.
/// - [`AnalysisErrorKind::PeriodicCoordinates`] when either view has a cell under
///   [`PeriodicPolicy::RejectPeriodic`].
/// - [`AnalysisErrorKind::InsufficientSelectedAtoms`] for fewer than three fit
///   pairs, and [`AnalysisErrorKind::DegenerateGeometry`] when the paired
///   coordinates do not span two dimensions.
/// - [`AnalysisErrorKind::NumericalFailure`] or
///   [`AnalysisErrorKind::InvalidRigidTransform`] when the solution is not finite.
pub fn fit<'m, 'r, 'a>(
    moving: impl Into<StructureView<'m>>,
    reference: impl Into<StructureView<'r>>,
    atoms: impl Into<FitAtoms<'a>>,
) -> Result<RigidAlignment, AnalysisError> {
    let moving = moving.into();
    let reference = reference.into();
    fit_with(moving, reference, atoms, &Default::default())
}

/// [`fit()`] under `options`.
///
/// # Errors
///
/// As [`fit()`].
pub fn fit_with<'m, 'r, 'a>(
    moving: impl Into<StructureView<'m>>,
    reference: impl Into<StructureView<'r>>,
    atoms: impl Into<FitAtoms<'a>>,
    options: &AlignmentOptions<'_>,
) -> Result<RigidAlignment, AnalysisError> {
    let moving = moving.into();
    let reference = reference.into();
    let atoms = atoms.into();
    let sets = atoms.pair_sets(moving, reference)?;
    let weights = NormalizedWeights::new(options.weighting, atoms.pair_count())?;
    best_kabsch(moving, reference, &sets, weights, options.periodic_policy)
}

/// The positions of one structure as the fitting and measuring kernels
/// read them: a structure's own, or the fitted atoms of one loaded alone,
/// which pairs then index.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Coordinates<'a> {
    /// Positions in nm.
    pub(crate) points: &'a [Point3],
    /// Whether the structure has a periodic cell.
    pub(crate) periodic: bool,
}

impl<'a> From<StructureView<'a>> for Coordinates<'a> {
    fn from(view: StructureView<'a>) -> Self {
        Self {
            points: view.geometry().positions().values(),
            periodic: view.cell().is_some(),
        }
    }
}

/// The fit with the smallest RMSD over candidate pair sets; ties keep the
/// earliest set. Any failing set fails the fit.
pub(crate) fn best_kabsch<'m, 'r>(
    moving: impl Into<Coordinates<'m>>,
    reference: impl Into<Coordinates<'r>>,
    sets: &[Pairs],
    weights: NormalizedWeights<'_>,
    policy: PeriodicPolicy,
) -> Result<RigidAlignment, AnalysisError> {
    best_coordinates_kabsch(moving.into(), reference.into(), sets, weights, policy)
        .map(|(_, alignment)| alignment)
}

/// [`best_kabsch`] on coordinates, with the index of the winning set; kept
/// out of line: inlined into its callers, such as the pairwise matrix's
/// loop, the kernel compiles to slower code and a fit takes about 40 %
/// longer.
#[inline(never)]
pub(super) fn best_coordinates_kabsch(
    moving: Coordinates<'_>,
    reference: Coordinates<'_>,
    sets: &[Pairs],
    weights: NormalizedWeights<'_>,
    policy: PeriodicPolicy,
) -> Result<(usize, RigidAlignment), AnalysisError> {
    let mut best: Option<(usize, RigidAlignment)> = None;
    for (index, pairs) in sets.iter().enumerate() {
        let alignment = kabsch_pairs(moving, reference, pairs, weights, policy)?;
        if best
            .as_ref()
            .is_none_or(|(_, best)| alignment.rmsd.as_nm() < best.rmsd.as_nm())
        {
            best = Some((index, alignment));
        }
    }
    best.ok_or_else(empty_selection)
}

/// The smallest measured RMSD over candidate pair sets.
pub(crate) fn best_measure<'m, 'r>(
    moving: impl Into<Coordinates<'m>>,
    reference: impl Into<Coordinates<'r>>,
    sets: &[Pairs],
    weights: NormalizedWeights<'_>,
    policy: PeriodicPolicy,
    transform: Option<RigidTransform>,
) -> Result<f64, AnalysisError> {
    let (moving, reference) = (moving.into(), reference.into());
    let mut best = f64::INFINITY;
    for pairs in sets {
        best = best.min(measure_pairs(
            moving, reference, pairs, weights, policy, transform,
        )?);
    }
    if sets.is_empty() {
        return Err(empty_selection());
    }
    Ok(best)
}

fn check_periodic(
    moving: Coordinates<'_>,
    reference: Coordinates<'_>,
    policy: PeriodicPolicy,
) -> Result<(), AnalysisError> {
    let moving_periodic = moving.periodic;
    let reference_periodic = reference.periodic;
    if policy == PeriodicPolicy::RejectPeriodic && (moving_periodic || reference_periodic) {
        return Err(periodic_coordinates(moving_periodic, reference_periodic));
    }
    Ok(())
}

/// RMSD requires at least one pair.
pub(crate) fn check_measurement_count(pairs: usize) -> Result<(), AnalysisError> {
    if pairs == 0 {
        return Err(empty_selection());
    }
    Ok(())
}

/// A determined rigid fit requires at least [`MIN_FIT_ATOMS`] pairs.
pub(crate) fn check_fit_count(pairs: usize) -> Result<(), AnalysisError> {
    if pairs < MIN_FIT_ATOMS {
        let noun = if pairs == 1 { "atom" } else { "atoms" };
        return Err(AnalysisError::new(
            AnalysisErrorKind::InsufficientSelectedAtoms {
                selected: pairs,
                minimum: MIN_FIT_ATOMS,
            },
            format!(
                "The selection has {} {noun}. Rigid alignment needs at least {MIN_FIT_ATOMS}.",
                Count(pairs)
            ),
        ));
    }
    Ok(())
}

/// Weighted RMSD over validated pairs, optionally after moving coordinates
/// are transformed.
pub(super) fn measure_pairs(
    moving: Coordinates<'_>,
    reference: Coordinates<'_>,
    pairs: &[(AtomIndex, AtomIndex)],
    weights: NormalizedWeights<'_>,
    policy: PeriodicPolicy,
    transform: Option<RigidTransform>,
) -> Result<f64, AnalysisError> {
    check_measurement_count(pairs.len())?;
    check_periodic(moving, reference, policy)?;
    let moving_positions = moving.points;
    let reference_positions = reference.points;
    let mut squared_residual = CompensatedSum::default();
    let mut weight_sum = CompensatedSum::default();
    for (pair_index, (moving_index, reference_index)) in pairs.iter().enumerate() {
        let mut point = moving_positions[moving_index.index()];
        if let Some(transform) = transform {
            point = transform.transform_point(point);
        }
        let residual = point - reference_positions[reference_index.index()];
        let weight = weights.at(pair_index);
        squared_residual.add(weight * residual.norm_squared());
        weight_sum.add(weight);
    }
    let mean_squared_residual = squared_residual.value() / weight_sum.value();
    if !mean_squared_residual.is_finite() || mean_squared_residual < 0.0 {
        return Err(numerical_failure());
    }
    Ok(mean_squared_residual.sqrt())
}

pub(super) fn kabsch_pairs(
    moving: Coordinates<'_>,
    reference: Coordinates<'_>,
    pairs: &[(AtomIndex, AtomIndex)],
    weights: NormalizedWeights<'_>,
    policy: PeriodicPolicy,
) -> Result<RigidAlignment, AnalysisError> {
    let selected_atom_count = pairs.len();
    check_fit_count(selected_atom_count)?;
    check_periodic(moving, reference, policy)?;

    let moving_positions = moving.points;
    let reference_positions = reference.points;

    let mut moments = AlignmentMoments::default();
    for (pair_index, (moving_index, reference_index)) in pairs.iter().enumerate() {
        moments.add(
            moving_positions[moving_index.index()] - Point3::origin(),
            reference_positions[reference_index.index()] - Point3::origin(),
            weights.at(pair_index),
        );
    }
    let moments = moments.finish()?;

    ensure_rank_two(moments.moving_scatter, AlignmentGeometry::Moving)?;
    ensure_rank_two(moments.reference_scatter, AlignmentGeometry::Reference)?;

    let rotation = proper_rotation(moments.cross_covariance)?;
    let translation =
        moments.reference_centroid - rotation.transform_vector(moments.moving_centroid);
    let transform = RigidTransform::new(rotation, translation).map_err(|error| {
        AnalysisError::new(
            AnalysisErrorKind::InvalidRigidTransform,
            "The fitted rigid transform is invalid.",
        )
        .with_source(error)
    })?;

    let mut weighted_squared_residual = CompensatedSum::default();
    for (pair_index, (moving_index, reference_index)) in pairs.iter().enumerate() {
        let moving_centered =
            (moving_positions[moving_index.index()] - Point3::origin()) - moments.moving_centroid;
        let reference_centered = (reference_positions[reference_index.index()] - Point3::origin())
            - moments.reference_centroid;
        let residual = rotation.transform_vector(moving_centered) - reference_centered;
        weighted_squared_residual.add(weights.at(pair_index) * residual.norm_squared());
    }
    let mean_squared_residual = weighted_squared_residual.value() / moments.weight_sum;
    if !mean_squared_residual.is_finite() || mean_squared_residual < 0.0 {
        return Err(numerical_failure());
    }

    Ok(RigidAlignment {
        transform,
        rmsd: Length::from_nm(mean_squared_residual.sqrt()),
        selected_atom_count,
    })
}

/// Options shared by fitting and RMSD measurement.
#[derive(Debug, Clone, Copy, Default)]
pub struct AlignmentOptions<'a> {
    /// Per-pair weighting.
    pub weighting: Weighting<'a>,
    /// Handling of views carrying periodic cells.
    pub periodic_policy: PeriodicPolicy,
}

/// Per-pair weighting for fitting and RMSD.
#[derive(Debug, Clone, Copy, Default)]
pub enum Weighting<'a> {
    /// Give every pair equal weight.
    #[default]
    Uniform,
    /// Positive finite weights in pair order.
    Explicit(&'a [f64]),
}

/// Policy for views carrying periodic cells.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PeriodicPolicy {
    /// Reject either input when it carries a periodic cell.
    RejectPeriodic,
    /// Ignore cells and use the stored Cartesian coordinates, with no
    /// imaging, wrapping or molecule reconstruction.
    #[default]
    UseStoredCoordinates,
}

/// One successful proper rigid fit from moving to reference coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct RigidAlignment {
    /// The transform mapping moving coordinates into reference coordinates.
    pub transform: RigidTransform,
    /// Post-fit weighted RMSD.
    pub rmsd: Length,
    /// Number of atom pairs the fit used.
    pub selected_atom_count: usize,
}

/// The geometry whose numerical rank was insufficient for a determined fit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlignmentGeometry {
    /// The selected moving coordinates are rank deficient.
    Moving,
    /// The selected reference coordinates are rank deficient.
    Reference,
    /// The moving/reference cross-covariance cannot determine two axes.
    CrossCovariance,
}

impl fmt::Display for AlignmentGeometry {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Moving => formatter.write_str("selected moving"),
            Self::Reference => formatter.write_str("selected reference"),
            Self::CrossCovariance => formatter.write_str("selected cross-covariance"),
        }
    }
}

/// The error of an alignment whose numerical solution is not finite.
pub(crate) fn numerical_failure() -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::NumericalFailure,
        "The rigid alignment did not reach a finite solution.",
    )
}

/// The error of an RMSD over no atom pairs.
pub(crate) fn empty_selection() -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::EmptySelection,
        "The selection is empty. RMSD needs at least one atom pair.",
    )
}

/// The error of paired coordinates of `geometry` that span fewer than two
/// dimensions.
fn degenerate_geometry(geometry: AlignmentGeometry) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::DegenerateGeometry { geometry },
        format!("The {geometry} geometry does not span two dimensions."),
    )
}

/// The error of periodic coordinates under [`PeriodicPolicy::RejectPeriodic`].
fn periodic_coordinates(moving: bool, reference: bool) -> AnalysisError {
    let message = match (moving, reference) {
        (true, true) => {
            "Both structures have a periodic cell. Alignment does not support periodic coordinates."
        }
        (true, false) => {
            "The moving structure has a periodic cell. Alignment does not support periodic coordinates."
        }
        (false, true) => {
            "The reference structure has a periodic cell. Alignment does not support periodic coordinates."
        }
        (false, false) => "Alignment does not support periodic coordinates.",
    };
    AnalysisError::new(
        AnalysisErrorKind::PeriodicCoordinates { moving, reference },
        message,
    )
}

#[derive(Debug, Clone, Copy)]
pub(crate) enum NormalizedWeights<'a> {
    Uniform,
    Explicit { values: &'a [f64], maximum: f64 },
}

impl<'a> NormalizedWeights<'a> {
    pub(crate) fn new(
        weighting: Weighting<'a>,
        selected_atom_count: usize,
    ) -> Result<Self, AnalysisError> {
        match weighting {
            Weighting::Uniform => Ok(Self::Uniform),
            Weighting::Explicit(values) => {
                if values.len() != selected_atom_count {
                    return Err(AnalysisError::length_mismatch(LengthMismatch::new(
                        Countable::Weight,
                        selected_atom_count,
                        values.len(),
                    )));
                }
                let mut maximum = 0.0_f64;
                for (selection_index, weight) in values.iter().copied().enumerate() {
                    if !weight.is_finite() {
                        return Err(AnalysisError::new(
                            AnalysisErrorKind::NonFiniteWeight { selection_index },
                            format!("The alignment weight at selection index {selection_index} is not finite."),
                        ));
                    }
                    if weight <= 0.0 {
                        return Err(AnalysisError::new(
                            AnalysisErrorKind::NonPositiveWeight { selection_index },
                            format!("The alignment weight at selection index {selection_index} is not positive."),
                        ));
                    }
                    maximum = maximum.max(weight);
                }
                Ok(Self::Explicit { values, maximum })
            }
        }
    }

    pub(crate) fn at(self, selection_index: usize) -> f64 {
        match self {
            Self::Uniform => 1.0,
            Self::Explicit { values, maximum } => values[selection_index] / maximum,
        }
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct CompensatedSum {
    sum: f64,
    correction: f64,
}

impl CompensatedSum {
    fn add(&mut self, value: f64) {
        let next = self.sum + value;
        if self.sum.abs() >= value.abs() {
            self.correction += (self.sum - next) + value;
        } else {
            self.correction += (value - next) + self.sum;
        }
        self.sum = next;
    }

    fn value(self) -> f64 {
        self.sum + self.correction
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct CompensatedVector {
    values: [CompensatedSum; 3],
}

impl CompensatedVector {
    fn add(&mut self, value: Vector3) {
        for (sum, value) in self.values.iter_mut().zip(components(value)) {
            sum.add(value);
        }
    }

    fn value(self) -> Vector3 {
        let [x, y, z] = self.values.map(CompensatedSum::value);
        Vector3::new(x, y, z)
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct CompensatedMatrix {
    values: [[CompensatedSum; 3]; 3],
}

impl CompensatedMatrix {
    fn add_outer(&mut self, left: Vector3, right: Vector3, scale: f64) {
        for (row, left_value) in components(left).into_iter().enumerate() {
            for (column, right_value) in components(right).into_iter().enumerate() {
                self.values[row][column].add(scale * left_value * right_value);
            }
        }
    }

    fn value(self) -> Matrix {
        self.values.map(|row| row.map(CompensatedSum::value))
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct AlignmentMoments {
    weight_sum: CompensatedSum,
    moving_centroid: CompensatedVector,
    reference_centroid: CompensatedVector,
    moving_scatter: CompensatedMatrix,
    reference_scatter: CompensatedMatrix,
    cross_covariance: CompensatedMatrix,
}

impl AlignmentMoments {
    fn add(&mut self, moving: Vector3, reference: Vector3, weight: f64) {
        let old_weight_sum = self.weight_sum.value();
        self.weight_sum.add(weight);
        let weight_sum = self.weight_sum.value();
        let moving_centroid = self.moving_centroid.value();
        let reference_centroid = self.reference_centroid.value();
        let moving_delta = moving - moving_centroid;
        let reference_delta = reference - reference_centroid;
        let ratio = weight / weight_sum;
        self.moving_centroid.add(moving_delta * ratio);
        self.reference_centroid.add(reference_delta * ratio);

        let scatter_scale = weight * old_weight_sum / weight_sum;
        self.moving_scatter
            .add_outer(moving_delta, moving_delta, scatter_scale);
        self.reference_scatter
            .add_outer(reference_delta, reference_delta, scatter_scale);
        self.cross_covariance
            .add_outer(moving_delta, reference_delta, scatter_scale);
    }

    fn finish(self) -> Result<FinishedMoments, AnalysisError> {
        let result = FinishedMoments {
            weight_sum: self.weight_sum.value(),
            moving_centroid: self.moving_centroid.value(),
            reference_centroid: self.reference_centroid.value(),
            moving_scatter: self.moving_scatter.value(),
            reference_scatter: self.reference_scatter.value(),
            cross_covariance: self.cross_covariance.value(),
        };
        if !result.weight_sum.is_finite()
            || result.weight_sum <= 0.0
            || !result.moving_centroid.is_finite()
            || !result.reference_centroid.is_finite()
            || !matrix_is_finite(result.moving_scatter)
            || !matrix_is_finite(result.reference_scatter)
            || !matrix_is_finite(result.cross_covariance)
        {
            return Err(numerical_failure());
        }
        Ok(result)
    }
}

#[derive(Debug, Clone, Copy)]
struct FinishedMoments {
    weight_sum: f64,
    moving_centroid: Vector3,
    reference_centroid: Vector3,
    moving_scatter: Matrix,
    reference_scatter: Matrix,
    cross_covariance: Matrix,
}

type Matrix = [[f64; 3]; 3];
type DominantSingularBases = ([Vector3; 2], [Vector3; 2], [f64; 3]);

fn ensure_rank_two(scatter: Matrix, geometry: AlignmentGeometry) -> Result<(), AnalysisError> {
    if !matrix_is_finite(scatter) {
        return Err(numerical_failure());
    }
    // The scatter matrix is symmetric, so its rows are its columns.
    let eigenvalues = Matrix3::from_columns(
        matrix_column(scatter, 0),
        matrix_column(scatter, 1),
        matrix_column(scatter, 2),
    )
    .symmetric_eigen()
    .ok_or_else(numerical_failure)?
    .values();
    let largest = eigenvalues[0];
    let second = eigenvalues[1];
    if largest <= 0.0 || second <= largest * RANK_RELATIVE_TOLERANCE {
        return Err(degenerate_geometry(geometry));
    }
    Ok(())
}

fn proper_rotation(cross_covariance: Matrix) -> Result<Matrix3, AnalysisError> {
    let (left, right, singular_values) = dominant_singular_bases(cross_covariance)?;
    if singular_values[0] <= 0.0
        || singular_values[1] <= singular_values[0] * RANK_RELATIVE_TOLERANCE
    {
        return Err(degenerate_geometry(AlignmentGeometry::CrossCovariance));
    }

    let (left_first, left_second) = orthonormal_pair(left[0], left[1])?;
    let (right_first, right_second) = orthonormal_pair(right[0], right[1])?;
    let left_basis = Matrix3::from_columns(left_first, left_second, left_first.cross(left_second));
    let right_basis =
        Matrix3::from_columns(right_first, right_second, right_first.cross(right_second));
    Ok(right_basis.multiply(left_basis.transpose()))
}

/// Returns the two dominant left/right singular vectors and all singular
/// values. A fixed-size one-sided Jacobi SVD avoids squaring the covariance
/// condition number through normal equations.
fn dominant_singular_bases(
    cross_covariance: Matrix,
) -> Result<DominantSingularBases, AnalysisError> {
    if !matrix_is_finite(cross_covariance) {
        return Err(numerical_failure());
    }
    let mut work = cross_covariance;
    let mut right_vectors = identity_matrix();
    for _ in 0..JACOBI_MAX_SWEEPS {
        let mut changed = false;
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            let first = matrix_column(work, p);
            let second = matrix_column(work, q);
            let alpha = fused_dot(first, first);
            let beta = fused_dot(second, second);
            let coupling = fused_dot(first, second);
            if !alpha.is_finite() || !beta.is_finite() || !coupling.is_finite() {
                return Err(numerical_failure());
            }
            let comparison_scale = alpha.sqrt() * beta.sqrt();
            if coupling.abs() <= JACOBI_RELATIVE_TOLERANCE * comparison_scale {
                continue;
            }
            let scale = alpha.max(beta).max(coupling.abs());
            let zeta = ((beta / scale) - (alpha / scale)) / (2.0 * (coupling / scale));
            let tangent = if zeta >= 0.0 {
                1.0 / (zeta + (1.0 + zeta * zeta).sqrt())
            } else {
                -1.0 / (-zeta + (1.0 + zeta * zeta).sqrt())
            };
            let cosine = 1.0 / (1.0 + tangent * tangent).sqrt();
            let sine = tangent * cosine;
            rotate_matrix_columns(&mut work, p, q, cosine, sine);
            rotate_matrix_columns(&mut right_vectors, p, q, cosine, sine);
            changed = true;
        }
        if !changed {
            break;
        }
    }
    if !one_sided_svd_converged(work) {
        return Err(numerical_failure());
    }

    let mut order = [0_usize, 1, 2];
    order.sort_by(|left, right| {
        norm_squared(matrix_column(work, *right))
            .total_cmp(&norm_squared(matrix_column(work, *left)))
    });
    let singular_values = order.map(|column| norm_squared(matrix_column(work, column)).sqrt());
    if !singular_values.into_iter().all(f64::is_finite) {
        return Err(numerical_failure());
    }
    if singular_values[0] == 0.0 || singular_values[1] == 0.0 {
        return Err(degenerate_geometry(AlignmentGeometry::CrossCovariance));
    }
    let left = [
        matrix_column(work, order[0]) * (1.0 / singular_values[0]),
        matrix_column(work, order[1]) * (1.0 / singular_values[1]),
    ];
    let right = [
        matrix_column(right_vectors, order[0]),
        matrix_column(right_vectors, order[1]),
    ];
    Ok((left, right, singular_values))
}

fn one_sided_svd_converged(matrix: Matrix) -> bool {
    let mut order = [0_usize, 1, 2];
    order.sort_by(|left, right| {
        norm_squared(matrix_column(matrix, *right))
            .total_cmp(&norm_squared(matrix_column(matrix, *left)))
    });
    let first = matrix_column(matrix, order[0]);
    let second = matrix_column(matrix, order[1]);
    let scale = norm_squared(first).sqrt() * norm_squared(second).sqrt();
    fused_dot(first, second).abs() <= 8.0 * JACOBI_RELATIVE_TOLERANCE * scale
}

fn rotate_matrix_columns(matrix: &mut Matrix, p: usize, q: usize, cosine: f64, sine: f64) {
    for row in matrix {
        let first = row[p];
        let second = row[q];
        row[p] = cosine * first - sine * second;
        row[q] = sine * first + cosine * second;
    }
}

fn orthonormal_pair(first: Vector3, second: Vector3) -> Result<(Vector3, Vector3), AnalysisError> {
    let first = normalize(first).ok_or_else(numerical_failure)?;
    let second = second - first * fused_dot(first, second);
    let second = normalize(second).ok_or_else(numerical_failure)?;
    Ok((first, second))
}

fn normalize(value: Vector3) -> Option<Vector3> {
    let norm = norm_squared(value).sqrt();
    if !norm.is_finite() || norm == 0.0 {
        return None;
    }
    Some(value * (1.0 / norm))
}

fn matrix_column(matrix: Matrix, column: usize) -> Vector3 {
    Vector3::new(matrix[0][column], matrix[1][column], matrix[2][column])
}

const fn identity_matrix() -> Matrix {
    [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
}

const fn components(value: Vector3) -> [f64; 3] {
    [value.x, value.y, value.z]
}

/// The dot product with fused multiply-adds, which the singular value
/// decomposition keeps; [`Vector3::dot`] rounds each product.
fn fused_dot(left: Vector3, right: Vector3) -> f64 {
    left.x
        .mul_add(right.x, left.y.mul_add(right.y, left.z * right.z))
}

fn norm_squared(value: Vector3) -> f64 {
    fused_dot(value, value)
}

fn matrix_is_finite(matrix: Matrix) -> bool {
    matrix.into_iter().flatten().all(f64::is_finite)
}

#[cfg(test)]
mod tests;
