//! A rigid fit that leaves out pairs beyond a cutoff and fits again.

use crate::diagnostics::{AnalysisError, AnalysisErrorKind};
use kekule_core::structure::StructureView;
use kekule_core::units::Length;

use super::rigid::{best_coordinates_kabsch, kabsch_pairs, measure_pairs, MIN_FIT_ATOMS};
use super::{
    AlignmentOptions, Coordinates, FitAtoms, NormalizedWeights, Pairs, RigidAlignment, Weighting,
};

/// Options of [`fit_pruned`]: the fit's options and the cutoff beyond which
/// pairs are left out.
#[derive(Debug, Clone, Copy)]
pub struct PruningOptions<'a> {
    /// The weights, in the order of all pairs, and the periodic policy of
    /// every fit and of the measurement over all pairs.
    pub fit: AlignmentOptions<'a>,
    /// The distance beyond which a fitted pair is left out; 2 Å by default.
    /// It must be positive and finite.
    pub cutoff: Length,
}

impl Default for PruningOptions<'_> {
    /// Default fit options and a cutoff of 2 Å, ChimeraX `matchmaker`'s.
    fn default() -> Self {
        Self {
            fit: AlignmentOptions::default(),
            cutoff: Length::from_angstrom(2.0),
        }
    }
}

/// The result of [`fit_pruned`]: the fit over the kept pairs, which pairs it
/// kept, and the RMSD over all pairs under it.
#[derive(Debug, Clone, PartialEq)]
pub struct PrunedAlignment {
    /// The final fit over the kept pairs.
    pub alignment: RigidAlignment,
    /// The positions of the kept pairs in pair order, ascending.
    pub kept_pairs: Vec<usize>,
    /// Number of pairs, kept or not.
    pub pair_count: usize,
    /// The RMSD over all pairs under the final fit's transform.
    pub all_pairs_rmsd: Length,
}

/// Fits `moving` onto `reference`, then leaves out the pairs that lie beyond
/// a cutoff and fits again, as ChimeraX's `matchmaker` does.
///
/// Uses the default options; [`fit_pruned_with()`] takes others.
///
/// After each fit, if some kept pairs lie farther apart than
/// [`PruningOptions::cutoff`], it leaves out the farthest of them, at most a
/// tenth of the kept pairs but at least one, and fits the rest again. Of
/// pairs equally far apart, the later in pair order goes first. It stops when
/// no kept pair lies beyond the cutoff, or when leaving pairs out would keep
/// fewer than three. Each fit is the Kabsch fit of [`fit`](super::fit) over
/// the kept pairs, with their weights from [`PruningOptions::fit`]. A
/// symmetric selection is pruned under the permutation the first fit takes.
///
/// # Errors
///
/// [`AnalysisErrorKind::InvalidOption`] when [`PruningOptions::cutoff`]
/// is not positive and finite, and any error of [`fit`](super::fit), for all
/// pairs or for the kept ones.
///
/// # Examples
///
/// ```
/// use kekule::alignment::{fit_pruned, AtomCorrespondence};
/// use kekule::math::Point3;
/// use kekule::smiles;
/// use kekule::structure::{Positions, Structure};
///
/// let topology = smiles::read("CCCCC")?;
/// let points = [
///     Point3::new(0.0, 0.0, 0.0),
///     Point3::new(1.5, 0.0, 0.0),
///     Point3::new(1.5, 1.5, 0.0),
///     Point3::new(0.0, 1.5, 0.0),
///     Point3::new(0.7, 0.7, 1.2),
/// ];
/// // The last atom of the reference has moved 5 Å.
/// let mut moved = points;
/// moved[4].z += 5.0;
/// let structure = |points: [Point3; 5]| {
///     Structure::new(topology.clone(), Positions::from_angstrom(points)?)
/// };
/// let (moving, reference) = (structure(points)?, structure(moved)?);
/// let pairs = AtomCorrespondence::from_same_layout(topology.clone(), topology.clone())?;
///
/// let pruned = fit_pruned(
///     &moving,
///     &reference,
///     &pairs,
/// )?;
/// assert_eq!(pruned.kept_pairs, [0, 1, 2, 3]);
/// assert!(pruned.alignment.rmsd.as_angstrom() < 1.0e-9);
/// assert!((pruned.all_pairs_rmsd.as_angstrom() - 5.0 / 5.0_f64.sqrt()).abs() < 1.0e-9);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn fit_pruned<'m, 'r, 'a>(
    moving: impl Into<StructureView<'m>>,
    reference: impl Into<StructureView<'r>>,
    atoms: impl Into<FitAtoms<'a>>,
) -> Result<PrunedAlignment, AnalysisError> {
    let moving = moving.into();
    let reference = reference.into();
    fit_pruned_with(moving, reference, atoms, &Default::default())
}

/// [`fit_pruned()`] under `options`.
///
/// # Errors
///
/// As [`fit_pruned()`].
pub fn fit_pruned_with<'m, 'r, 'a>(
    moving: impl Into<StructureView<'m>>,
    reference: impl Into<StructureView<'r>>,
    atoms: impl Into<FitAtoms<'a>>,
    options: &PruningOptions<'_>,
) -> Result<PrunedAlignment, AnalysisError> {
    let moving = moving.into();
    let reference = reference.into();
    if !(options.cutoff.is_finite() && options.cutoff > Length::ZERO) {
        return Err(AnalysisError::new(
            AnalysisErrorKind::InvalidOption,
            "The pruning cutoff is not a positive length.",
        ));
    }
    let atoms = atoms.into();
    let sets = atoms.pair_sets(moving, reference)?;
    let pair_count = atoms.pair_count();
    let weights = NormalizedWeights::new(options.fit.weighting, pair_count)?;
    let policy = options.fit.periodic_policy;
    let (moving, reference) = (Coordinates::from(moving), Coordinates::from(reference));

    // The first fit over all pairs, under the best permutation.
    let (set, mut alignment) = best_coordinates_kabsch(moving, reference, &sets, weights, policy)?;
    let pairs = &sets[set];

    let mut kept: Vec<usize> = (0..pairs.len()).collect();
    loop {
        let transform = alignment.transform;
        // The kept pairs beyond the cutoff: distance and position in `kept`.
        let mut beyond: Vec<(f64, usize)> = kept
            .iter()
            .enumerate()
            .filter_map(|(position, &pair)| {
                let (moving_index, reference_index) = pairs[pair];
                let fitted = transform.transform_point(moving.points[moving_index.index()]);
                let distance = (fitted - reference.points[reference_index.index()]).norm();
                (distance > options.cutoff.as_nm()).then_some((distance, position))
            })
            .collect();
        if beyond.is_empty() {
            break;
        }
        let dropped = beyond.len().min((kept.len() / 10).max(1));
        if kept.len() - dropped < MIN_FIT_ATOMS {
            break;
        }
        beyond.sort_by(|left, right| right.0.total_cmp(&left.0).then(right.1.cmp(&left.1)));
        let mut leave = vec![false; kept.len()];
        for &(_, position) in &beyond[..dropped] {
            leave[position] = true;
        }
        let mut position = 0;
        kept.retain(|_| {
            position += 1;
            !leave[position - 1]
        });
        let kept_pairs: Pairs = kept.iter().map(|&pair| pairs[pair]).collect();
        let kept_weights = subset_weights(weights, &kept);
        let kept_weights = match &kept_weights {
            Some(values) => NormalizedWeights::new(Weighting::Explicit(values), values.len())?,
            None => NormalizedWeights::Uniform,
        };
        alignment = kabsch_pairs(moving, reference, &kept_pairs, kept_weights, policy)?;
    }

    let all_pairs_rmsd = measure_pairs(
        moving,
        reference,
        pairs,
        weights,
        policy,
        Some(alignment.transform),
    )?;
    Ok(PrunedAlignment {
        alignment,
        kept_pairs: kept,
        pair_count,
        all_pairs_rmsd: Length::from_nm(all_pairs_rmsd),
    })
}

/// The weights of the kept pairs, or `None` for uniform weights.
fn subset_weights(weights: NormalizedWeights<'_>, kept: &[usize]) -> Option<Vec<f64>> {
    match weights {
        NormalizedWeights::Uniform => None,
        NormalizedWeights::Explicit { .. } => {
            Some(kept.iter().map(|&pair| weights.at(pair)).collect())
        }
    }
}
