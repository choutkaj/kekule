//! A rigid fit that leaves out pairs beyond a cutoff and fits again.

use crate::structure::StructureView;
use crate::units::{Quantity, ANGSTROM, CANONICAL_LENGTH_UNIT};

use super::rigid::{kabsch_pairs, measure_pairs, MIN_FIT_ATOMS};
use super::{
    AlignmentError, AlignmentOptions, Coordinates, FitAtoms, NormalizedWeights, Pairs,
    RigidAlignment, Weighting,
};

/// Options of [`fit_pruned`]: the fit's options and the cutoff beyond which
/// pairs are left out.
#[derive(Debug, Clone, Copy)]
pub struct PruningOptions<'a> {
    fit: AlignmentOptions<'a>,
    /// The cutoff in [`CANONICAL_LENGTH_UNIT`].
    cutoff: f64,
}

impl Default for PruningOptions<'_> {
    /// Default fit options and a cutoff of 2 Å, ChimeraX `matchmaker`'s.
    fn default() -> Self {
        Self {
            fit: AlignmentOptions::default(),
            cutoff: Quantity::new(2.0, ANGSTROM)
                .value_in(CANONICAL_LENGTH_UNIT)
                .expect("a length converts to the canonical length unit"),
        }
    }
}

impl<'a> PruningOptions<'a> {
    /// The weights, in the order of all pairs, and the periodic policy of
    /// every fit and of the measurement over all pairs.
    pub const fn fit(&self) -> AlignmentOptions<'a> {
        self.fit
    }

    /// Sets [`Self::fit`].
    #[must_use]
    pub const fn with_fit(mut self, fit: AlignmentOptions<'a>) -> Self {
        self.fit = fit;
        self
    }

    /// The distance beyond which a fitted pair is left out; 2 Å by default.
    pub fn cutoff(&self) -> Quantity<f64> {
        Quantity::new(self.cutoff, CANONICAL_LENGTH_UNIT)
    }

    /// Sets [`Self::cutoff`].
    ///
    /// # Errors
    ///
    /// [`AlignmentError::InvalidPruningCutoff`] when `cutoff` is not a
    /// length, or not positive and finite.
    pub fn with_cutoff(mut self, cutoff: Quantity<f64>) -> Result<Self, AlignmentError> {
        let cutoff = cutoff
            .value_in(CANONICAL_LENGTH_UNIT)
            .map_err(|_| AlignmentError::InvalidPruningCutoff)?;
        if !(cutoff.is_finite() && cutoff > 0.0) {
            return Err(AlignmentError::InvalidPruningCutoff);
        }
        self.cutoff = cutoff;
        Ok(self)
    }
}

/// The result of [`fit_pruned`]: the fit over the kept pairs, which pairs it
/// kept, and the RMSD over all pairs under it.
#[derive(Debug, Clone, PartialEq)]
pub struct PrunedAlignment {
    alignment: RigidAlignment,
    kept: Vec<usize>,
    pair_count: usize,
    all_pairs_rmsd: Quantity<f64>,
}

impl PrunedAlignment {
    /// The final fit, over the kept pairs: its transform, and its RMSD and
    /// pair count over them.
    pub const fn alignment(&self) -> &RigidAlignment {
        &self.alignment
    }

    /// The positions of the kept pairs in pair order, ascending.
    pub fn kept_pairs(&self) -> &[usize] {
        &self.kept
    }

    /// The number of all pairs, kept or not.
    pub const fn pair_count(&self) -> usize {
        self.pair_count
    }

    /// The RMSD over all pairs under the final fit's transform, in
    /// [`CANONICAL_LENGTH_UNIT`].
    pub const fn all_pairs_rmsd(&self) -> Quantity<f64> {
        self.all_pairs_rmsd
    }
}

/// Fits `moving` onto `reference`, then leaves out the pairs that lie beyond
/// a cutoff and fits again, as ChimeraX's `matchmaker` does.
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
/// The result holds the last fit, the kept pairs, and the RMSD over all
/// pairs under the last fit's transform.
///
/// # Errors
///
/// Any error of [`fit`](super::fit), for all pairs or for the kept ones.
///
/// # Examples
///
/// ```
/// use kekule::alignment::{fit_pruned, AtomCorrespondence, PruningOptions};
/// use kekule::math::Point3;
/// use kekule::smiles;
/// use kekule::structure::{Positions, Structure};
/// use kekule::units::{Quantity, ANGSTROM};
///
/// let topology = smiles::to_topology("CCCCC")?;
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
///     Structure::new(topology.clone(), Positions::new(Quantity::new(points, ANGSTROM))?)
/// };
/// let (moving, reference) = (structure(points)?, structure(moved)?);
/// let pairs = AtomCorrespondence::from_same_layout(topology.clone(), topology.clone())?;
///
/// let pruned = fit_pruned(
///     moving.as_structure_view(),
///     reference.as_structure_view(),
///     &pairs,
///     PruningOptions::default(),
/// )?;
/// assert_eq!(pruned.kept_pairs(), [0, 1, 2, 3]);
/// assert!(pruned.alignment().rmsd().value_in(ANGSTROM)? < 1.0e-9);
/// assert!((pruned.all_pairs_rmsd().value_in(ANGSTROM)? - 5.0 / 5.0_f64.sqrt()).abs() < 1.0e-9);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn fit_pruned<'a>(
    moving: StructureView<'_>,
    reference: StructureView<'_>,
    atoms: impl Into<FitAtoms<'a>>,
    options: PruningOptions<'_>,
) -> Result<PrunedAlignment, AlignmentError> {
    let atoms = atoms.into();
    let sets = atoms.pair_sets(moving, reference)?;
    let pair_count = atoms.pair_count();
    let weights = NormalizedWeights::new(options.fit.weighting(), pair_count)?;
    let policy = options.fit.periodic_policy();
    let (moving, reference) = (Coordinates::from(moving), Coordinates::from(reference));

    // The first fit over all pairs, under the best permutation; ties keep the
    // earliest.
    let mut best: Option<(usize, RigidAlignment)> = None;
    for (index, pairs) in sets.iter().enumerate() {
        let alignment = kabsch_pairs(moving, reference, pairs, weights, policy)?;
        if best
            .as_ref()
            .is_none_or(|(_, best)| alignment.rmsd().value() < best.rmsd().value())
        {
            best = Some((index, alignment));
        }
    }
    let (set, mut alignment) = best.ok_or(AlignmentError::EmptySelection)?;
    let pairs = &sets[set];

    let mut kept: Vec<usize> = (0..pairs.len()).collect();
    loop {
        let transform = alignment.transform();
        // The kept pairs beyond the cutoff: distance and position in `kept`.
        let mut beyond: Vec<(f64, usize)> = kept
            .iter()
            .enumerate()
            .filter_map(|(position, &pair)| {
                let (moving_index, reference_index) = pairs[pair];
                let fitted = transform.transform_point(moving.points[moving_index.index()]);
                let distance = (fitted - reference.points[reference_index.index()]).norm();
                (distance > options.cutoff).then_some((distance, position))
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
        Some(alignment.transform()),
    )?;
    Ok(PrunedAlignment {
        alignment,
        kept,
        pair_count,
        all_pairs_rmsd: Quantity::new(all_pairs_rmsd, CANONICAL_LENGTH_UNIT),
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
