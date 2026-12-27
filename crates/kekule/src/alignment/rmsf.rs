//! Weighted per-atom RMS fluctuation: [`RmsfAccumulator`], [`RmsfResult`],
//! and [`StructureSet::rmsf`].

use crate::diagnostics::TopologyMismatch;
use crate::math::{Point3, Vector3};
use crate::structure::observation::{merged_total, next_total, observations, observe_each};
use crate::structure::{
    AsStructureView, GeometryStorage, MergeMismatch, ObservationError, StructureSet,
    StructureSetRead,
};
use crate::topology::{AtomSelection, InstanceAtomId, TopologyAtomIndex};
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};

/// The share `w / (W + w)` of a weight `w` added to a total `W`, and the
/// factor `W w / (W + w)` of its squared deviation from the previous mean,
/// written so that neither product overflows.
fn shares(previous: f64, weight: f64, total: f64) -> (f64, f64) {
    (weight / total, weight * (previous / total))
}

#[derive(Debug, Clone, Copy, Default)]
struct Moments {
    mean: Vector3,
    squared_deviations: f64,
}

impl Moments {
    /// These moments combined with those of other observations, of mean
    /// `mean` and squared deviations `squared_deviations`, where `share` and
    /// `spread` are the others' [`shares`]. This is Chan et al.'s pairwise
    /// update; for one observation, without squared deviations, it is West's
    /// weighted update.
    fn combine(self, mean: Vector3, squared_deviations: f64, share: f64, spread: f64) -> Self {
        let delta = mean - self.mean;
        Self {
            mean: self.mean + delta * share,
            squared_deviations: self.squared_deviations
                + squared_deviations
                + squared_increment(delta, spread),
        }
    }

    fn is_finite(&self) -> bool {
        self.mean.is_finite() && self.squared_deviations.is_finite()
    }
}

/// `|delta|² spread`, a nonnegative quantity, so that combining moments never
/// subtracts nearby values.
fn squared_increment(delta: Vector3, spread: f64) -> f64 {
    let squared = delta.x * delta.x + delta.y * delta.y + delta.z * delta.z;
    if squared.is_normal() {
        squared * spread
    } else if delta.x == 0.0 && delta.y == 0.0 && delta.z == 0.0 {
        0.0
    } else {
        // The square underflowed or overflowed; scale the length instead.
        let increment = delta.x.hypot(delta.y).hypot(delta.z) * spread.sqrt();
        increment * increment
    }
}

/// Replaces each slot's moments by `combine(slot, moments)`, for a total
/// weight of `total` once every coordinate observed is at most `extent` in
/// magnitude, or `None` when a new coordinate is not finite. Returns the first
/// slot whose result is not finite and changes nothing then.
///
/// Means stay within the extent, squared deviations from them are at most
/// 12 extent², and the squared deviations sum to at most 12 extent² times the
/// total weight, up to rounding. When that is far from overflowing, no result
/// can fail, so the moments are updated in place without pending copies.
fn update_moments(
    moments: &mut Vec<Moments>,
    scratch: &mut Vec<Moments>,
    extent: Option<f64>,
    total: f64,
    combine: impl Fn(usize, Moments) -> Moments,
) -> Result<(), usize> {
    match extent {
        Some(extent) if extent * extent * total <= f64::MAX / 48.0 => {
            for (slot, moments) in moments.iter_mut().enumerate() {
                *moments = combine(slot, *moments);
            }
        }
        _ => {
            scratch.resize(moments.len(), Moments::default());
            if let Some(slot) = combine_into(moments, scratch, combine) {
                return Err(slot);
            }
            std::mem::swap(moments, scratch);
        }
    }
    Ok(())
}

/// At least the magnitude of every coordinate of `atoms` and at least
/// `extent`, or `None` when a coordinate is not finite.
///
/// Coordinates within `extent` keep it, after one comparison per coordinate
/// that does not wait on the one before. Otherwise the new extent is twice
/// the largest magnitude, so that coordinates moving a little further keep it
/// too.
fn observed_extent(extent: f64, atoms: &[TopologyAtomIndex], positions: &[Point3]) -> Option<f64> {
    let within = atoms.iter().fold(true, |within, atom| {
        let p = positions[atom.index()];
        within & (p.x.abs() <= extent) & (p.y.abs() <= extent) & (p.z.abs() <= extent)
    });
    if within {
        return Some(extent);
    }
    let mut largest = extent;
    for atom in atoms {
        let p = positions[atom.index()];
        if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
            return None;
        }
        largest = largest.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
    }
    Some(2.0 * largest)
}

/// Writes `combine(slot, moments[slot])` to `pending[slot]` for every slot
/// and returns the first slot whose result is not finite.
fn combine_into(
    moments: &[Moments],
    pending: &mut [Moments],
    combine: impl Fn(usize, Moments) -> Moments,
) -> Option<usize> {
    for (slot, (previous, pending)) in moments.iter().zip(pending.iter_mut()).enumerate() {
        *pending = combine(slot, *previous);
        if !pending.is_finite() {
            return Some(slot);
        }
    }
    None
}

/// Online, weighted, per-atom RMS fluctuation about each atom's weighted mean
/// Cartesian position.
///
/// For observations `k` with weights `wₖ` and positions `xₖ` of an atom, the
/// weighted mean is `μ = Σ wₖ xₖ / W` and the RMSF is
/// `√(Σ wₖ |xₖ − μ|² / W)`, where `W = Σ wₖ`. Dividing by `W` treats the
/// weights as probabilities, without a small-sample correction; with equal
/// weights it is the population RMSF, division by the observation count. A
/// single observation yields zero.
///
/// The input selection is fixed and must be nonempty. Coordinates are used as
/// stored, ignoring cells. Align and perform any periodic preprocessing
/// explicitly before observation. Moments are updated with West's weighted
/// form of Welford's algorithm, so a large common translation does not cancel
/// the fluctuation.
///
/// State uses O(selected atoms) memory, independent of the observation count.
/// Each observation is transactional. Observation indices are diagnostic
/// labels; every successful call counts with its weight.
///
/// Accumulators over one selection [merge](Self::merge), so ranges of
/// observations can be observed in parallel into partial accumulators:
///
/// ```
/// use std::num::NonZeroUsize;
/// use std::sync::Mutex;
/// use kekule::parallel::{Executor, ScopedThreads};
/// use kekule::alignment::{RmsfAccumulator, RmsfResult};
/// use kekule::structure::StructureSet;
/// use kekule::topology::AtomSelection;
/// # fn reduce(trajectory: &StructureSet, atoms: &AtomSelection)
/// # -> Result<RmsfResult, Box<dyn std::error::Error>> {
/// // Four ranges of frames, whatever the thread count.
/// let (frames, ranges) = (trajectory.len(), 4);
/// let partials = (0..ranges).map(|_| Mutex::new(None)).collect::<Vec<_>>();
/// let executor = ScopedThreads::new(NonZeroUsize::new(2).unwrap());
/// executor.run(ranges, &|range| {
///     let partial = RmsfAccumulator::new(atoms).and_then(|mut rmsf| {
///         for index in range * frames / ranges..(range + 1) * frames / ranges {
///             rmsf.observe(index, &trajectory.get(index).unwrap(), 1.0)?;
///         }
///         Ok(rmsf)
///     });
///     *partials[range].lock().unwrap() = Some(partial);
/// });
/// // Merged in range order, the result depends on the split alone.
/// let mut rmsf = RmsfAccumulator::new(atoms)?;
/// for partial in partials {
///     rmsf.merge(&partial.into_inner().unwrap().unwrap()?)?;
/// }
/// # Ok(rmsf.finish()?)
/// # }
/// ```
///
/// Reweighting trajectory frames, for example by bias factors from enhanced
/// sampling, observes each frame with its weight:
///
/// ```
/// use kekule::alignment::{RmsfAccumulator, RmsfResult};
/// use kekule::structure::StructureSet;
/// use kekule::topology::AtomSelection;
/// # fn reduce(trajectory: &StructureSet, atoms: &AtomSelection, weights: &[f64])
/// # -> Result<RmsfResult, Box<dyn std::error::Error>> {
/// let mut rmsf = RmsfAccumulator::new(atoms)?;
/// for (index, (frame, weight)) in trajectory.iter().zip(weights).enumerate() {
///     rmsf.observe(index, &frame, *weight)?;
/// }
/// let result = rmsf.finish()?;
/// for (atom, fluctuation) in result.atoms() {
///     let residue = result.selection().topology().atom(atom).and_then(|atom| atom.residue());
///     // Atom identity, optional residue, and the unit-bearing value stay associated.
///     # let _ = (residue, fluctuation);
/// }
/// # Ok(result)
/// # }
/// ```
///
/// A streamed [`crate::traj::FrameBuffer`] is observed through
/// `buffer.as_structure_view()`.
#[derive(Debug, Clone)]
pub struct RmsfAccumulator {
    selection: AtomSelection,
    moments: Vec<Moments>,
    /// Pending moments of an update that might fail, allocated on first use.
    scratch: Vec<Moments>,
    /// At least the magnitude of every coordinate observed so far.
    extent: f64,
    total_weight: f64,
    observations: usize,
}

impl RmsfAccumulator {
    /// An empty accumulator over `selection`, which fixes the atoms and the
    /// topology layout of every observed structure.
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::EmptySelection`] when `selection` has no
    /// atom.
    pub fn new(selection: &AtomSelection) -> Result<Self, ObservationError> {
        let len = selection.indices().len();
        if len == 0 {
            return Err(ObservationError::EmptySelection);
        }
        Ok(Self {
            selection: selection.clone(),
            moments: vec![Moments::default(); len],
            scratch: Vec::new(),
            extent: 0.0,
            total_weight: 0.0,
            observations: 0,
        })
    }

    /// Observes one structure with a relative `weight`; failure preserves all
    /// accumulated statistics. `index` is the caller's label for the
    /// observation, used only in error diagnostics.
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::InvalidWeight`] when `weight` is not finite
    /// and positive, [`ObservationError::WeightOverflow`] when the total weight
    /// would leave the finite range, [`ObservationError::TopologyMismatch`]
    /// when the structure's topology is incompatible with the selection, and
    /// [`ObservationError::NumericalFailure`] when a moment leaves the finite
    /// range.
    pub fn observe(
        &mut self,
        index: usize,
        structure: &(impl AsStructureView + ?Sized),
        weight: f64,
    ) -> Result<(), ObservationError> {
        let structure = structure.as_structure_view();
        let total = next_total(index, self.total_weight, weight)?;
        self.selection
            .ensure_compatible(&structure.shared_topology())
            .map_err(|_| {
                ObservationError::TopologyMismatch(TopologyMismatch::Observation(index))
            })?;
        let positions = structure.positions().values();
        let positions = *positions.value();
        let atoms = self.selection.indices();
        let (share, spread) = shares(self.total_weight, weight, total);
        let first = self.observations == 0;
        let extent = observed_extent(self.extent, atoms, positions);
        let updated = update_moments(
            &mut self.moments,
            &mut self.scratch,
            extent,
            total,
            |slot, previous| {
                let p = positions[atoms[slot].index()];
                let p = Vector3::new(p.x, p.y, p.z);
                if first {
                    Moments {
                        mean: p,
                        squared_deviations: 0.0,
                    }
                } else {
                    previous.combine(p, 0.0, share, spread)
                }
            },
        );
        if let Err(slot) = updated {
            return Err(ObservationError::NumericalFailure {
                index,
                atom: self.atom_id(slot),
            });
        }
        self.extent = extent.unwrap_or(f64::INFINITY);
        self.total_weight = total;
        self.observations += 1;
        Ok(())
    }

    /// Merges the observations of `other`, an accumulator over the same
    /// selection, as if they were observed after this accumulator's own;
    /// failure changes nothing, and `other` is left as it was.
    ///
    /// The weighted moments merge with Chan et al.'s pairwise update. The
    /// result depends on the two accumulators alone, so observations split
    /// into ranges, observed into one accumulator each and merged in range
    /// order give the same result whichever threads observed them. It equals
    /// observing every structure in one accumulator up to rounding. Merging
    /// an accumulator without observations changes nothing.
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::MergeMismatch`] when `other` selects atoms
    /// of another topology layout ([`MergeMismatch::Topology`]) or other atoms
    /// ([`MergeMismatch::Selection`]),
    /// [`ObservationError::MergeWeightOverflow`] when the total weight would
    /// leave the finite range, and [`ObservationError::MergeNumericalFailure`]
    /// when a moment would.
    pub fn merge(&mut self, other: &Self) -> Result<(), ObservationError> {
        if !self
            .selection
            .topology()
            .shares_layout(other.selection.topology())
        {
            return Err(ObservationError::MergeMismatch(MergeMismatch::Topology));
        }
        if self.selection != other.selection {
            return Err(ObservationError::MergeMismatch(MergeMismatch::Selection));
        }
        let total = merged_total(self.total_weight, other.total_weight)?;
        if other.observations == 0 {
            return Ok(());
        }
        if self.observations == 0 {
            self.moments.copy_from_slice(&other.moments);
            self.extent = other.extent;
        } else {
            let (share, spread) = shares(self.total_weight, other.total_weight, total);
            let extent = self.extent.max(other.extent);
            let updated = update_moments(
                &mut self.moments,
                &mut self.scratch,
                Some(extent),
                total,
                |slot, previous| {
                    let theirs = other.moments[slot];
                    previous.combine(theirs.mean, theirs.squared_deviations, share, spread)
                },
            );
            if let Err(slot) = updated {
                return Err(ObservationError::MergeNumericalFailure {
                    atom: self.atom_id(slot),
                });
            }
            self.extent = extent;
        }
        self.total_weight = total;
        self.observations += other.observations;
        Ok(())
    }

    fn atom_id(&self, slot: usize) -> InstanceAtomId {
        self.selection
            .topology()
            .atom_id(self.selection.indices()[slot])
            .expect("validated selection")
    }

    /// The number of structures observed so far.
    pub fn observation_count(&self) -> usize {
        self.observations
    }

    /// The total weight observed so far.
    pub fn total_weight(&self) -> f64 {
        self.total_weight
    }

    /// Finishes with values in selection order, retaining source atom
    /// identity.
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::NoObservations`] when nothing was observed.
    pub fn finish(self) -> Result<RmsfResult, ObservationError> {
        if self.observations == 0 {
            return Err(ObservationError::NoObservations);
        }
        let values = self
            .moments
            .into_iter()
            .map(|m| (m.squared_deviations / self.total_weight).sqrt())
            .collect();
        Ok(RmsfResult {
            selection: self.selection,
            values: Quantity::new(values, CANONICAL_LENGTH_UNIT),
            total_weight: self.total_weight,
            observations: self.observations,
        })
    }
}

/// Per-atom weighted RMSF with its original topology-bound selection,
/// observation count, and total weight. Selecting one CA per residue gives CA
/// RMSF, not an implicit residue average.
#[derive(Debug, Clone)]
pub struct RmsfResult {
    selection: AtomSelection,
    values: Quantity<Vec<f64>>,
    total_weight: f64,
    observations: usize,
}

impl RmsfResult {
    /// The selection the values follow, bound to its topology.
    pub fn selection(&self) -> &AtomSelection {
        &self.selection
    }
    /// One RMSF per selected atom in selection order, in the canonical length
    /// unit (nm).
    pub fn values(&self) -> &Quantity<Vec<f64>> {
        &self.values
    }
    /// The number of structures reduced.
    pub fn observation_count(&self) -> usize {
        self.observations
    }
    /// The total weight of the structures reduced.
    pub fn total_weight(&self) -> f64 {
        self.total_weight
    }

    /// Resolves each value to its source atom. Residues can be obtained through
    /// `result.selection().topology().atom(atom).and_then(|atom| atom.residue())`.
    pub fn atoms(&self) -> impl ExactSizeIterator<Item = (InstanceAtomId, Quantity<f64>)> + '_ {
        self.selection.atom_ids().zip(
            self.values
                .value()
                .iter()
                .map(|value| Quantity::new(*value, CANONICAL_LENGTH_UNIT)),
        )
    }
}

impl<S: GeometryStorage> StructureSet<S>
where
    Self: StructureSetRead,
{
    /// Per-atom RMSF about each atom's mean stored position, as defined by
    /// [`RmsfAccumulator`]. With `log_weights`, one optional natural-log
    /// weight per geometry, each geometry that has one is observed with its
    /// probability among them and the others are left out; without, every
    /// geometry is observed with weight one. Align and perform periodic
    /// preprocessing beforehand.
    ///
    /// ```
    /// use kekule::math::Point3;
    /// use kekule::structure::{Geometry, Positions, StructureSet};
    /// use kekule::topology::AtomSelection;
    /// use kekule::units::{Quantity, NANOMETER};
    ///
    /// let topology = kekule::smiles::to_topology("CC")?;
    /// let mut set = StructureSet::new(topology.clone());
    /// // The first atom sits at x = 0 with weight 3 and at x = 1 with weight 1.
    /// for x in [0.0, 1.0] {
    ///     let points = [Point3::new(x, 0.0, 0.0), Point3::new(0.15, 0.0, 0.0)];
    ///     set.push(Geometry::new(Positions::new(Quantity::new(points, NANOMETER))?), None)?;
    /// }
    /// let log_weights = [Some(3.0_f64.ln()), Some(0.0)];
    ///
    /// // Weighted mean 0.25, weighted variance 0.75 × 0.25² + 0.25 × 0.75² = 0.1875.
    /// let fluctuation = set.rmsf(&AtomSelection::all(topology), Some(&log_weights))?;
    /// assert!((fluctuation.values().value()[0] - 0.1875_f64.sqrt()).abs() < 1e-12);
    /// assert_eq!(fluctuation.values().value()[1], 0.0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ObservationError::LogWeights`] when `log_weights` do not fit
    /// the set, [`ObservationError::Selection`] when `selection` is
    /// incompatible with the set's topology,
    /// [`ObservationError::NoObservations`] when no geometry is observed,
    /// [`ObservationError::Read`] when a geometry cannot be read, and the
    /// errors of [`RmsfAccumulator::new`] and [`RmsfAccumulator::observe`].
    pub fn rmsf(
        &self,
        selection: &AtomSelection,
        log_weights: Option<&[Option<f64>]>,
    ) -> Result<RmsfResult, ObservationError> {
        let observations = observations(self.len(), log_weights)?;
        selection
            .ensure_compatible(StructureSetRead::topology(self))
            .map_err(ObservationError::Selection)?;
        let mut accumulator = RmsfAccumulator::new(selection)?;
        observe_each(self, &observations, |index, structure, weight| {
            accumulator.observe(index, &structure, weight)
        })?;
        accumulator.finish()
    }
}
