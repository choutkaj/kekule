//! Weighted observation of structures, shared by the accumulators of RMSF
//! ([`crate::alignment::RmsfAccumulator`]) and of contact and hydrogen-bond
//! occupancy ([`crate::interactions`]): their errors, [`ObservationError`]
//! and [`MergeMismatch`], and the per-geometry natural-log weights a
//! structure set's reductions take, with [`LogWeightError`].
//!
//! A reduction of a structure set takes `Option<&[Option<f64>]>`: one
//! optional natural-log weight per geometry. A geometry without one is left
//! out, and every log weight is finite. Without weights every geometry
//! counts once.

use std::fmt;

use crate::diagnostics::TopologyMismatch;
use crate::topology::{InstanceAtomId, SelectionError};
use crate::units::UnitError;

use super::{visit_geometry, StructureSetRead, StructureSetReadError, StructureView};

/// Invalid inputs of a weighted accumulator, or a failed observation.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ObservationError {
    /// The atom selection is invalid; see the source.
    Selection(SelectionError),
    /// A quantity could not be converted to the canonical unit; see the
    /// source.
    Unit(UnitError),
    /// The selection names no atom or pair.
    EmptySelection,
    /// The statistic was finished before any observation.
    NoObservations,
    /// The contact cutoff is not finite and nonnegative.
    InvalidCutoff,
    /// A contact pair names the same atom twice.
    SelfPair {
        /// The index of the pair in the input.
        pair: usize,
    },
    /// A contact pair repeats an earlier unordered pair.
    DuplicatePair {
        /// The index of the repeated pair in the input.
        pair: usize,
    },
    /// A contact group has no atom.
    EmptyGroup {
        /// The index of the group in the input.
        group: usize,
    },
    /// A pair names a group past the last.
    UnknownGroup {
        /// The index of the pair in the input.
        pair: usize,
    },
    /// A pair names two groups that share an atom.
    OverlappingGroups {
        /// The index of the pair in the input.
        pair: usize,
    },
    /// An observed structure does not share the accumulator's topology
    /// layout ([`TopologyMismatch::Observation`] with the caller's index of
    /// the observation).
    TopologyMismatch(TopologyMismatch),
    /// An observation weight is not finite and positive.
    InvalidWeight {
        /// The caller's index of the observation.
        index: usize,
    },
    /// The total observed weight left the finite numerical range.
    WeightOverflow {
        /// The caller's index of the observation.
        index: usize,
    },
    /// An accumulated value left the finite numerical range.
    NumericalFailure {
        /// The caller's index of the observation.
        index: usize,
        /// The atom whose value overflowed.
        atom: InstanceAtomId,
    },
    /// Two accumulators measure different things and cannot be merged.
    MergeMismatch(MergeMismatch),
    /// The merged total weight would leave the finite numerical range.
    MergeWeightOverflow,
    /// A merged value would leave the finite numerical range.
    MergeNumericalFailure {
        /// The atom whose value overflowed.
        atom: InstanceAtomId,
    },
    /// A geometry cannot be read; see the source.
    Read(StructureSetReadError),
    /// The log weights do not fit the set; see the cause.
    LogWeights(LogWeightError),
}

/// What differs between two accumulators that cannot be merged.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MergeMismatch {
    /// They observe structures of different topology layouts.
    Topology,
    /// They select different atoms.
    Selection,
    /// They measure different atom groups, or the same groups in another
    /// order.
    Groups,
    /// They measure different atom pairs, or the same pairs in another order.
    Pairs,
    /// They count contacts at different cutoffs.
    Cutoff,
}

impl fmt::Display for MergeMismatch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Topology => "topology layouts",
            Self::Selection => "atom selections",
            Self::Groups => "atom groups",
            Self::Pairs => "atom pairs",
            Self::Cutoff => "contact cutoffs",
        })
    }
}

impl fmt::Display for ObservationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Selection(_) => f.write_str("The selection is invalid."),
            Self::Unit(_) => f.write_str("A quantity has the wrong unit."),
            Self::EmptySelection => f.write_str("The selection names no atom or pair."),
            Self::NoObservations => f.write_str("The statistic has no observations."),
            Self::InvalidCutoff => f.write_str("The contact cutoff is negative or not finite."),
            Self::SelfPair { pair } => write!(f, "Contact pair {pair} names the same atom twice."),
            Self::DuplicatePair { pair } => {
                write!(f, "Contact pair {pair} repeats an earlier pair.")
            }
            Self::EmptyGroup { group } => write!(f, "Contact group {group} has no atom."),
            Self::UnknownGroup { pair } => {
                write!(f, "Contact pair {pair} names a group past the last.")
            }
            Self::OverlappingGroups { pair } => {
                write!(
                    f,
                    "Contact pair {pair} names two groups that share an atom."
                )
            }
            Self::TopologyMismatch(mismatch) => mismatch.fmt(f),
            Self::InvalidWeight { index } => write!(
                f,
                "The weight of observation {index} is not positive or not finite."
            ),
            Self::WeightOverflow { index } => {
                write!(f, "The total weight overflows at observation {index}.")
            }
            Self::NumericalFailure { index, atom } => write!(
                f,
                "The statistic of {atom} overflows at observation {index}."
            ),
            Self::MergeMismatch(mismatch) => {
                write!(f, "Cannot merge accumulators with different {mismatch}.")
            }
            Self::MergeWeightOverflow => f.write_str("The merged total weight overflows."),
            Self::MergeNumericalFailure { atom } => {
                write!(f, "The merged statistic of {atom} overflows.")
            }
            Self::Read(error) => fmt::Display::fmt(error, f),
            Self::LogWeights(error) => fmt::Display::fmt(error, f),
        }
    }
}

impl std::error::Error for ObservationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Selection(error) => Some(error),
            Self::Unit(error) => Some(error),
            Self::Read(error) => std::error::Error::source(error),
            Self::LogWeights(error) => Some(error),
            _ => None,
        }
    }
}

impl From<LogWeightError> for ObservationError {
    fn from(error: LogWeightError) -> Self {
        Self::LogWeights(error)
    }
}

/// The total weight after observing `weight`, which must be finite and
/// positive, with a total that stays finite.
pub(crate) fn next_total(index: usize, total: f64, weight: f64) -> Result<f64, ObservationError> {
    if !weight.is_finite() || weight <= 0.0 {
        return Err(ObservationError::InvalidWeight { index });
    }
    let next = total + weight;
    if !next.is_finite() {
        return Err(ObservationError::WeightOverflow { index });
    }
    Ok(next)
}

/// The total weight after merging a total of `other`, which must stay finite.
pub(crate) fn merged_total(total: f64, other: f64) -> Result<f64, ObservationError> {
    let next = total + other;
    if !next.is_finite() {
        return Err(ObservationError::MergeWeightOverflow);
    }
    Ok(next)
}

/// Per-geometry log weights that do not fit a structure set.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum LogWeightError {
    /// There is not one entry per geometry.
    CountMismatch {
        /// The number of geometries.
        geometries: usize,
        /// The number of log weights.
        log_weights: usize,
    },
    /// A log weight is not finite.
    NonFinite {
        /// The geometry's index.
        geometry: usize,
    },
}

impl fmt::Display for LogWeightError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::CountMismatch {
                geometries,
                log_weights,
            } => write!(
                f,
                "There are {}, but the structure set has {}.",
                crate::diagnostics::counted(*log_weights, "log weight", "log weights"),
                crate::diagnostics::counted(*geometries, "geometry", "geometries")
            ),
            Self::NonFinite { geometry } => {
                write!(f, "The log weight of geometry {geometry} is not finite.")
            }
        }
    }
}

impl std::error::Error for LogWeightError {}

/// Checks `log_weights` against a set of `len` geometries: one entry per
/// geometry, each finite or absent.
pub(crate) fn check_log_weights(
    len: usize,
    log_weights: &[Option<f64>],
) -> Result<(), LogWeightError> {
    if log_weights.len() != len {
        return Err(LogWeightError::CountMismatch {
            geometries: len,
            log_weights: log_weights.len(),
        });
    }
    match log_weights
        .iter()
        .position(|log_weight| log_weight.is_some_and(|value| !value.is_finite()))
    {
        Some(geometry) => Err(LogWeightError::NonFinite { geometry }),
        None => Ok(()),
    }
}

/// `ln Σ exp(x)` over finite values, shifted by their largest so that no
/// term overflows; negative infinity for none.
pub(crate) fn log_sum_exp(values: impl Iterator<Item = f64> + Clone) -> f64 {
    let maximum = values.clone().fold(f64::NEG_INFINITY, f64::max);
    if maximum == f64::NEG_INFINITY {
        return maximum;
    }
    maximum
        + values
            .map(|value| (value - maximum).exp())
            .sum::<f64>()
            .ln()
}

/// The geometries a reduction of a set of `len` geometries observes, in
/// order, each with its weight: every geometry with weight one without log
/// weights, or each geometry with a log weight with its probability among
/// them. A probability below the smallest positive `f64` contributes
/// nothing and is left out.
pub(crate) fn observations(
    len: usize,
    log_weights: Option<&[Option<f64>]>,
) -> Result<Vec<(usize, f64)>, LogWeightError> {
    let Some(log_weights) = log_weights else {
        return Ok((0..len).map(|geometry| (geometry, 1.0)).collect());
    };
    check_log_weights(len, log_weights)?;
    let weighted = log_weights
        .iter()
        .enumerate()
        .filter_map(|(geometry, log_weight)| log_weight.map(|value| (geometry, value)));
    // Shifted by the largest log weight, probabilities keep their digits
    // under a large common offset.
    let shift = weighted
        .clone()
        .map(|(_, value)| value)
        .fold(f64::NEG_INFINITY, f64::max);
    let total = log_sum_exp(weighted.clone().map(|(_, value)| value - shift));
    Ok(weighted
        .map(|(geometry, value)| (geometry, (value - shift - total).exp()))
        .filter(|(_, probability)| *probability > 0.0)
        .collect())
}

/// Reads `observations` of `reader` in order and observes each through
/// `observe` with its geometry index, its structure, and its weight: the one
/// reading loop behind every reduction of a set. A geometry the reader lends
/// is not read.
pub(crate) fn observe_each<E: From<ObservationError>>(
    reader: &dyn StructureSetRead,
    observations: &[(usize, f64)],
    mut observe: impl FnMut(usize, StructureView<'_>, f64) -> Result<(), E>,
) -> Result<(), E> {
    for &(index, weight) in observations {
        visit_geometry(
            reader,
            index,
            |error| ObservationError::Read(error).into(),
            |structure| observe(index, structure, weight),
        )?;
    }
    Ok(())
}
