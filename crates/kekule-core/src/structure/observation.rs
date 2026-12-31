//! Weighted observation of structures, shared by the accumulators of RMSF
//! ([`kekule_analysis::alignment::RmsfAccumulator`]) and of contact and hydrogen-bond
//! occupancy ([`kekule_analysis::interactions`]): what differs between accumulators
//! that cannot merge, [`MergeMismatch`], and the per-geometry natural-log
//! weights a structure set's reductions take. Their failures are
//! [`GeometryError`]s.
//!
//! A reduction of a structure set takes `Option<&[Option<f64>]>`: one
//! optional natural-log weight per geometry. A geometry without one is left
//! out, and every log weight is finite. Without weights every geometry
//! counts once.

use std::fmt;

use crate::diagnostics::GeometryError;

use super::{StructureSet, StructureView};

/// What differs between two accumulators that cannot be merged.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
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

/// The total weight after observing `weight`, which must be finite and
/// positive, with a total that stays finite.
#[doc(hidden)]
pub fn next_total(index: usize, total: f64, weight: f64) -> Result<f64, GeometryError> {
    if !weight.is_finite() || weight <= 0.0 {
        return Err(GeometryError::invalid_weight(index));
    }
    let next = total + weight;
    if !next.is_finite() {
        return Err(GeometryError::weight_overflow(index));
    }
    Ok(next)
}

/// The total weight after merging a total of `other`, which must stay finite.
#[doc(hidden)]
pub fn merged_total(total: f64, other: f64) -> Result<f64, GeometryError> {
    let next = total + other;
    if !next.is_finite() {
        return Err(GeometryError::merge_weight_overflow());
    }
    Ok(next)
}

/// Checks `log_weights` against a set of `len` geometries: one entry per
/// geometry, each finite or absent.
#[doc(hidden)]
pub fn check_log_weights(len: usize, log_weights: &[Option<f64>]) -> Result<(), GeometryError> {
    if log_weights.len() != len {
        return Err(GeometryError::log_weight_count(len, log_weights.len()));
    }
    match log_weights
        .iter()
        .position(|log_weight| log_weight.is_some_and(|value| !value.is_finite()))
    {
        Some(geometry) => Err(GeometryError::non_finite_log_weight(geometry)),
        None => Ok(()),
    }
}

/// `ln Σ exp(x)` over finite values, shifted by their largest so that no
/// term overflows; negative infinity for none.
#[doc(hidden)]
pub fn log_sum_exp(values: impl Iterator<Item = f64> + Clone) -> f64 {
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
#[doc(hidden)]
pub fn observations(
    len: usize,
    log_weights: Option<&[Option<f64>]>,
) -> Result<Vec<(usize, f64)>, GeometryError> {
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

/// Observes `observations` of `set` in order through `observe` with its
/// geometry index, its structure, and its weight: the one loop behind every
/// reduction of a set.
#[doc(hidden)]
pub fn observe_each<E>(
    set: &StructureSet,
    observations: &[(usize, f64)],
    mut observe: impl FnMut(usize, StructureView<'_>, f64) -> Result<(), E>,
) -> Result<(), E> {
    for &(index, weight) in observations {
        let structure = set
            .get(index)
            .expect("observations name geometries of the set");
        observe(index, structure, weight)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests;
