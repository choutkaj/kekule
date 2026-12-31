//! Independent work items: on rayon with the `parallel` feature, on the
//! calling thread without it.
//!
//! Every helper returns its results in item order, and a caller combines
//! them in that order, so no result depends on the feature, the thread
//! count, or the order in which items run. A range helper may split its
//! range differently for another thread count; its caller makes a range's
//! result the concatenation of its items' results, so the split cannot show.

use std::ops::Range;
use std::sync::atomic::{AtomicUsize, Ordering};

/// The threads independent work may spread over: rayon's current pool with
/// the `parallel` feature, one without it.
pub fn threads() -> usize {
    #[cfg(feature = "parallel")]
    {
        rayon::current_num_threads().max(1)
    }
    #[cfg(not(feature = "parallel"))]
    {
        1
    }
}

/// `work(index)` for every index of `0..count`, in index order.
pub fn map<R: Send>(count: usize, work: impl Fn(usize) -> R + Sync + Send) -> Vec<R> {
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        if count > 1 && threads() > 1 {
            return (0..count).into_par_iter().map(work).collect();
        }
    }
    (0..count).map(work).collect()
}

/// Splits `0..len` into at most [`threads`] contiguous ranges of at least
/// `min_chunk` items, runs `work` on each, and returns the results in range
/// order. Too little work for two ranges runs `work(0..len)` alone.
pub fn map_ranges<R: Send>(
    len: usize,
    min_chunk: usize,
    work: impl Fn(Range<usize>) -> R + Sync + Send,
) -> Vec<R> {
    let ranges = ranges(threads(), len, min_chunk);
    map(ranges.len(), |chunk| work(ranges[chunk].clone()))
}

/// [`map_ranges`] over `0..weights.len()`, with ranges of near-equal total
/// weight instead of near-equal length, and no least length.
pub fn map_weighted_ranges<R: Send>(
    weights: &[usize],
    work: impl Fn(Range<usize>) -> R + Sync + Send,
) -> Vec<R> {
    let ranges = weighted_ranges(threads(), weights);
    map(ranges.len(), |chunk| work(ranges[chunk].clone()))
}

/// At most `threads` near-equal contiguous ranges of `0..len`, each of at
/// least `min_chunk` items unless there is one.
fn ranges(threads: usize, len: usize, min_chunk: usize) -> Vec<Range<usize>> {
    let chunks = chunk_count(threads, len, min_chunk);
    (0..chunks)
        .map(|chunk| chunk * len / chunks..(chunk + 1) * len / chunks)
        .collect()
}

/// At most `threads` contiguous ranges of `0..weights.len()` of near-equal
/// total weight.
fn weighted_ranges(threads: usize, weights: &[usize]) -> Vec<Range<usize>> {
    let chunks = chunk_count(threads, weights.len(), 1);
    let mut ends = Vec::with_capacity(chunks + 1);
    ends.push(0);
    let total = weights.iter().sum::<usize>();
    let mut sum = 0;
    for (index, weight) in weights.iter().enumerate() {
        // Range `chunk` ends once the weight so far reaches its share.
        while ends.len() < chunks && sum * chunks >= total * ends.len() && sum > 0 {
            ends.push(index);
        }
        sum += weight;
    }
    ends.resize(chunks + 1, weights.len());
    ends.windows(2).map(|end| end[0]..end[1]).collect()
}

fn chunk_count(threads: usize, len: usize, min_chunk: usize) -> usize {
    threads.min(len / min_chunk.max(1)).max(1)
}

/// The earliest failed item of one stage, so items past it can stop: their
/// results cannot matter, because the stage reports the first failure in
/// item order.
#[derive(Debug)]
pub struct FirstFailure(AtomicUsize);

impl Default for FirstFailure {
    fn default() -> Self {
        Self::new()
    }
}

impl FirstFailure {
    /// A stage with no failure yet.
    pub const fn new() -> Self {
        Self(AtomicUsize::new(usize::MAX))
    }

    pub fn record(&self, index: usize) {
        self.0.fetch_min(index, Ordering::Relaxed);
    }

    /// Whether an item before `index` has failed.
    pub fn precedes(&self, index: usize) -> bool {
        self.0.load(Ordering::Relaxed) < index
    }
}

/// Why a work item stopped before its last index.
#[derive(Debug)]
pub enum Stop<E> {
    /// An index failed with this error.
    Error(E),
    /// An earlier work item's index failed, so this item's results cannot
    /// matter.
    Superseded,
}

impl<E> From<E> for Stop<E> {
    fn from(error: E) -> Self {
        Self::Error(error)
    }
}

impl<E> Stop<E> {
    /// The error of the first stopped work item in order. A superseded item
    /// always follows the failed one that superseded it.
    pub fn into_error(self) -> E {
        match self {
            Self::Error(error) => error,
            Self::Superseded => unreachable!("a failed work item precedes every superseded one"),
        }
    }
}

#[cfg(test)]
mod tests;
