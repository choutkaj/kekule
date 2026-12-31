//! Colour refinement, the one kernel of canonical ranking, canonical
//! labeling and the automorphism searches.
//!
//! A colouring gives every vertex a dense rank. A round gives each vertex the
//! rank of a signature that starts with its own colour, so classes only
//! split, and refinement stops at the first round that splits none.

/// Dense ranks of `values` in their sorted order: equal values share a rank,
/// and ranks run from zero.
#[doc(hidden)]
pub fn dense_ranks<T: Ord>(values: &[T]) -> Vec<usize> {
    let mut ordered = values.iter().collect::<Vec<_>>();
    ordered.sort_unstable();
    ordered.dedup();
    values
        .iter()
        .map(|value| {
            ordered
                .binary_search(&value)
                .expect("every value is ranked")
        })
        .collect()
}

/// Refines `colors` until a round splits no class. `signatures` gives every
/// vertex's signature for the colours of a round, each starting with the
/// vertex's own colour, and stops refinement with its error.
pub(crate) fn refine<S: Ord, E>(
    colors: &mut Vec<usize>,
    mut signatures: impl FnMut(&[usize]) -> Result<Vec<S>, E>,
) -> Result<(), E> {
    loop {
        let refined = dense_ranks(&signatures(colors)?);
        if refined == *colors {
            return Ok(());
        }
        *colors = refined;
    }
}

/// [`refine`] for signatures that cannot fail.
#[doc(hidden)]
pub fn refine_infallibly<S: Ord>(
    colors: &mut Vec<usize>,
    mut signatures: impl FnMut(&[usize]) -> Vec<S>,
) {
    let refined: Result<(), std::convert::Infallible> =
        refine(colors, |colors| Ok(signatures(colors)));
    match refined {
        Ok(()) => {}
        Err(never) => match never {},
    }
}
