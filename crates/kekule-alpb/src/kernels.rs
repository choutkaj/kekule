//! Energies and gradients of the model's terms over dense atoms, in nm,
//! kJ/mol and e.
//!
//! Every kernel computes the same energy, bit for bit, with and without its
//! gradient, and adds gradients to the buffers it is given.

pub(crate) mod born;
mod cells;
pub(crate) mod generalized_born;
pub(crate) mod lebedev;
pub(crate) mod shape;
pub(crate) mod surface;
mod switch;

/// Atoms closer than this, in nm, have no direction between them.
pub(crate) const SINGULAR_DISTANCE: f64 = 1e-12;

/// Refills `buffer` with `n` copies of `value`, keeping its capacity.
fn reset<T: Clone>(buffer: &mut Vec<T>, n: usize, value: T) {
    buffer.clear();
    buffer.resize(n, value);
}

#[cfg(test)]
pub(crate) mod test_support;
