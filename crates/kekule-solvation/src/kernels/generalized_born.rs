//! The generalized Born energy with the P16 kernel of Lange and Herbert.
//!
//! ```text
//! E = p sum_i sum_j q_i q_j / f_ij,  f_ii = B_i
//! f_ij = r + a t^-16,  a = sqrt(B_i B_j),  t = 1 + zeta r / (16 a)
//! ```

use kekule_core::math::{Point3, Vector3};

use super::length;

/// The gradient buffers of [`energy`], added to.
pub(crate) struct Adjoints<'a> {
    /// `dE/dx` at fixed Born radii, kJ/(mol nm).
    pub(crate) gradient: &'a mut [Vector3],
    /// `dE/dB`, kJ/(mol nm).
    pub(crate) born: &'a mut [f64],
}

/// The energy in kJ/mol of the charges `q` (e) with the Born radii `born`
/// (nm), for `prefactor` `p` in kJ/mol nm e^-2.
///
/// The gradient at fixed Born radii and `dE/dB` go to `adjoints`;
/// [`chain`](super::born::chain) turns the latter into the rest of the
/// gradient. No two atoms may coincide.
pub(crate) fn energy(
    x: &[Point3],
    q: &[f64],
    born: &[f64],
    zeta: f64,
    prefactor: f64,
    mut adjoints: Option<Adjoints<'_>>,
) -> f64 {
    // Over unordered pairs, so self terms count half.
    let mut sum = 0.0;
    for i in 0..x.len() {
        if q[i] == 0.0 {
            continue;
        }
        let mut row = 0.5 * q[i] / born[i];
        let mut row_gradient = Vector3::zero();
        let mut row_born = -0.5 * q[i] / (born[i] * born[i]);
        for j in i + 1..x.len() {
            let d = x[i] - x[j];
            let r = length(d);
            let a = (born[i] * born[j]).sqrt();
            let t = 1.0 + zeta * r / (16.0 * a);
            let t2 = t * t;
            let t4 = t2 * t2;
            let t8 = t4 * t4;
            let inverse16 = 1.0 / (t8 * t8);
            let f = r + a * inverse16;
            row += q[j] / f;
            if let Some(adjoints) = &mut adjoints {
                let inverse17 = inverse16 / t;
                // d(q_j / f)/df.
                let c = -q[j] / (f * f);
                let g = d * (c * (1.0 - zeta * inverse17) / r);
                row_gradient += g;
                adjoints.gradient[j] -= g * (2.0 * prefactor * q[i]);
                // df/dB_i = h / B_i and df/dB_j = h / B_j.
                let h = 0.5 * (a * inverse16 + zeta * r * inverse17);
                row_born += c * h / born[i];
                adjoints.born[j] += 2.0 * prefactor * q[i] * c * h / born[j];
            }
        }
        sum += q[i] * row;
        if let Some(adjoints) = &mut adjoints {
            adjoints.gradient[i] += row_gradient * (2.0 * prefactor * q[i]);
            adjoints.born[i] += 2.0 * prefactor * q[i] * row_born;
        }
    }
    2.0 * prefactor * sum
}

#[cfg(test)]
mod tests;
