//! The generalized Born energy with the kernel of Still, Tempczyk, Hawley and
//! Hendrickson.
//!
//! ```text
//! E = p sum_i sum_j q_i q_j / f_ij,  f_ii = B_i
//! f_ij = sqrt(r^2 + a^2 e),  a^2 = B_i B_j,  e = exp(-r^2 / (4 a^2))
//! ```

use kekule_core::math::{Point3, Vector3};

use super::generalized_born::Adjoints;

/// The energy in kJ/mol of the charges `q` (e) with the Born radii `born`
/// (nm), for `prefactor` `p` in kJ/mol nm e^-2. The gradient at fixed Born
/// radii and `dE/dB` go to `adjoints`.
pub(crate) fn energy(
    x: &[Point3],
    q: &[f64],
    born: &[f64],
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
            let r2 = d.norm_squared();
            let a2 = born[i] * born[j];
            let e = (-r2 / (4.0 * a2)).exp();
            let f = (r2 + a2 * e).sqrt();
            row += q[j] / f;
            if let Some(adjoints) = &mut adjoints {
                // d(q_j / f)/df / f, since df/dx and df/dB have a factor 1/f.
                let c = -q[j] / (f * f * f);
                let g = d * (c * (1.0 - 0.25 * e));
                row_gradient += g;
                adjoints.gradient[j] -= g * (2.0 * prefactor * q[i]);
                // f df/dB_i = h / B_i and f df/dB_j = h / B_j.
                let h = 0.5 * e * (a2 + 0.25 * r2);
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
