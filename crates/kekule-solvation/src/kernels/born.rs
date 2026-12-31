//! Born radii from pairwise descreening, and their chain rule.
//!
//! # Pair integral
//!
//! An atom with the reduced radius `a` is descreened by a sphere of radius
//! `S` at distance `r`. With `L = max(a, |r - S|)` and `U = r + S`, the
//! integral of Hawkins, Cramer and Truhlar in OpenMM's form is
//!
//! ```text
//! g = 1/L - 1/U + (r/4)(1/U^2 - 1/L^2) + ln(L/U)/(2r) + (S^2/(4r))(1/L^2 - 1/U^2)
//!     + [2 (1/a - 1/L)  if a < S - r]                  (a < r + S; else g = 0)
//! ```
//!
//! [`descreening`] evaluates its branches in identical forms that avoid
//! cancellation between nearly equal `1/L` and `1/U`:
//!
//! - *overlap*, `|r - S| <= a < r + S`, where `L = a` and `D = U - a`:
//!   `g = D/(aU) + D (U + a)(S - r)/(4 r a^2 U) + ln(1 - D/U)/(2r)`;
//! - *outside*, `a < r - S`, where `L = r - S`:
//!   `g = S/(r^2 - S^2) - artanh(S/r)/r`;
//! - *engulfed*, `a < S - r`, where `L = S - r`:
//!   `g = 2/a - S/(S^2 - r^2) - artanh(r/S)/r`, by its power series in `r/S`
//!   for `r/S < 0.1`.
//!
//! `dg/dL = dg/dU = 0` on every branch, the engulfed correction included, so
//!
//! ```text
//! dg/dr = -(1/4)(1 + S^2/r^2)(1/L^2 - 1/U^2) + ln(U/L)/(2 r^2)
//! ```
//!
//! and `g` is continuously differentiable across the branches.
//!
//! # Born radii
//!
//! With the intrinsic radius `R`, the reduced radius `a = R - o`,
//! `psi = (a/2) sum_j g` and `Phi = alpha psi - beta psi^2 + gamma psi^3`,
//! the radius of Onufriev, Bashford and Case is
//! `B = c / (1/a - tanh(Phi)/R)`. It never exceeds `c R a / o`.

use kekule_core::math::{Point3, Vector3};

use super::{length, reset, SINGULAR_DISTANCE};

/// The parameters of the Born radii, one entry per atom in each list.
#[derive(Debug, Clone)]
pub(crate) struct BornParameters {
    /// Intrinsic radii `R`, nm.
    pub(crate) radius: Vec<f64>,
    /// Reduced radii `a = R - o`, nm, with `0 < a < R`.
    pub(crate) reduced: Vec<f64>,
    /// Descreening radii `S`, the reduced radii times a factor, nm.
    pub(crate) screening: Vec<f64>,
    /// `[alpha, beta, gamma]`.
    pub(crate) obc: [f64; 3],
    /// The scale `c`.
    pub(crate) scale: f64,
}

/// The Born radii of one set of coordinates, and what [`chain`] reads.
#[derive(Debug, Default)]
pub(crate) struct BornState {
    /// Born radii `B`, nm.
    pub(crate) radii: Vec<f64>,
    /// `dB/dpsi`, nm.
    slope: Vec<f64>,
    /// `(dg/dr)/r` of every ordered pair, atom by atom, when they are kept.
    pairs: Vec<f64>,
    /// The `dE/dg` of every atom, in [`chain`].
    weight: Vec<f64>,
}

/// The most atoms whose `N x N` pair slopes are kept for [`chain`] (2 MiB at
/// the limit); beyond it, they are computed twice.
const KEPT_PAIR_ATOMS: usize = 512;

/// The largest `r/S` at which the engulfed branch uses its power series.
const SERIES_MAX: f64 = 0.1;

/// `(2k + 2)/(2k + 1)`: the series `g = 2/a - (1/S) sum_k c_k (r/S)^(2k)`.
const SERIES_VALUE: [f64; 11] = [
    2.0,
    4.0 / 3.0,
    6.0 / 5.0,
    8.0 / 7.0,
    10.0 / 9.0,
    12.0 / 11.0,
    14.0 / 13.0,
    16.0 / 15.0,
    18.0 / 17.0,
    20.0 / 19.0,
    22.0 / 21.0,
];

/// `2k (2k + 2)/(2k + 1)` from `k = 1`: the series of `(dg/dr)/r`.
const SERIES_SLOPE: [f64; 10] = [
    8.0 / 3.0,
    24.0 / 5.0,
    48.0 / 7.0,
    80.0 / 9.0,
    120.0 / 11.0,
    168.0 / 13.0,
    224.0 / 15.0,
    288.0 / 17.0,
    360.0 / 19.0,
    440.0 / 21.0,
];

fn horner(coefficients: &[f64], z: f64) -> f64 {
    coefficients.iter().rev().fold(0.0, |sum, &c| sum * z + c)
}

/// The pair integral `g` (1/nm) and, with `SLOPE`, `(dg/dr)/r` (1/nm^3),
/// which is finite as `r` goes to 0; else 0 in its place.
#[inline]
pub(crate) fn descreening<const SLOPE: bool>(r: f64, a: f64, s: f64) -> (f64, f64) {
    let u = r + s;
    if a >= u {
        return (0.0, 0.0);
    }
    if a < s - r {
        let t = r / s;
        if t < SERIES_MAX {
            let z = t * t;
            let g = 2.0 / a - horner(&SERIES_VALUE, z) / s;
            let slope = if SLOPE {
                -horner(&SERIES_SLOPE, z) / (s * s * s)
            } else {
                0.0
            };
            return (g, slope);
        }
        let p = (s - r) * (s + r);
        let log = (2.0 * r / (s - r)).ln_1p();
        let slope = if SLOPE {
            separated_slope(r, s, p, log)
        } else {
            0.0
        };
        return (2.0 / a - s / p - log / (2.0 * r), slope);
    }
    if a < r - s {
        let p = (r - s) * (r + s);
        let log = (2.0 * s / (r - s)).ln_1p();
        let slope = if SLOPE {
            separated_slope(r, s, p, log)
        } else {
            0.0
        };
        return (s / p - log / (2.0 * r), slope);
    }
    let d = u - a;
    // 1/L^2 - 1/U^2 and ln(L/U).
    let q = d * (u + a) / (a * a * u * u);
    let log = (-d / u).ln_1p();
    let g = d / (a * u) + q * (s - r) * u / (4.0 * r) + log / (2.0 * r);
    let slope = if SLOPE {
        -(0.5 * (r * r + s * s) * q + log) / (2.0 * r * r * r)
    } else {
        0.0
    };
    (g, slope)
}

/// `(dg/dr)/r` where `L U = p = |r^2 - S^2|` and `ln(U/L) = log`.
#[inline]
fn separated_slope(r: f64, s: f64, p: f64, log: f64) -> f64 {
    let r2 = r * r;
    -s * (r2 + s * s) / (r2 * p * p) + log / (2.0 * r2 * r)
}

/// The Born radius and its derivative in `psi`, both in nm.
fn radius(psi: f64, radius: f64, reduced: f64, obc: [f64; 3], scale: f64) -> (f64, f64) {
    let [alpha, beta, gamma] = obc;
    let phi = psi * (alpha - psi * (beta - gamma * psi));
    let dphi = alpha - psi * (2.0 * beta - 3.0 * gamma * psi);
    // 1 - tanh(phi), accurate where tanh saturates.
    let rest = 2.0 / (1.0 + (2.0 * phi).exp());
    let sech2 = rest * (2.0 - rest);
    // R a (1/a - tanh(phi)/R) = (R - a) + a (1 - tanh(phi)).
    let denominator = (radius - reduced) + reduced * rest;
    let b = scale * radius * reduced / denominator;
    // Once tanh has saturated, dphi may have overflowed.
    let slope = if sech2 == 0.0 {
        0.0
    } else {
        b * reduced * sech2 * dphi / denominator
    };
    (b, slope)
}

/// Computes the Born radii at `x` into `state`. With `keep_pairs`, the pair
/// slopes of a small solute are kept for a [`chain`] that follows.
///
/// # Errors
///
/// The indices of the first two atoms closer than [`SINGULAR_DISTANCE`].
pub(crate) fn radii(
    x: &[Point3],
    parameters: &BornParameters,
    keep_pairs: bool,
    state: &mut BornState,
) -> Result<(), [usize; 2]> {
    let n = x.len();
    let keep_pairs = keep_pairs && n <= KEPT_PAIR_ATOMS;
    state.radii.clear();
    state.slope.clear();
    state.pairs.clear();
    for i in 0..n {
        let a = parameters.reduced[i];
        let mut sum = 0.0;
        for j in 0..n {
            if j == i {
                if keep_pairs {
                    state.pairs.push(0.0);
                }
                continue;
            }
            let r = length(x[i] - x[j]);
            if r < SINGULAR_DISTANCE {
                return Err([i, j]);
            }
            let s = parameters.screening[j];
            if keep_pairs {
                let (g, slope) = descreening::<true>(r, a, s);
                sum += g;
                state.pairs.push(slope);
            } else {
                sum += descreening::<false>(r, a, s).0;
            }
        }
        let (b, slope) = radius(
            0.5 * a * sum,
            parameters.radius[i],
            a,
            parameters.obc,
            parameters.scale,
        );
        state.radii.push(b);
        state.slope.push(slope);
    }
    Ok(())
}

/// Adds `sum_i (dE/dB_i) (dB_i/dx)` to `gradient`, given `dE/dB` in
/// kJ/(mol nm) and the state that [`radii`] computed at `x`.
pub(crate) fn chain(
    x: &[Point3],
    parameters: &BornParameters,
    born_adjoint: &[f64],
    state: &mut BornState,
    gradient: &mut [Vector3],
) {
    let n = x.len();
    reset(&mut state.weight, n, 0.0);
    for (i, weight) in state.weight.iter_mut().enumerate() {
        *weight = born_adjoint[i] * state.slope[i] * 0.5 * parameters.reduced[i];
    }
    let weight = &state.weight;
    let kept = state.pairs.len() == n * n;
    for i in 0..n {
        let mut row = Vector3::zero();
        for j in i + 1..n {
            let d = x[i] - x[j];
            let (ij, ji) = if kept {
                (state.pairs[i * n + j], state.pairs[j * n + i])
            } else {
                let r = length(d);
                let slope = |a: usize, s: usize| {
                    descreening::<true>(r, parameters.reduced[a], parameters.screening[s]).1
                };
                (slope(i, j), slope(j, i))
            };
            let g = d * (weight[i] * ij + weight[j] * ji);
            row += g;
            gradient[j] -= g;
        }
        gradient[i] += row;
    }
}

#[cfg(test)]
mod tests;
