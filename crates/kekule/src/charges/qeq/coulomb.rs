//! The Coulomb integral of two ns Slater densities.

/// Beyond this many decay lengths of the more diffuse density, two densities
/// repel as point charges: the integral differs from `1/r` by less than one
/// part in 10¹² for any shell of the parameter table.
const POINT_CHARGES: f64 = 60.0;
/// The shortest distance the closed form is evaluated at, in bohr. The
/// integral is even in the distance, so the error below it is second order,
/// while the closed form loses digits to cancellation.
const SHORTEST: f64 = 1e-4;
/// One more than the largest factorial a pair of shells up to 7 needs.
const FACTORIALS: usize = 28;

const FACTORIAL: [f64; FACTORIALS] = {
    let mut table = [1.0; FACTORIALS];
    let mut n = 1;
    while n < FACTORIALS {
        table[n] = table[n - 1] * n as f64;
        n += 1;
    }
    table
};

/// The unit charge density of an ns Slater orbital,
/// `ρ(r) ∝ r^(2n-2) exp(-decay r)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct SlaterDensity {
    /// Twice the principal quantum number.
    order: usize,
    /// Twice the orbital exponent, in 1/bohr.
    decay: f64,
}

impl SlaterDensity {
    /// The density of shell `shell`, from 1 to 7, with orbital exponent
    /// `exponent` in 1/bohr.
    pub(super) fn new(shell: u8, exponent: f64) -> Self {
        debug_assert!((1..=7).contains(&shell) && exponent > 0.0);
        Self {
            order: 2 * usize::from(shell),
            decay: 2.0 * exponent,
        }
    }

    /// The Coulomb repulsion with `other` at `distance` bohr, in hartree.
    ///
    /// The potential of a density of order `M` and decay `b` is `1/s` less a
    /// polynomial times `exp(-b s) / s`. Averaged over the sphere of radius
    /// `r` about the first nucleus, it leaves one radial integral,
    ///
    /// `J = V(R) - 1/(2R) ∫ D(r)/r [Q(|R - r|) - Q(R + r)] dr`,
    ///
    /// where `V` is the first density's potential, `D` its radial density and
    /// `Q(s) = exp(-b s) Σ q_k s^k` with positive `q_k`. Each of the three
    /// pieces of the integral, `Q(R + r)`, `Q(r - R)` beyond `R` and
    /// `Q(R - r)` within it, sums positive terms only, so equal and nearly
    /// equal decays need no separate formula.
    pub(super) fn repulsion(self, other: Self, distance: f64) -> f64 {
        if self.decay.min(other.decay) * distance > POINT_CHARGES {
            return 1.0 / distance;
        }
        let r = distance.max(SHORTEST);
        let (n, a) = (self.order, self.decay);
        let (m, b) = (other.order, other.decay);
        let r_powers = powers(r);
        let c_powers = powers(1.0 / (a + b));
        let (mut outer, mut beyond, mut within) = (0.0, 0.0, 0.0);
        let mut b_power = 1.0 / b;
        for k in 0..m {
            let q = b_power / FACTORIAL[k] * ((m - k) * (m - k + 1)) as f64 / (2 * m) as f64;
            b_power *= b;
            let mut sum = 0.0;
            for j in 0..=k {
                sum += binomial(k, j) * r_powers[k - j] * FACTORIAL[n - 1 + j] * c_powers[n + j];
            }
            outer += q * sum;
            let mut sum = 0.0;
            for j in 0..n {
                sum += binomial(n - 1, j)
                    * r_powers[n - 1 - j]
                    * FACTORIAL[k + j]
                    * c_powers[k + j + 1];
            }
            beyond += q * sum;
            within += q * r_powers[n + k] * FACTORIAL[n - 1] * FACTORIAL[k] / FACTORIAL[n + k]
                * kummer(n, n + k + 1, (b - a) * r);
        }
        let (decay_a, decay_b) = ((-a * r).exp(), (-b * r).exp());
        let overlap = decay_a * beyond + decay_b * (within - outer);
        let normalization = a.powi(n as i32 + 1) / FACTORIAL[n];
        self.potential(r) - normalization * overlap / (2.0 * r)
    }

    /// The potential of the density at `distance` bohr, in hartree per e.
    fn potential(self, distance: f64) -> f64 {
        let x = self.decay * distance;
        let (mut term, mut sum) = (1.0, 0.0);
        for j in 0..self.order {
            sum += (1.0 - j as f64 / self.order as f64) * term;
            term *= x / (j + 1) as f64;
        }
        (1.0 - (-x).exp() * sum) / distance
    }
}

fn powers(base: f64) -> [f64; FACTORIALS] {
    let mut powers = [1.0; FACTORIALS];
    for index in 1..FACTORIALS {
        powers[index] = powers[index - 1] * base;
    }
    powers
}

fn binomial(n: usize, k: usize) -> f64 {
    FACTORIAL[n] / (FACTORIAL[k] * FACTORIAL[n - k])
}

/// Kummer's function `1F1(alpha; beta; x)` for `0 < alpha < beta`, summed
/// with positive terms only: a negative argument takes Kummer's
/// transformation.
fn kummer(alpha: usize, beta: usize, x: f64) -> f64 {
    if x < 0.0 {
        return x.exp() * kummer(beta - alpha, beta, -x);
    }
    let (mut term, mut sum, mut k) = (1.0, 1.0, 0.0);
    while term > f64::EPSILON * 0.1 * sum {
        term *= (alpha as f64 + k) / (beta as f64 + k) * x / (k + 1.0);
        sum += term;
        k += 1.0;
    }
    sum
}

#[cfg(test)]
mod tests;
