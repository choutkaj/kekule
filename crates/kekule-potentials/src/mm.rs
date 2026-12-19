//! Functional-form kernels shared by classical molecular-mechanics backends.
//!
//! Kernels operate on dense coordinates in nm and parameters already converted
//! to canonical units (kJ/mol, nm, rad, e). They know nothing about force-field
//! rules; a backend lowers its parameters into these terms once at preparation.
//!
//! Every kernel follows the crate-level singular-geometry policy: gradients
//! are exact, uncapped derivatives, and coordinates are rejected only where a
//! requested quantity is undefined.

use kekule::math::{Point3, Vector3};

use crate::{SingularGeometry, TermKey};

/// Coulomb conversion factor, kJ mol^-1 nm e^-2, matching OpenMM.
pub(crate) const COULOMB: f64 = 138.935_457_644_381_98;
const MIN_DISTANCE_SQUARED: f64 = 1e-24;

pub(crate) const BONDS: usize = 0;
pub(crate) const ANGLES: usize = 1;
pub(crate) const PROPER_TORSIONS: usize = 2;
pub(crate) const IMPROPER_TORSIONS: usize = 3;
pub(crate) const VAN_DER_WAALS: usize = 4;
pub(crate) const ELECTROSTATICS: usize = 5;
pub(crate) const COMPONENTS: usize = 6;

/// A singular interaction, reported with dense atom indices.
#[derive(Debug)]
pub(crate) struct Singular {
    pub interaction: TermKey,
    pub atoms: Vec<usize>,
    pub kind: SingularGeometry,
}

fn singular(interaction: TermKey, atoms: &[usize], kind: SingularGeometry) -> Singular {
    Singular {
        interaction,
        atoms: atoms.to_vec(),
        kind,
    }
}

/// Requested gradient storage. A total gradient is accumulated into a
/// caller's buffer of zeros, such as a `Workspace`'s.
pub(crate) enum Gradients<'a> {
    None,
    Total(&'a mut [Vector3]),
    Components(Vec<Vec<Vector3>>),
}

impl Gradients<'_> {
    pub(crate) fn components(atoms: usize) -> Self {
        Self::Components(vec![vec![Vector3::zero(); atoms]; COMPONENTS])
    }

    fn enabled(&self) -> bool {
        !matches!(self, Self::None)
    }

    #[inline]
    fn add(&mut self, component: usize, atom: usize, vector: Vector3, scale: f64) {
        let target = match self {
            Self::None => return,
            Self::Total(gradient) => &mut gradient[atom],
            Self::Components(gradients) => &mut gradients[component][atom],
        };
        target.x += scale * vector.x;
        target.y += scale * vector.y;
        target.z += scale * vector.z;
    }
}

/// `k / 2 * (r - length)^2`.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct HarmonicBond {
    pub atoms: [usize; 2],
    pub k: f64,
    pub length: f64,
}

/// `k / 2 * (theta - angle)^2`.
#[cfg(feature = "openff")]
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct HarmonicAngle {
    pub atoms: [usize; 3],
    pub k: f64,
    pub angle: f64,
}

/// `k * (1 + cos(periodicity * phi - phase))`, with any divisor already applied to `k`.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct FourierTerm {
    pub k: f64,
    pub periodicity: f64,
    pub phase: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct PeriodicTorsion {
    pub atoms: [usize; 4],
    pub terms: Box<[FourierTerm]>,
}

pub(crate) fn bonds(
    terms: &[HarmonicBond],
    x: &[Point3],
    gradients: &mut Gradients<'_>,
) -> Result<f64, Singular> {
    let mut energy = 0.0;
    for term in terms {
        let [a, b] = term.atoms;
        let r = x[a] - x[b];
        let r2 = r.norm_squared();
        let distance = r2.sqrt();
        let stretch = distance - term.length;
        energy += 0.5 * term.k * stretch * stretch;
        if gradients.enabled() {
            if r2 < MIN_DISTANCE_SQUARED {
                return Err(singular(
                    TermKey::HARMONIC_BOND,
                    &term.atoms,
                    SingularGeometry::CoincidentAtoms,
                ));
            }
            let scale = term.k * stretch / distance;
            gradients.add(BONDS, a, r, scale);
            gradients.add(BONDS, b, r, -scale);
        }
    }
    Ok(energy)
}

#[cfg(feature = "openff")]
pub(crate) fn angles(
    terms: &[HarmonicAngle],
    x: &[Point3],
    gradients: &mut Gradients<'_>,
) -> Result<f64, Singular> {
    let mut energy = 0.0;
    for term in terms {
        let [a, b, c] = term.atoms;
        let u = x[a] - x[b];
        let v = x[c] - x[b];
        let r1 = u.norm_squared();
        let r2 = v.norm_squared();
        let normal = u.cross(v);
        let cosine = u.dot(v);
        // A zero arm has no direction. Arms so short that both the sine and
        // cosine terms underflow are indistinguishable from zero.
        if r1 == 0.0 || r2 == 0.0 || (normal == Vector3::zero() && cosine == 0.0) {
            return Err(singular(
                TermKey::HARMONIC_ANGLE,
                &term.atoms,
                SingularGeometry::DegenerateAngle,
            ));
        }
        let norm = normal.norm_squared().sqrt();
        // atan2 avoids acos cancellation near linearity. Neither the normal nor
        // the derivative is capped, so the gradient matches the energy exactly.
        let offset = norm.atan2(cosine) - term.angle;
        energy += 0.5 * term.k * offset * offset;
        if !gradients.enabled() {
            continue;
        }
        if norm == 0.0 {
            if offset.abs() > 1e-12 && term.k != 0.0 {
                return Err(singular(
                    TermKey::HARMONIC_ANGLE,
                    &term.atoms,
                    SingularGeometry::LinearAngle,
                ));
            }
            continue;
        }
        let normal = normal * (1.0 / norm);
        let da = u.cross(normal) * (term.k * offset / r1);
        let dc = normal.cross(v) * (term.k * offset / r2);
        gradients.add(ANGLES, a, da, 1.0);
        gradients.add(ANGLES, c, dc, 1.0);
        gradients.add(ANGLES, b, da, -1.0);
        gradients.add(ANGLES, b, dc, -1.0);
    }
    Ok(energy)
}

/// RDKit's UFF penalty against collapsing angles, in kJ/mol: its 1 kcal/mol.
#[cfg(feature = "uff")]
const ANGLE_PENALTY: f64 = 4.184;
/// The cosine above which RDKit adds [`ANGLE_PENALTY`] terms.
#[cfg(feature = "uff")]
const ANGLE_PENALTY_COSINE: f64 = 0.8660;

/// The functional form of a [`CosineAngle`].
#[cfg(feature = "uff")]
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum CosineAngleForm {
    /// `C0 + C1 cos(theta) + C2 cos(2 theta)`.
    General([f64; 3]),
    /// `1 + cos(theta)` for `n = 1`, `(1 - cos(n theta)) / n^2` for 2 to 4,
    /// plus the collapse penalty about `theta0`.
    Periodic { n: u8, theta0: f64 },
}

/// A UFF angle bend, `k` times its form.
#[cfg(feature = "uff")]
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct CosineAngle {
    pub atoms: [usize; 3],
    pub k: f64,
    pub form: CosineAngleForm,
}

#[cfg(feature = "uff")]
pub(crate) fn cosine_angles(
    terms: &[CosineAngle],
    x: &[Point3],
    gradients: &mut Gradients<'_>,
) -> Result<f64, Singular> {
    let mut energy = 0.0;
    for term in terms {
        let [a, b, c] = term.atoms;
        let u = x[a] - x[b];
        let v = x[c] - x[b];
        let (lu, lv) = (u.norm_squared().sqrt(), v.norm_squared().sqrt());
        if lu == 0.0 || lv == 0.0 || !(lu * lv).is_normal() {
            return Err(singular(
                TermKey::COSINE_ANGLE,
                &term.atoms,
                SingularGeometry::DegenerateAngle,
            ));
        }
        let (uh, vh) = (u * (1.0 / lu), v * (1.0 / lv));
        let cos = uh.dot(vh).clamp(-1.0, 1.0);
        let sin2 = 1.0 - cos * cos;
        // The energy in RDKit's arithmetic, and its derivative by cos(theta).
        let (form, mut derivative) = match term.form {
            CosineAngleForm::General([c0, c1, c2]) => {
                let cos2 = cos * cos - sin2;
                (
                    term.k * (c0 + c1 * cos + c2 * cos2),
                    term.k * (c1 + 4.0 * c2 * cos),
                )
            }
            CosineAngleForm::Periodic { n, .. } => {
                let (cos_n, d_cos_n) = match n {
                    1 => (-cos, -1.0),
                    2 => (cos * cos - sin2, 4.0 * cos),
                    3 => (cos * (cos * cos - 3.0 * sin2), 12.0 * cos * cos - 3.0),
                    _ => (
                        cos.powi(4) - 6.0 * cos * cos * sin2 + sin2 * sin2,
                        32.0 * cos.powi(3) - 16.0 * cos,
                    ),
                };
                let n2 = f64::from(n * n);
                (term.k * (1.0 - cos_n) / n2, -term.k * d_cos_n / n2)
            }
        };
        energy += form;
        if let CosineAngleForm::Periodic { theta0, .. } = term.form {
            if cos > ANGLE_PENALTY_COSINE {
                let penalty = ANGLE_PENALTY * (-20.0 * (cos.acos() - theta0 + 0.25)).exp();
                energy += penalty;
                if gradients.enabled() {
                    // d(theta)/d(cos) = -1 / sin(theta), undefined at zero.
                    if sin2 <= 0.0 {
                        return Err(singular(
                            TermKey::COSINE_ANGLE,
                            &term.atoms,
                            SingularGeometry::LinearAngle,
                        ));
                    }
                    derivative += 20.0 * penalty / sin2.sqrt();
                }
            }
        }
        if !gradients.enabled() {
            continue;
        }
        let da = (vh - uh * cos) * (derivative / lu);
        let dc = (uh - vh * cos) * (derivative / lv);
        gradients.add(ANGLES, a, da, 1.0);
        gradients.add(ANGLES, c, dc, 1.0);
        gradients.add(ANGLES, b, da, -1.0);
        gradients.add(ANGLES, b, dc, -1.0);
    }
    Ok(energy)
}

/// A UFF inversion: `k * (C0 + C1 cos(omega) + C2 cos(2 omega))`, where
/// `omega` is the angle between the bond from atom 1 to atom 3 and the plane
/// of atoms 0, 1 and 2.
#[cfg(feature = "uff")]
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Inversion {
    pub atoms: [usize; 4],
    pub k: f64,
    pub coefficients: [f64; 3],
}

#[cfg(feature = "uff")]
pub(crate) fn inversions(
    terms: &[Inversion],
    x: &[Point3],
    gradients: &mut Gradients<'_>,
) -> Result<f64, Singular> {
    let mut energy = 0.0;
    for term in terms {
        let [i, j, k, l] = term.atoms;
        let a = x[i] - x[j];
        let b = x[k] - x[j];
        let d = x[l] - x[j];
        let normal = a.cross(b);
        let (ln, ld) = (normal.norm_squared().sqrt(), d.norm_squared().sqrt());
        // Without a plane or an out-of-plane bond the angle is undefined.
        if ln < 1e-18 || ld < 1e-12 {
            return Err(singular(
                TermKey::INVERSION,
                &term.atoms,
                SingularGeometry::DegenerateOutOfPlane,
            ));
        }
        let (nh, dh) = (normal * (1.0 / ln), d * (1.0 / ld));
        // cos(Y) of the bond with the plane's normal; cos(omega) = sin(Y).
        let cos_y = nh.dot(dh).clamp(-1.0, 1.0);
        let sin_y = (1.0 - cos_y * cos_y).sqrt();
        let [c0, c1, c2] = term.coefficients;
        energy += term.k * (c0 + c1 * sin_y + c2 * (2.0 * sin_y * sin_y - 1.0));
        if !gradients.enabled() {
            continue;
        }
        // omega = +-90 degrees is a cone point: the energy has no gradient there.
        let d_sin = term.k * (c1 + 4.0 * c2 * sin_y);
        if sin_y == 0.0 {
            if d_sin != 0.0 {
                return Err(singular(
                    TermKey::INVERSION,
                    &term.atoms,
                    SingularGeometry::DegenerateOutOfPlane,
                ));
            }
            continue;
        }
        let derivative = -d_sin * cos_y / sin_y;
        let g = (dh - nh * cos_y) * (1.0 / ln);
        let gi = b.cross(g) * derivative;
        let gk = g.cross(a) * derivative;
        let gl = (nh - dh * cos_y) * (derivative / ld);
        gradients.add(IMPROPER_TORSIONS, i, gi, 1.0);
        gradients.add(IMPROPER_TORSIONS, k, gk, 1.0);
        gradients.add(IMPROPER_TORSIONS, l, gl, 1.0);
        gradients.add(IMPROPER_TORSIONS, j, gi, -1.0);
        gradients.add(IMPROPER_TORSIONS, j, gk, -1.0);
        gradients.add(IMPROPER_TORSIONS, j, gl, -1.0);
    }
    Ok(energy)
}

pub(crate) fn torsions(
    component: usize,
    interaction: &TermKey,
    terms: &[PeriodicTorsion],
    x: &[Point3],
    gradients: &mut Gradients<'_>,
) -> Result<f64, Singular> {
    let mut energy = 0.0;
    for term in terms {
        // Without amplitude the energy and its gradient vanish identically, so
        // the dihedral need not be defined; linear groups rely on this.
        if term.terms.iter().all(|t| t.k == 0.0) {
            continue;
        }
        let points = term.atoms.map(|atom| x[atom]);
        let Some(phi) = dihedral(points) else {
            return Err(singular(
                interaction.clone(),
                &term.atoms,
                SingularGeometry::DegenerateDihedral,
            ));
        };
        let mut derivative = 0.0;
        for t in term.terms.iter() {
            let argument = t.periodicity * phi - t.phase;
            energy += t.k * (1.0 + argument.cos());
            derivative -= t.k * t.periodicity * argument.sin();
        }
        if gradients.enabled() {
            for (atom, vector) in term.atoms.into_iter().zip(dihedral_gradient(points)) {
                gradients.add(component, atom, vector, derivative);
            }
        }
    }
    Ok(energy)
}

/// Signed IUPAC dihedral angle in `(-pi, pi]`, or `None` when undefined.
///
/// Not `kekule::structure::measure::dihedral`: that measurement normalizes
/// each bond first and fails on other quartets, so it can differ in the last
/// bits and in which geometries are singular; energies keep this kernel.
fn dihedral([a, b, c, d]: [Point3; 4]) -> Option<f64> {
    let axis = c - b;
    let norm = axis.norm_squared().sqrt();
    if norm < 1e-12 {
        return None;
    }
    let v = axis.cross(a - b);
    let w = axis.cross(d - c);
    let scale = (v.norm_squared() * w.norm_squared()).sqrt();
    if scale < 1e-18 * norm * norm {
        return None;
    }
    let cosine = (v.dot(w) / scale).clamp(-1.0, 1.0);
    let sine = (axis.dot(v.cross(w)) / (norm * scale)).clamp(-1.0, 1.0);
    Some(sine.atan2(cosine))
}

/// Cartesian derivative of [`dihedral`] for each of the four atoms.
fn dihedral_gradient([a, b, c, d]: [Point3; 4]) -> [Vector3; 4] {
    let left = a - b;
    let axis = c - b;
    let right = d - c;
    let axis_sq = axis.norm_squared();
    let axis_norm = axis_sq.sqrt();
    let n0 = left.cross(axis);
    let n3 = axis.cross(right);
    let g0 = n0 * (axis_norm / n0.norm_squared());
    let g3 = n3 * (axis_norm / n3.norm_squared());
    let alpha = left.dot(axis) / axis_sq;
    let beta = right.dot(axis) / axis_sq;
    let combine = |p: f64, q: f64| {
        Vector3::new(
            p * g0.x + q * g3.x,
            p * g0.y + q * g3.y,
            p * g0.z + q * g3.z,
        )
    };
    [
        g0,
        combine(alpha - 1.0, beta),
        combine(-alpha, -(beta + 1.0)),
        g3,
    ]
}

/// How a pair's Lennard-Jones sigma combines the two atoms' values; epsilon
/// always combines geometrically.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SigmaMixing {
    /// The arithmetic mean (Lorentz-Berthelot).
    #[cfg_attr(not(feature = "openff"), allow(dead_code))]
    Arithmetic,
    /// The geometric mean, as UFF combines its nonbonded distances.
    #[cfg_attr(not(feature = "uff"), allow(dead_code))]
    Geometric,
}

/// Lennard-Jones 12-6 plus Coulomb, over every atom pair without cutoff.
/// Listed exceptions scale individual pairs.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Nonbonded {
    pub mixing: SigmaMixing,
    /// Lennard-Jones pairs farther apart than this multiple of their sigma
    /// contribute nothing; `None` evaluates every pair.
    pub cutoff: Option<f64>,
    pub sigma: Vec<f64>,
    pub epsilon: Vec<f64>,
    pub charge: Vec<f64>,
    /// For each atom `i`, exceptions `(j, vdw scale, electrostatics scale)`
    /// with `j > i`, sorted by `j`.
    pub exceptions: Vec<Vec<(usize, f64, f64)>>,
}

impl Nonbonded {
    pub(crate) fn evaluate(
        &self,
        x: &[Point3],
        gradients: &mut Gradients<'_>,
    ) -> Result<(f64, f64), Singular> {
        let (mut vdw, mut electrostatics) = (0.0, 0.0);
        let n = x.len();
        for i in 0..n {
            let exceptions = &self.exceptions[i];
            let mut next = 0;
            for j in i + 1..n {
                let (vs, qs) = match exceptions.get(next) {
                    Some(&(atom, vs, qs)) if atom == j => {
                        next += 1;
                        (vs, qs)
                    }
                    _ => (1.0, 1.0),
                };
                let lj = vs != 0.0 && self.epsilon[i] != 0.0 && self.epsilon[j] != 0.0;
                let coulomb = qs != 0.0 && self.charge[i] != 0.0 && self.charge[j] != 0.0;
                if !lj && !coulomb {
                    continue;
                }
                let r = x[i] - x[j];
                let r2 = r.norm_squared();
                if r2 < MIN_DISTANCE_SQUARED {
                    return Err(singular(
                        TermKey::NONBONDED_PAIR,
                        &[i, j],
                        SingularGeometry::CoincidentAtoms,
                    ));
                }
                if lj {
                    let sigma = match self.mixing {
                        SigmaMixing::Arithmetic => (self.sigma[i] + self.sigma[j]) / 2.0,
                        SigmaMixing::Geometric => (self.sigma[i] * self.sigma[j]).sqrt(),
                    };
                    let s2 = sigma * sigma / r2;
                    if self.cutoff.is_some_and(|cutoff| s2 * cutoff * cutoff < 1.0) {
                        if !coulomb {
                            continue;
                        }
                    } else {
                        let epsilon = (self.epsilon[i] * self.epsilon[j]).sqrt();
                        let s6 = s2 * s2 * s2;
                        let s12 = s6 * s6;
                        vdw += vs * 4.0 * epsilon * (s12 - s6);
                        // (dE/dr) / r
                        let scale = vs * 24.0 * epsilon * (s6 - 2.0 * s12) / r2;
                        gradients.add(VAN_DER_WAALS, i, r, scale);
                        gradients.add(VAN_DER_WAALS, j, r, -scale);
                    }
                }
                if coulomb {
                    let energy = qs * COULOMB * self.charge[i] * self.charge[j] / r2.sqrt();
                    electrostatics += energy;
                    let scale = -energy / r2;
                    gradients.add(ELECTROSTATICS, i, r, scale);
                    gradients.add(ELECTROSTATICS, j, r, -scale);
                }
            }
        }
        Ok((vdw, electrostatics))
    }
}

#[cfg(test)]
mod tests;
