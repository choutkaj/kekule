//! The ALPB shape correction, from the inertia tensor of the solute's
//! spheres.
//!
//! ```text
//! V = sum_i R_i^3,  c = sum_i R_i^3 x_i / V,  v_i = x_i - c
//! I = sum_i R_i^3 [(|v_i|^2 + (2/5) R_i^2) 1 - v_i v_i^T]
//! A = sqrt(det(I)^(1/3) / ((2/5) V)),  E = C / A
//! ```
//!
//! `I` is positive definite, since every atom adds `(2/5) R_i^5 1`. Because
//! `sum_i R_i^3 v_i = 0`, the motion of the center drops out of the gradient,
//! which is, with the adjugate `adj I = det(I) I^-1`,
//!
//! ```text
//! dE/dx_k = -(E R_k^3 / (3 det I)) (tr(adj I) 1 - adj I) v_k
//! ```

use kekule_core::math::{Point3, Vector3};

/// The inertia tensor of spheres, and what the energy and gradient need of it.
struct Inertia {
    /// A reference point (atom 0) subtracted before summing, so that the sums
    /// do not depend on a translation.
    origin: Point3,
    /// The center `c`, relative to `origin`.
    center: Vector3,
    /// `V`, nm^3.
    volume: f64,
    /// The rows of the symmetric adjugate of `I`, nm^10.
    adjugate: [Vector3; 3],
    /// `det(I)`, nm^15.
    determinant: f64,
}

impl Inertia {
    /// `None` without atoms.
    fn new(x: &[Point3], radius: &[f64]) -> Option<Self> {
        let origin = *x.first()?;
        let mut volume = 0.0;
        let mut center = Vector3::zero();
        for (&xi, &r) in x.iter().zip(radius) {
            let w = r * r * r;
            volume += w;
            center += (xi - origin) * w;
        }
        let center = center / volume;
        let [mut xx, mut yy, mut zz, mut xy, mut xz, mut yz] = [0.0; 6];
        for (&xi, &r) in x.iter().zip(radius) {
            let w = r * r * r;
            let v = (xi - origin) - center;
            let sphere = 0.4 * r * r;
            xx += w * (v.y * v.y + v.z * v.z + sphere);
            yy += w * (v.x * v.x + v.z * v.z + sphere);
            zz += w * (v.x * v.x + v.y * v.y + sphere);
            xy -= w * v.x * v.y;
            xz -= w * v.x * v.z;
            yz -= w * v.y * v.z;
        }
        let a00 = yy * zz - yz * yz;
        let a11 = xx * zz - xz * xz;
        let a22 = xx * yy - xy * xy;
        let a01 = xz * yz - xy * zz;
        let a02 = xy * yz - xz * yy;
        let a12 = xy * xz - xx * yz;
        Some(Self {
            origin,
            center,
            volume,
            adjugate: [
                Vector3::new(a00, a01, a02),
                Vector3::new(a01, a11, a12),
                Vector3::new(a02, a12, a22),
            ],
            determinant: xx * a00 + xy * a01 + xz * a02,
        })
    }

    /// The electrostatic size `A`, nm.
    fn size(&self) -> f64 {
        (self.determinant.cbrt() / (0.4 * self.volume)).sqrt()
    }
}

/// `prefactor / A` in kJ/mol, with `prefactor` in kJ/mol nm, for atoms with
/// the intrinsic radii `radius` in nm. 0 without atoms.
pub(crate) fn shape(
    x: &[Point3],
    radius: &[f64],
    prefactor: f64,
    gradient: Option<&mut [Vector3]>,
) -> f64 {
    let Some(inertia) = Inertia::new(x, radius) else {
        return 0.0;
    };
    let energy = prefactor / inertia.size();
    if let Some(gradient) = gradient {
        let [a, b, c] = inertia.adjugate;
        let trace = a.x + b.y + c.z;
        let scale = -energy / (3.0 * inertia.determinant);
        for ((g, &xi), &r) in gradient.iter_mut().zip(x).zip(radius) {
            let v = (xi - inertia.origin) - inertia.center;
            let adj_v = Vector3::new(a.dot(v), b.dot(v), c.dot(v));
            *g += (v * trace - adj_v) * (scale * r * r * r);
        }
    }
    energy
}

#[cfg(test)]
mod tests;
