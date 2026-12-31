//! The smooth solvent-accessible surface area of every atom.
//!
//! Atom `i` has a sphere of radius `P_i` (its surface radius plus the probe)
//! with the grid points `n_k` and weights `w_k`. With the
//! [switch](super::switch) `s` of half-width `w`,
//!
//! ```text
//! p_ik = x_i + P_i n_k
//! A_i  = 4 pi (P_i^2 + w^2/5) sum_k w_k prod_{j != i} s(|p_ik - x_j| - P_j)
//! ```
//!
//! The grid keeps its orientation, so areas change slightly when a molecule
//! rotates. A point with a factor of 0 contributes nothing, so the partners
//! of `i` are scanned in order of the fraction of its sphere they bury, and
//! most buried points end at the first.

use std::f64::consts::PI;

use kekule_core::math::{Point3, Vector3};

use super::cells::Cells;
use super::lebedev::LebedevGrid;
use super::length;
use super::switch::switch;

/// Partners tested at a time; one branch per block is faster than one each.
const LANES: usize = 4;

/// The spheres whose surface is measured.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Spheres<'a> {
    /// Sphere radii `P`, the probe included, in nm, each larger than
    /// `smoothing`.
    pub(crate) radius: &'a [f64],
    /// The half-width `w` of the switch, nm.
    pub(crate) smoothing: f64,
    /// The quadrature grid.
    pub(crate) grid: &'a LebedevGrid,
}

/// Buffers of [`areas`], reused across evaluations.
#[derive(Debug, Default)]
pub(crate) struct SurfaceScratch {
    cells: Cells,
    partners: Vec<Partner>,
    blocks: Vec<Block>,
    touching: Vec<(usize, f64)>,
    factors: Vec<Factor>,
    gradients: Vec<(usize, Vector3)>,
}

/// An atom `j` whose sphere can touch that of the current atom `i`.
#[derive(Debug, Clone, Copy)]
struct Partner {
    atom: usize,
    /// `x_j - x_i`, nm.
    position: Vector3,
    /// `P_j`, nm.
    radius: f64,
    /// The fraction of sphere `i` inside the zero branch of `j`; negative
    /// where there is none.
    buried: f64,
}

/// [`LANES`] consecutive partners, laid out for the test of one point.
#[derive(Debug, Clone, Copy)]
struct Block {
    x: [f64; LANES],
    y: [f64; LANES],
    z: [f64; LANES],
    /// `(P_j + w)^2`: at or beyond it the factor is 1.
    outer: [f64; LANES],
    /// `(P_j - w)^2`: at or within it the factor is 0.
    inner: [f64; LANES],
}

/// Unused lanes neither touch nor bury a point.
const EMPTY: Block = Block {
    x: [0.0; LANES],
    y: [0.0; LANES],
    z: [0.0; LANES],
    outer: [-1.0; LANES],
    inner: [-1.0; LANES],
};

/// A factor strictly between 0 and 1, or with a slope.
#[derive(Debug, Clone, Copy)]
struct Factor {
    /// The index of the partner.
    partner: usize,
    value: f64,
    /// `ds/du` times the unit vector from the partner to the point, 1/nm.
    slope: Vector3,
    /// The product of the factors before this one.
    before: f64,
}

/// Calls `visit(i, A_i, g)` for every atom in order, with `A_i` in nm^2 and,
/// with `GRADIENT`, `g` listing `(j, dA_i/dx_j)` in nm for every `j` that
/// touches `i`; `dA_i/dx_i` is minus their sum. No two atoms may coincide.
pub(crate) fn areas<const GRADIENT: bool>(
    x: &[Point3],
    spheres: Spheres<'_>,
    scratch: &mut SurfaceScratch,
    mut visit: impl FnMut(usize, f64, &[(usize, Vector3)]),
) {
    scratch.cells.bin(x, spheres.radius, spheres.smoothing);
    for i in 0..x.len() {
        let area = atom_area::<GRADIENT>(i, x, spheres, scratch);
        visit(i, area, &scratch.gradients);
    }
}

/// `A_i`, leaving its derivatives in `scratch.gradients`.
fn atom_area<const GRADIENT: bool>(
    i: usize,
    x: &[Point3],
    spheres: Spheres<'_>,
    scratch: &mut SurfaceScratch,
) -> f64 {
    let w = spheres.smoothing;
    let radius = spheres.radius[i];
    let SurfaceScratch {
        cells,
        partners,
        blocks,
        touching,
        factors,
        gradients,
    } = scratch;

    partners.clear();
    cells.partners(i, x, spheres.radius, w, |j| {
        let position = x[j] - x[i];
        let d = length(position);
        let inner = spheres.radius[j] - w;
        partners.push(Partner {
            atom: j,
            position,
            radius: spheres.radius[j],
            buried: (inner * inner - (d - radius) * (d - radius)) / (4.0 * d * radius),
        });
    });
    partners.sort_unstable_by(|a, b| b.buried.total_cmp(&a.buried).then(a.atom.cmp(&b.atom)));
    blocks.clear();
    blocks.extend(partners.chunks(LANES).map(|partners| {
        let mut block = EMPTY;
        for (lane, partner) in partners.iter().enumerate() {
            let Partner {
                position, radius, ..
            } = *partner;
            block.x[lane] = position.x;
            block.y[lane] = position.y;
            block.z[lane] = position.z;
            block.outer[lane] = (radius + w) * (radius + w);
            block.inner[lane] = (radius - w) * (radius - w);
        }
        block
    }));
    gradients.clear();
    if GRADIENT {
        gradients.extend(partners.iter().map(|p| (p.atom, Vector3::zero())));
    }

    let mut exposed = 0.0;
    'points: for (&n, &weight) in spheres.grid.points.iter().zip(&spheres.grid.weights) {
        let point = n * radius;
        touching.clear();
        for (b, block) in blocks.iter().enumerate() {
            let mut d2 = [0.0; LANES];
            for (lane, d2) in d2.iter_mut().enumerate() {
                let dx = point.x - block.x[lane];
                let dy = point.y - block.y[lane];
                let dz = point.z - block.z[lane];
                *d2 = dx * dx + dy * dy + dz * dz;
            }
            let mut buried = false;
            let mut touched = false;
            for (lane, &d2) in d2.iter().enumerate() {
                buried |= d2 <= block.inner[lane];
                touched |= d2 < block.outer[lane];
            }
            if buried {
                continue 'points;
            }
            if touched {
                for (lane, &d2) in d2.iter().enumerate() {
                    if d2 < block.outer[lane] {
                        touching.push((LANES * b + lane, d2));
                    }
                }
            }
        }
        factors.clear();
        let mut product = 1.0;
        for &(index, d2) in touching.iter() {
            let partner = &partners[index];
            let d = d2.sqrt();
            let (value, slope) = switch(d - partner.radius, w);
            if value == 0.0 {
                continue 'points;
            }
            if GRADIENT {
                factors.push(Factor {
                    partner: index,
                    value,
                    slope: (point - partner.position) * (slope / d),
                    before: product,
                });
            }
            product *= value;
        }
        exposed += weight * product;
        // The product of the other factors, without dividing by a tiny one.
        let mut after = 1.0;
        for factor in factors.iter().rev() {
            gradients[factor.partner].1 += factor.slope * (weight * factor.before * after);
            after *= factor.value;
        }
    }

    let scale = 4.0 * PI * (radius * radius + w * w / 5.0);
    for (_, gradient) in gradients.iter_mut() {
        // The distance to the partner shrinks as the partner follows it.
        *gradient = *gradient * -scale;
    }
    scale * exposed
}

#[cfg(test)]
mod tests;
