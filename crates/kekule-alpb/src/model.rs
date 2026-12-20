//! The evaluated model: dense parameters of every atom, and the sum of the
//! terms.

use std::f64::consts::PI;

use kekule::math::{Point3, Vector3};

use crate::kernels::born::{self, BornParameters, BornState};
use crate::kernels::generalized_born::{self, Adjoints};
use crate::kernels::lebedev::LebedevGrid;
use crate::kernels::shape::shape;
use crate::kernels::surface::{self, Spheres, SurfaceScratch};
use crate::parameters::{AtomValues, Globals};

/// The number of terms, whose indices follow.
pub(crate) const TERMS: usize = 5;
pub(crate) const GENERALIZED_BORN: usize = 0;
pub(crate) const SHAPE: usize = 1;
pub(crate) const SURFACE_TENSION: usize = 2;
pub(crate) const HYDROGEN_BOND: usize = 3;
pub(crate) const SHIFT: usize = 4;

/// The Coulomb constant `1/(4 pi eps_0)`, kJ/mol nm e^-2.
const COULOMB: f64 = 138.935_457_644_381_98;

/// The solvation model of one solute, in nm, kJ/mol and e.
#[derive(Debug, Clone)]
pub(crate) struct Model {
    charge: Vec<f64>,
    born: BornParameters,
    zeta: f64,
    /// Half the Coulomb constant times the dielectric factor, the factor of
    /// `sum_ij q_i q_j / f_ij`.
    born_prefactor: f64,
    /// The factor of the inverse electrostatic size.
    shape_prefactor: f64,
    /// Sphere radii, the probe included.
    sphere: Vec<f64>,
    smoothing: f64,
    grid: &'static LebedevGrid,
    /// Energy per area of the surface tension and of the hydrogen bonds,
    /// kJ/(mol nm^2).
    per_area: Vec<[f64; 2]>,
    shift: f64,
}

/// Where an evaluation writes its gradient, in kJ/(mol nm).
pub(crate) enum Gradients<'a> {
    /// Nowhere: only energies are computed.
    None,
    /// The sum of the terms, added to zeros.
    Total(&'a mut [Vector3]),
    /// One gradient per term, each added to zeros.
    Terms(&'a mut [Vec<Vector3>; TERMS]),
}

impl Gradients<'_> {
    fn of(&mut self, term: usize) -> Option<&mut [Vector3]> {
        match self {
            Self::None => None,
            Self::Total(total) => Some(total),
            Self::Terms(terms) => Some(&mut terms[term]),
        }
    }
}

/// Buffers that repeated evaluations reuse; results never depend on them.
#[derive(Debug, Default)]
pub(crate) struct Scratch {
    born: BornState,
    born_adjoint: Vec<f64>,
    surface: SurfaceScratch,
}

impl Model {
    /// The model of atoms with the charges `charge` and the values `atoms`.
    pub(crate) fn new(charge: Vec<f64>, atoms: &[AtomValues], globals: &Globals) -> Self {
        let reduced: Vec<f64> = atoms
            .iter()
            .map(|atom| atom.born_radius - globals.born_offset)
            .collect();
        let sphere: Vec<f64> = atoms
            .iter()
            .map(|atom| atom.surface_radius + globals.probe_radius)
            .collect();
        let per_area = atoms
            .iter()
            .zip(charge.iter().zip(&sphere))
            .map(|(atom, (q, radius))| {
                let hydrogen_bond = atom.hydrogen_bond * q * q / (4.0 * PI * radius * radius);
                [atom.surface_tension, hydrogen_bond]
            })
            .collect();
        let net_charge: f64 = charge.iter().sum();
        let shape_weight = globals.alpha / globals.dielectric;
        let born_prefactor =
            0.5 * COULOMB * (1.0 / globals.dielectric - 1.0) / (1.0 + shape_weight);
        Self {
            born: BornParameters {
                radius: atoms.iter().map(|atom| atom.born_radius).collect(),
                screening: atoms
                    .iter()
                    .zip(&reduced)
                    .map(|(atom, reduced)| atom.descreening * reduced)
                    .collect(),
                reduced,
                obc: globals.obc,
                scale: globals.born_scale,
            },
            zeta: globals.zeta,
            born_prefactor,
            shape_prefactor: born_prefactor * shape_weight * net_charge * net_charge,
            sphere,
            smoothing: globals.smoothing,
            grid: globals.grid,
            per_area,
            shift: globals.shift,
            charge,
        }
    }

    /// The energy of every term at the finite coordinates `x`, in kJ/mol. The
    /// energies are the same, bit for bit, whatever `gradients` asks for.
    ///
    /// # Errors
    ///
    /// The indices of the first two atoms that coincide.
    pub(crate) fn evaluate(
        &self,
        x: &[Point3],
        scratch: &mut Scratch,
        gradients: &mut Gradients<'_>,
    ) -> Result<[f64; TERMS], [usize; 2]> {
        let mut energies = [0.0; TERMS];
        energies[GENERALIZED_BORN] =
            self.generalized_born(x, scratch, gradients.of(GENERALIZED_BORN))?;
        energies[SHAPE] = shape(
            x,
            &self.born.radius,
            self.shape_prefactor,
            gradients.of(SHAPE),
        );
        [energies[SURFACE_TENSION], energies[HYDROGEN_BOND]] =
            self.surface_terms(x, &mut scratch.surface, gradients);
        energies[SHIFT] = self.shift;
        Ok(energies)
    }

    fn generalized_born(
        &self,
        x: &[Point3],
        scratch: &mut Scratch,
        gradient: Option<&mut [Vector3]>,
    ) -> Result<f64, [usize; 2]> {
        let Scratch {
            born, born_adjoint, ..
        } = scratch;
        born::radii(x, &self.born, gradient.is_some(), born)?;
        let Some(gradient) = gradient else {
            return Ok(generalized_born::energy(
                x,
                &self.charge,
                &born.radii,
                self.zeta,
                self.born_prefactor,
                None,
            ));
        };
        born_adjoint.clear();
        born_adjoint.resize(x.len(), 0.0);
        let energy = generalized_born::energy(
            x,
            &self.charge,
            &born.radii,
            self.zeta,
            self.born_prefactor,
            Some(Adjoints {
                gradient: &mut *gradient,
                born: &mut *born_adjoint,
            }),
        );
        born::chain(x, &self.born, born_adjoint, born, gradient);
        Ok(energy)
    }

    /// Surface tension and hydrogen bonds, from one pass over the surface.
    fn surface_terms(
        &self,
        x: &[Point3],
        scratch: &mut SurfaceScratch,
        gradients: &mut Gradients<'_>,
    ) -> [f64; 2] {
        let spheres = Spheres {
            radius: &self.sphere,
            smoothing: self.smoothing,
            grid: self.grid,
        };
        let mut energies = [0.0; 2];
        let mut add = |i: usize, area: f64| {
            for (energy, per_area) in energies.iter_mut().zip(self.per_area[i]) {
                *energy += per_area * area;
            }
        };
        match gradients {
            Gradients::None => {
                surface::areas::<false>(x, spheres, scratch, |i, area, _| add(i, area));
            }
            Gradients::Total(total) => {
                surface::areas::<true>(x, spheres, scratch, |i, area, slopes| {
                    add(i, area);
                    let [tension, hydrogen_bond] = self.per_area[i];
                    scatter(total, i, slopes, tension + hydrogen_bond);
                });
            }
            Gradients::Terms(terms) => {
                surface::areas::<true>(x, spheres, scratch, |i, area, slopes| {
                    add(i, area);
                    let [tension, hydrogen_bond] = self.per_area[i];
                    scatter(&mut terms[SURFACE_TENSION], i, slopes, tension);
                    scatter(&mut terms[HYDROGEN_BOND], i, slopes, hydrogen_bond);
                });
            }
        }
        energies
    }
}

/// Adds `factor` times the gradient of atom `i`'s area, given its slopes in
/// the positions of the other atoms.
fn scatter(gradient: &mut [Vector3], i: usize, slopes: &[(usize, Vector3)], factor: f64) {
    for &(j, slope) in slopes {
        let slope = slope * factor;
        gradient[j] += slope;
        gradient[i] -= slope;
    }
}

#[cfg(test)]
mod tests;
