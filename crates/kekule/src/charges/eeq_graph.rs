//! Graph-only electronegativity equilibration (EEQ-graph): the EEQ model of
//! Caldeweyher et al., J. Chem. Phys. 2019, 150, 154122, over the shortest
//! paths of the bond graph.

mod parameters;

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use super::{
    ChargeError, ChargeModel, ChargeModelName, ChargeOrigin, ChargeSystem, ComputedCharges,
    DefinitionCharges, EeqGraphError,
};
use crate::molecule::{AtomId, Molecule};
use crate::perception::valence::{
    perceive_valence, ValenceModel, ValenceOptions, ValenceValidation,
};
use crate::units::{Quantity, CANONICAL_CHARGE_UNIT};
use parameters::{parameters, Parameters};

/// Bohr per picometre, the unit of the tabulated covalent radii.
const BOHR_PER_PICOMETER: f64 = 1.0 / 52.917_721_090_3;

/// The charge model `kekule.eeq_graph`: electronegativity equilibration over
/// the bond graph, which needs no coordinates and covers hydrogen to
/// lawrencium.
///
/// The charges of a molecule minimize its energy
///
/// `E(q) = Σ (χ_i - κ_i √n_i) q_i + ½ Σ (η_i + √(2/π) / a_i) q_i² + Σ_{i<j} erf(γ_ij d_ij) / d_ij q_i q_j`
///
/// with `γ_ij = 1 / √(a_i² + a_j²)`, under the constraint that they sum to
/// the molecule's formal charge. An element's electronegativity `χ`,
/// coordination factor `κ`, hardness `η` and charge radius `a` are the
/// published ones of the EEQ model that the D4 dispersion correction uses
/// (Caldeweyher et al., J. Chem. Phys. 2019, 150, 154122). Nothing is fitted
/// here.
///
/// # Differences from the published model
///
/// EEQ reads coordinates. This model replaces what it reads from them:
///
/// - The distance `d_ij` is the length of the shortest path of bonds between
///   the atoms, where a bond is as long as the sum of its atoms' covalent
///   radii (Pyykkö and Atsumi 2009, metals decreased by 10 %).
/// - The coordination number `n_i` is the number of bonded neighbours.
///
/// The force field GFN-FF (Spicher and Grimme, Angew. Chem. Int. Ed. 2020,
/// 59, 15665) derives its topology charges in the same way, but with its own
/// parameters and corrections, which this model does not use. On 5,744
/// organic molecules and ions the charges differ from those of the published
/// model by 0.02 to 0.03 e (root mean square).
///
/// # Rules
///
/// - Every hydrogen must be an atom of the topology.
/// - Every bond counts alike, whatever its order, dative and zero-order bonds
///   included. Resonance forms, and which atom a formal charge is drawn on,
///   therefore do not matter. In a metal complex it does matter which bonds
///   are drawn.
/// - All conformers and stereoisomers of a molecule have the same charges.
///
/// # Limits
///
/// The charges resemble those of a population analysis more than charges
/// fitted to electrostatic potentials. Compared with AM1-BCC charges, sulfonyl
/// sulfur is much less positive, long perfluoroalkyl chains gather too much
/// negative charge, and the charge of an ion spreads too far from its group.
/// The lanthanides from cerium on share one electronegativity. No reference
/// was available for the charges of metal complexes.
///
/// Path lengths are not distances in space, so the energy of a crowded graph
/// can lack a minimum, as that of a large metal oxide cluster does. Such a
/// molecule fails with [`EeqGraphError::NoMinimum`]. Smaller clusters can come
/// near that and get charges without an error that are far too large, such as
/// 7.6 e on each zirconium of a Zr6O8 cluster with formate ligands. Check the
/// charges of metal oxide clusters before using them.
///
/// # Cost
///
/// Time grows with the cube and memory with the square of a definition's atom
/// count. In a release build, 1,400 atoms take less than a second and 5,000
/// about ten.
///
/// ```
/// use kekule::charges::{self, EeqGraph};
///
/// let topology = kekule::smiles::to_topology("Cl[Zn]Cl")?;
/// let charges = charges::assign(&EeqGraph, topology)?;
/// let [chlorine, zinc, other] = charges.charges().value() else {
///     unreachable!("zinc chloride has three atoms");
/// };
/// assert!((zinc - 0.5009).abs() < 1e-4);
/// assert!((chlorine - other).abs() < 1e-12);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`assign`](super::assign) fails with [`ChargeError::Model`] naming the
/// definition, with an [`EeqGraphError`] as the source.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct EeqGraph;

impl EeqGraph {
    const NAME: ChargeModelName = ChargeModelName::from_static("kekule.eeq_graph");
}

impl ChargeModel for EeqGraph {
    fn name(&self) -> ChargeModelName {
        Self::NAME
    }

    fn compute(&self, system: ChargeSystem<'_>) -> Result<ComputedCharges, ChargeError> {
        ComputedCharges::per_definition(system.topology(), |definition| {
            let charges = molecule_charges(definition.molecule())?;
            Ok::<_, EeqGraphError>(DefinitionCharges::new(
                Quantity::new(charges, CANONICAL_CHARGE_UNIT),
                ChargeOrigin::new(Self::NAME),
            ))
        })
    }
}

fn molecule_charges(molecule: &Molecule) -> Result<Vec<f64>, EeqGraphError> {
    let elements = element_parameters(molecule)?;
    let neighbours: Vec<Vec<usize>> = molecule
        .atom_ids()
        .map(|atom| {
            molecule
                .neighbors(atom)
                .expect("atom IDs come from this molecule")
                .map(AtomId::index)
                .collect()
        })
        .collect();
    let atoms: Vec<Atom> = elements
        .iter()
        .zip(&neighbours)
        .map(|(row, bonded)| Atom::new(row, bonded.len() as f64))
        .collect();
    let radii: Vec<u32> = elements.iter().map(|row| row.covalent_radius).collect();
    let total = molecule.formal_charge() as f64;
    let mut paths = Vec::new();
    equilibrate(&atoms, total, |i, distances| {
        path_lengths(&neighbours, &radii, i, &mut paths);
        for (distance, &length) in distances.iter_mut().zip(&paths) {
            *distance = length as f64 * BOHR_PER_PICOMETER;
        }
    })
    .ok_or(EeqGraphError::NoMinimum)
}

/// The parameters of every atom, in atom ID order, when all hydrogens are
/// atoms.
fn element_parameters(molecule: &Molecule) -> Result<Vec<Parameters>, EeqGraphError> {
    let implicit = atoms_with_implicit_hydrogens(molecule);
    if !implicit.is_empty() {
        return Err(EeqGraphError::ImplicitHydrogens {
            atoms: implicit.into_boxed_slice(),
        });
    }
    let mut missing = Vec::new();
    let mut rows = Vec::with_capacity(molecule.atom_count());
    for (atom, data) in molecule.atoms() {
        match parameters(data.element().atomic_number()) {
            Some(row) => rows.push(row),
            None => missing.push(atom),
        }
    }
    if missing.is_empty() {
        Ok(rows)
    } else {
        Err(EeqGraphError::Unparameterized {
            atoms: missing.into_boxed_slice(),
        })
    }
}

/// Counts that are not known yet are perceived on a copy, without rejecting
/// the valences the model has no opinion on, such as those of ClF3.
fn atoms_with_implicit_hydrogens(molecule: &Molecule) -> Vec<AtomId> {
    let with_hydrogens = |molecule: &Molecule| {
        molecule
            .atom_ids()
            .filter(|&atom| molecule.implicit_hydrogens(atom) != Some(0))
            .collect()
    };
    if molecule
        .atom_ids()
        .all(|atom| molecule.implicit_hydrogens(atom).is_some())
    {
        return with_hydrogens(molecule);
    }
    let mut copy = molecule.clone();
    perceive_valence(
        &mut copy,
        ValenceModel::RdkitLike,
        ValenceOptions::default().with_validation(ValenceValidation::Permissive),
    )
    .expect("permissive valence perception does not fail");
    with_hydrogens(&copy)
}

/// Replaces `lengths` with the lengths in pm of the shortest paths from atom
/// `source` to every atom, by Dijkstra's algorithm. Integers make them exact,
/// so that no charge depends on the order of the bonds.
fn path_lengths(neighbours: &[Vec<usize>], radii: &[u32], source: usize, lengths: &mut Vec<u64>) {
    lengths.clear();
    lengths.resize(neighbours.len(), u64::MAX);
    lengths[source] = 0;
    let mut queue = BinaryHeap::from([Reverse((0, source))]);
    while let Some(Reverse((length, atom))) = queue.pop() {
        if length > lengths[atom] {
            continue;
        }
        for &next in &neighbours[atom] {
            let longer = length + u64::from(radii[atom] + radii[next]);
            if longer < lengths[next] {
                lengths[next] = longer;
                queue.push(Reverse((longer, next)));
            }
        }
    }
}

/// An atom as the equations read it, in atomic units.
#[derive(Debug, Clone, Copy)]
struct Atom {
    /// The electronegativity at the atom's coordination number.
    electronegativity: f64,
    /// The second derivative of the atom's own energy.
    curvature: f64,
    charge_radius: f64,
}

impl Atom {
    fn new(row: &Parameters, coordination_number: f64) -> Self {
        Self {
            electronegativity: row.chi - row.coordination * coordination_number.sqrt(),
            curvature: row.hardness
                + (2.0 * std::f64::consts::FRAC_1_PI).sqrt() / row.charge_radius,
            charge_radius: row.charge_radius,
        }
    }
}

/// The charges in e that minimize the energy of `atoms` with the total charge
/// `total`, or `None` when it has no minimum. `distances` writes atom `i`'s
/// distances in bohr from the atoms before it.
///
/// The last atom's charge is eliminated by the constraint. The energy is
/// quadratic, so it has a minimum exactly where the Cholesky factorization of
/// the reduced Hessian exists, and one Newton step from any charges leads to
/// it. The step starts with all charge on the last atom.
fn equilibrate(
    atoms: &[Atom],
    total: f64,
    mut distances: impl FnMut(usize, &mut [f64]),
) -> Option<Vec<f64>> {
    let (end, others) = atoms.split_last().expect("molecules have atoms");
    let last = others.len();
    let mut hessian = Packed::zeros(last);
    let mut last_row = vec![0.0; last];
    let repel = |atom: &Atom, row: &mut [f64]| {
        for (value, other) in row.iter_mut().zip(atoms) {
            let radius = atom.charge_radius.hypot(other.charge_radius);
            *value = erf(*value / radius) / *value;
        }
    };
    distances(last, &mut last_row);
    repel(end, &mut last_row);
    for (i, atom) in others.iter().enumerate() {
        let row = hessian.row_mut(i);
        distances(i, &mut row[..i]);
        repel(atom, &mut row[..i]);
        row[i] = atom.curvature;
        for (value, end_value) in row.iter_mut().zip(&last_row) {
            *value += end.curvature - last_row[i] - end_value;
        }
    }
    let mut charges: Vec<f64> = others
        .iter()
        .zip(&last_row)
        .map(|(atom, repulsion)| {
            end.electronegativity - atom.electronegativity + total * (end.curvature - repulsion)
        })
        .collect();
    Cholesky::new(hessian)?.solve(&mut charges);
    charges.push(total - charges.iter().sum::<f64>());
    Some(charges)
}

/// The error function of `x`, which is not negative, to a relative error of
/// about 1e-14, by its series `2/√π e^(-x²) Σ 2^n x^(2n+1) / (2n+1)!!` of
/// positive terms.
fn erf(x: f64) -> f64 {
    // 1 - erf(6) is 2e-17.
    if x >= 6.0 {
        return 1.0;
    }
    let mut term = x;
    let mut sum = x;
    let mut odd = 1.0;
    while term > sum * 1e-17 {
        odd += 2.0;
        term *= 2.0 * x * x / odd;
        sum += term;
    }
    std::f64::consts::FRAC_2_SQRT_PI * (-x * x).exp() * sum
}

/// The lower triangle of a symmetric matrix, row by row with its diagonal.
#[derive(Debug, Clone)]
struct Packed {
    order: usize,
    values: Vec<f64>,
}

impl Packed {
    fn zeros(order: usize) -> Self {
        Self {
            order,
            values: vec![0.0; order * (order + 1) / 2],
        }
    }

    fn row(&self, i: usize) -> &[f64] {
        let start = i * (i + 1) / 2;
        &self.values[start..=start + i]
    }

    fn row_mut(&mut self, i: usize) -> &mut [f64] {
        let start = i * (i + 1) / 2;
        &mut self.values[start..=start + i]
    }
}

/// The lower factor `L` of a positive definite matrix `L Lᵀ`.
struct Cholesky(Packed);

impl Cholesky {
    /// Factors `matrix` in place, or returns `None` when it is not positive
    /// definite.
    fn new(mut matrix: Packed) -> Option<Self> {
        for i in 0..matrix.order {
            let (above, rest) = matrix.values.split_at_mut(i * (i + 1) / 2);
            let row = &mut rest[..=i];
            for j in 0..i {
                let start = j * (j + 1) / 2;
                let other = &above[start..=start + j];
                row[j] = (row[j] - dot(&row[..j], &other[..j])) / other[j];
            }
            let pivot = row[i] - dot(&row[..i], &row[..i]);
            if pivot.is_nan() || pivot <= 0.0 {
                return None;
            }
            row[i] = pivot.sqrt();
        }
        Some(Self(matrix))
    }

    /// Replaces the right-hand side `x` with the solution.
    fn solve(&self, x: &mut [f64]) {
        for i in 0..self.0.order {
            let row = self.0.row(i);
            x[i] = (x[i] - dot(&row[..i], &x[..i])) / row[i];
        }
        for i in (0..self.0.order).rev() {
            let row = self.0.row(i);
            x[i] /= row[i];
            let (before, rest) = x.split_at_mut(i);
            for (value, factor) in before.iter_mut().zip(row) {
                *value -= factor * rest[0];
            }
        }
    }
}

/// The dot product of vectors of one length, summed in eight lanes so that it
/// vectorizes.
fn dot(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    let (a_chunks, a_tail) = a.as_chunks::<8>();
    let (b_chunks, b_tail) = b.as_chunks::<8>();
    let mut lanes = [0.0; 8];
    for (x, y) in a_chunks.iter().zip(b_chunks) {
        for lane in 0..8 {
            lanes[lane] += x[lane] * y[lane];
        }
    }
    let tail: f64 = a_tail.iter().zip(b_tail).map(|(x, y)| x * y).sum();
    lanes.iter().sum::<f64>() + tail
}

#[cfg(test)]
mod tests;
