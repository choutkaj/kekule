//! Charge equilibration (QEq) of Rappé and Goddard, J. Phys. Chem. 1991, 95,
//! 3358, with the parameters and conventions of cheq 0.5.1, the
//! implementation of Goddard's group (MIT; see qeq/LICENSE-CHEQ).

mod coulomb;
mod parameters;

use super::{
    ChargeError, ChargeModel, ChargeModelName, ChargeOrigin, ChargeSystem, ComputedCharges,
    QeqError,
};
use crate::molecule::{AtomId, Molecule};
use crate::perception::valence::{
    perceive_valence, ValenceModel, ValenceOptions, ValenceValidation,
};
use crate::structure::StructureView;
use crate::topology::{InstanceAtomId, InstanceView};
use crate::units::{Quantity, BOHR, CANONICAL_CHARGE_UNIT, CANONICAL_LENGTH_UNIT};
use coulomb::SlaterDensity;
use parameters::{parameters, Parameters};

/// The scale `λ` of the Slater exponents `λ (2n + 1) / (2 R)`.
const EXPONENT_SCALE: f64 = 0.5;
/// The exponent of neutral hydrogen, in 1/bohr: a charge `q` in e raises
/// hydrogen's idempotential by the factor `1 + q / HYDROGEN_EXPONENT`.
const HYDROGEN_EXPONENT: f64 = 1.0698;
/// Electronvolts per hartree.
const HARTREE: f64 = 27.211_386_245_988;
/// Bohr per ångström, the unit of the tabulated radii.
const BOHR_PER_ANGSTROM: f64 = 1.0 / 0.529_177_210_903;
/// A Newton step that changes no charge by more than this many e is the last
/// one. Convergence is quadratic, so the charges are then exact to rounding.
const CONVERGED: f64 = 1e-9;
/// The charges in e that hydrogens start from: near those of most molecules,
/// and, when the energy is not convex there, a charge no hydrogen exceeds.
/// The energy is the more convex the higher they are.
const HYDROGEN_STARTS: [f64; 2] = [0.15, 1.0];
/// The most Newton steps, and the most lengths tried for one step.
const MAX_STEPS: usize = 100;
const MAX_HALVINGS: i32 = 20;

/// The charge model `kekule.qeq`: the charge equilibration (QEq) of Rappé
/// and Goddard, which reads coordinates and covers hydrogen to lawrencium.
///
/// The charges of each molecule instance minimize its energy
///
/// `E(q) = Σ χ_i q_i + ½ Σ J_ii q_i² + Σ_{i<j} J_ij(r_ij) q_i q_j`
///
/// under the constraint that they sum to the instance's formal charge. `χ`
/// is an element's electronegativity, `J_ii` its idempotential, and `J_ij`
/// the Coulomb repulsion of two ns Slater densities, which tends to `1/r`.
/// It is the charge model the UFF paper pairs with that force field.
///
/// Assign it with [`assign_for_structure`](super::assign_for_structure). The
/// charges belong to the coordinates they were computed for, and nothing
/// updates them when atoms move. Origins carry no detail.
///
/// # Rules
///
/// - Parameters and conventions are those of cheq 0.5.1, the implementation
///   of Goddard's group. A Slater exponent is `½ (2n + 1) / (2 R)`, with the
///   principal quantum number `n` and the covalent radius `R`.
/// - The idempotential of hydrogen grows with its charge:
///   `J_HH (1 + q / 1.0698)` takes the place of `J_HH` in the equations
///   that equalize the atoms' chemical potentials. They are those of the
///   minimum of `E` with the term `J_HH q³ / (3 · 1.0698)` added for every
///   hydrogen.
/// - Every instance is equilibrated on its own, in vacuum: other instances
///   do not polarize it, and no charge moves between instances. Two ions
///   keep their formal charges however close they are.
/// - Only elements, coordinates and the total formal charge matter. Bonds,
///   and which atom a formal charge is drawn on, do not.
/// - Stored coordinates are read as they are and cells are ignored, so a
///   molecule split across a periodic boundary must be made whole first.
/// - Every hydrogen must be an atom of the topology.
/// - The two atoms of a diatomic molecule of one element, such as H2, share
///   its charge equally.
///
/// # Differences from the 1991 paper
///
/// The paper scales exponents by 0.4913 rather than 0.5, which lowers the
/// charges of its alkali halides by up to 0.02 e. For the hydrides the paper
/// lists, hydrogen's charges here are mostly 0.01 to 0.03 e less positive;
/// for silane they differ in sign (-0.05 e here, 0.13 e there), as they do in
/// cheq. The paper gives 16 elements; the others are cheq's.
///
/// # Molecules without equilibrium charges
///
/// Without hydrogens the energy has one minimum at every geometry. The
/// idempotential of hydrogen falls as it draws charge, so a molecule with
/// hydrogens can have none, and then fails with [`QeqError::NoEquilibrium`]:
/// an alkali hydride, a molecule whose hydrogens clash with other atoms, or
/// some large polyanions such as RNA, which have no counterions here.
///
/// # Cost
///
/// Time grows with the cube and memory with the square of an instance's atom
/// count, and linearly with the number of instances. An instance of 1,400
/// atoms takes about two seconds in a release build.
///
/// ```
/// use kekule::charges::{self, Qeq};
/// use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
/// use kekule::units::{Quantity, ANGSTROM};
///
/// let topology = smiles::to_topology("[H]F")?;
/// let points = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.917, 0.0, 0.0)];
/// let structure = Structure::new(topology, Positions::new(Quantity::new(points, ANGSTROM))?)?;
///
/// let charges = charges::assign_for_structure(&Qeq, structure.as_structure_view())?;
/// assert!((charges.charges().value()[0] - 0.4407).abs() < 1e-4);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// - [`ChargeError::GeometryRequired`] from [`assign`](super::assign), which
///   has no coordinates.
/// - [`ChargeError::Model`] with a [`QeqError`] as the source. It names the
///   definition when its atoms have implicit hydrogens or no parameters, and
///   none when an instance has no equilibrium charges.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Qeq;

impl Qeq {
    const NAME: ChargeModelName = ChargeModelName::from_static("kekule.qeq");
}

impl ChargeModel for Qeq {
    fn name(&self) -> ChargeModelName {
        Self::NAME
    }

    fn requires_geometry(&self) -> bool {
        true
    }

    fn compute(&self, system: ChargeSystem<'_>) -> Result<ComputedCharges, ChargeError> {
        let Some(structure) = system.structure() else {
            return Err(ChargeError::GeometryRequired(Self::NAME));
        };
        let topology = system.topology();
        let definitions = topology
            .definitions()
            .map(|definition| {
                element_parameters(definition.molecule()).map_err(|error| ChargeError::Model {
                    definition: Some(definition.id()),
                    source: std::sync::Arc::new(error),
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut charges = vec![0.0; topology.atom_count()];
        for instance in topology.instances() {
            let elements = &definitions[instance.definition_id().index()];
            let atoms = placed_atoms(structure, instance, elements);
            let total = instance.molecule().formal_charge() as f64;
            let equilibrium = equilibrate(&atoms, total).ok_or_else(|| {
                ChargeError::model(QeqError::NoEquilibrium {
                    instance: instance.id(),
                })
            })?;
            for (atom, charge) in instance.molecule().atom_ids().zip(equilibrium) {
                let index = topology
                    .atom_index(InstanceAtomId::new(instance.id(), atom))
                    .expect("instance atoms belong to the topology");
                charges[index.index()] = charge;
            }
        }
        Ok(ComputedCharges::new(
            Quantity::new(charges, CANONICAL_CHARGE_UNIT),
            vec![ChargeOrigin::new(Self::NAME); topology.instance_count()],
        ))
    }
}

/// The parameters of every atom of a definition, in atom ID order, when all
/// its hydrogens are atoms.
fn element_parameters(molecule: &Molecule) -> Result<Vec<Parameters>, QeqError> {
    let implicit = atoms_with_implicit_hydrogens(molecule);
    if !implicit.is_empty() {
        return Err(QeqError::ImplicitHydrogens {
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
        Err(QeqError::Unparameterized {
            atoms: missing.into_boxed_slice(),
        })
    }
}

/// Counts that are not known yet are perceived on a copy, without rejecting
/// the valences QEq has no opinion on, such as those of ClF3.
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

/// An atom as the equations read it.
#[derive(Debug, Clone, Copy)]
struct PlacedAtom {
    /// The electronegativity in eV/e.
    chi: f64,
    /// The idempotential of the neutral atom in eV/e².
    hardness: f64,
    density: SlaterDensity,
    hydrogen: bool,
    /// The position in bohr.
    position: [f64; 3],
}

fn placed_atoms(
    structure: StructureView<'_>,
    instance: InstanceView<'_>,
    elements: &[Parameters],
) -> Vec<PlacedAtom> {
    let bohr = CANONICAL_LENGTH_UNIT.scale() / BOHR.scale();
    instance
        .molecule()
        .atoms()
        .zip(elements)
        .map(|((atom, data), row)| {
            let point = structure
                .position(InstanceAtomId::new(instance.id(), atom))
                .expect("instance atoms have positions")
                .into_value();
            let exponent = EXPONENT_SCALE * f64::from(2 * row.shell + 1)
                / (2.0 * row.radius * BOHR_PER_ANGSTROM);
            PlacedAtom {
                chi: row.chi,
                hardness: row.hardness,
                density: SlaterDensity::new(row.shell, exponent),
                hydrogen: data.element().atomic_number() == 1,
                position: [point.x * bohr, point.y * bohr, point.z * bohr],
            }
        })
        .collect()
}

/// The charges in e at which `atoms`, with the total charge `total`, are in
/// equilibrium, or `None` when their energy has no minimum.
///
/// The last atom's charge is eliminated by the constraint, so that the
/// Cholesky factorization of the energy's Hessian exists exactly where the
/// constrained energy is convex. The Hessian is linear in the charges of the
/// hydrogens and reads no others, so it is positive definite on a convex set
/// of charges, where the energy has at most one minimum. Newton steps,
/// shortened to stay in that set, lead to it.
///
/// The tabulated idempotential of every element but hydrogen is at least the
/// self-repulsion of its Slater density, so without hydrogens the set is all
/// charges at every geometry, and one step is exact. The cubic term of a
/// hydrogen makes its energy unbounded below for a negative charge: an alkali
/// hydride has no minimum.
fn equilibrate(atoms: &[PlacedAtom], total: f64) -> Option<Vec<f64>> {
    if let [first, second] = atoms {
        // Equal by symmetry. At the bond length of H2 that is no minimum, as
        // two hydrogens' densities repel more than the idempotential says.
        if first.is_like(second) {
            return Some(vec![total / 2.0; 2]);
        }
    }
    let repulsion = repulsions(atoms);
    let (mut charges, mut factor) = HYDROGEN_STARTS.iter().find_map(|&hydrogen| {
        let charges = starting_charges(atoms, total, hydrogen);
        let factor = Cholesky::new(reduced_hessian(atoms, &repulsion, &charges))?;
        Some((charges, factor))
    })?;
    let mut gradient = reduced_gradient(atoms, &repulsion, &charges);
    for _ in 0..MAX_STEPS {
        let mut reduced_step: Vec<f64> = gradient.iter().map(|g| -g).collect();
        factor.solve(&mut reduced_step);
        let slope = dot(&gradient, &reduced_step);
        let mut step = reduced_step.clone();
        step.push(-reduced_step.iter().sum::<f64>());
        let moved = |scale: f64| -> Vec<f64> {
            charges
                .iter()
                .zip(&step)
                .map(|(charge, change)| charge + scale * change)
                .collect()
        };
        if step.iter().all(|change| change.abs() <= CONVERGED) {
            return Some(moved(1.0));
        }
        // Halve the step until it stays where the energy is convex and the
        // energy's slope along it has fallen.
        (charges, gradient, factor) = (0..MAX_HALVINGS).find_map(|halvings| {
            let trial = moved(0.5_f64.powi(halvings));
            let gradient = reduced_gradient(atoms, &repulsion, &trial);
            if dot(&gradient, &reduced_step).abs() >= slope.abs() {
                return None;
            }
            let factor = Cholesky::new(reduced_hessian(atoms, &repulsion, &trial))?;
            Some((trial, gradient, factor))
        })?;
    }
    None
}

/// `hydrogen` e on every hydrogen and an equal share of the rest on the other
/// atoms, or equal charges when all atoms are hydrogens.
fn starting_charges(atoms: &[PlacedAtom], total: f64, hydrogen: f64) -> Vec<f64> {
    let hydrogens = atoms.iter().filter(|atom| atom.hydrogen).count();
    let others = atoms.len() - hydrogens;
    if others == 0 {
        return vec![total / hydrogens as f64; hydrogens];
    }
    let other = (total - hydrogen * hydrogens as f64) / others as f64;
    atoms
        .iter()
        .map(|atom| if atom.hydrogen { hydrogen } else { other })
        .collect()
}

impl PlacedAtom {
    /// Whether the atoms differ in position only. Electronegativity alone
    /// does not tell: sodium and radium share one.
    fn is_like(&self, other: &Self) -> bool {
        self.chi == other.chi && self.hardness == other.hardness && self.density == other.density
    }

    /// The derivative of the atom's own energy at charge `q`, in eV/e.
    fn potential(&self, q: f64) -> f64 {
        let scale = if self.hydrogen {
            1.0 + q / HYDROGEN_EXPONENT
        } else {
            1.0
        };
        self.chi + self.hardness * scale * q
    }

    /// The second derivative of the atom's own energy at charge `q`, in
    /// eV/e².
    fn curvature(&self, q: f64) -> f64 {
        let scale = if self.hydrogen {
            1.0 + 2.0 * q / HYDROGEN_EXPONENT
        } else {
            1.0
        };
        self.hardness * scale
    }
}

/// The repulsions of every pair of atoms in eV/e², as a packed strict lower
/// triangle with zeros on its diagonal.
fn repulsions(atoms: &[PlacedAtom]) -> Packed {
    let mut matrix = Packed::zeros(atoms.len());
    for (i, atom) in atoms.iter().enumerate() {
        for (value, other) in matrix.row_mut(i).iter_mut().zip(&atoms[..i]) {
            let [x, y, z] = std::array::from_fn(|axis| atom.position[axis] - other.position[axis]);
            let distance = (x * x + y * y + z * z).sqrt();
            *value = HARTREE * atom.density.repulsion(other.density, distance);
        }
    }
    matrix
}

/// Every atom's chemical potential less the last atom's, for all but the
/// last atom, in eV/e.
fn reduced_gradient(atoms: &[PlacedAtom], repulsion: &Packed, charges: &[f64]) -> Vec<f64> {
    let mut potentials: Vec<f64> = atoms
        .iter()
        .zip(charges)
        .map(|(atom, &charge)| atom.potential(charge))
        .collect();
    for i in 0..atoms.len() {
        let mut sum = 0.0;
        for (j, value) in repulsion.row(i)[..i].iter().enumerate() {
            sum += value * charges[j];
            potentials[j] += value * charges[i];
        }
        potentials[i] += sum;
    }
    let last = potentials.pop().expect("molecules have atoms");
    for potential in &mut potentials {
        *potential -= last;
    }
    potentials
}

/// The second derivatives of the energy in the charges of all but the last
/// atom, whose charge takes the opposite of their changes.
fn reduced_hessian(atoms: &[PlacedAtom], repulsion: &Packed, charges: &[f64]) -> Packed {
    let last = atoms.len() - 1;
    let last_row = repulsion.row(last);
    let last_curvature = atoms[last].curvature(charges[last]);
    let mut hessian = Packed::zeros(last);
    for i in 0..last {
        let row = hessian.row_mut(i);
        for (j, (value, pair)) in row.iter_mut().zip(repulsion.row(i)).enumerate() {
            *value = pair - last_row[i] - last_row[j] + last_curvature;
        }
        row[i] += atoms[i].curvature(charges[i]);
    }
    hessian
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
