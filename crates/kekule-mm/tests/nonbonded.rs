//! Lennard-Jones and Coulomb interactions: their closed forms, cutoffs and
//! dielectrics, and that neighbor lists and threads change no bit of a result.

use std::num::NonZeroUsize;
use std::ops::ControlFlow;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use kekule::diagnostics::{Cancellation, TopologyMismatch};
use kekule::math::{Point3, Vector3};
use kekule::molecule::Element;
use kekule::parallel::{Executor, Run, ScopedThreads};
use kekule::structure::{Positions, Structure, StructureView};
use kekule::topology::{AtomSelection, Topology, TopologyAtomIndex};
use kekule::units::{
    Quantity, CANONICAL_ENERGY_UNIT, CANONICAL_GRADIENT_UNIT, ELEMENTARY_CHARGE,
    KILOJOULE_PER_MOLE, KILOJOULE_PER_MOLE_PER_NANOMETER, KILOJOULE_PER_MOLE_PER_SQUARE_NANOMETER,
    NANOMETER, PER_NANOMETER, RADIAN,
};
use kekule_mm::{
    CoulombCutoff, Dielectric, HarmonicBond, MmParameter, MmPotential, MmSystem, MmSystemError,
    ScaledPair, SigmaMixing, VdwCutoff,
};
use kekule_potentials::{
    minimize, minimize_with, ComponentKey, Energy, EnergyComponent, Evaluation, EvaluationError,
    MinimizationError, MinimizeOptions, Potential, SingularGeometry, TermKey, Workspace,
};

const COULOMB: f64 = 138.935_457_644_381_98;

fn nm(value: f64) -> Quantity<f64> {
    Quantity::new(value, NANOMETER)
}

fn at(i: usize) -> TopologyAtomIndex {
    TopologyAtomIndex::new(u32::try_from(i).unwrap())
}

fn positions(points: Vec<Point3>) -> Positions {
    Positions::new(Quantity::new(points, NANOMETER)).unwrap()
}

/// Helium atoms, for interactions without chemistry.
fn helium(points: &[[f64; 3]]) -> Structure {
    let smiles = vec!["[He]"; points.len()].join(".");
    let points = points.iter().map(|&[x, y, z]| Point3::new(x, y, z));
    let topology = kekule::smiles::to_topology(&smiles).unwrap();
    Structure::new(topology, positions(points.collect())).unwrap()
}

fn moved(structure: &Structure, points: Vec<Point3>) -> Structure {
    Structure::new(structure.shared_topology(), positions(points)).unwrap()
}

/// Two atoms `distance` apart, with every interaction parameter different.
fn pair(
    vdw: VdwCutoff,
    coulomb: CoulombCutoff,
    dielectric: Dielectric,
) -> (MmPotential, impl Fn(f64) -> Structure) {
    let structure = helium(&[[0.0; 3], [1.0, 0.0, 0.0]]);
    let system = MmSystem::builder(structure.shared_topology())
        .with_lennard_jones(
            Quantity::new(vec![0.3, 0.34], NANOMETER),
            Quantity::new(vec![0.5, 0.2], KILOJOULE_PER_MOLE),
            SigmaMixing::Arithmetic,
        )
        .with_charges(Quantity::new(vec![0.5, -0.25], ELEMENTARY_CHARGE))
        .with_vdw_cutoff(vdw)
        .with_coulomb_cutoff(coulomb)
        .with_dielectric(dielectric)
        .build()
        .unwrap();
    let place = move |r: f64| moved(&structure, place_points(r));
    (MmPotential::new(system), place)
}

/// The van der Waals and electrostatics energies.
fn energies(potential: &MmPotential, structure: &Structure) -> [f64; 2] {
    let energy = potential.energy(structure.as_structure_view()).unwrap();
    [ComponentKey::VAN_DER_WAALS, ComponentKey::ELECTROSTATICS]
        .map(|key| energy.component(&key).map_or(0.0, Quantity::into_value))
}

fn lennard_jones(sigma: f64, epsilon: f64, r: f64) -> f64 {
    let s6 = (sigma / r).powi(6);
    4.0 * epsilon * (s6 * s6 - s6)
}

/// OpenMM's switching function.
fn switch(r: f64, start: f64, end: f64) -> f64 {
    let t = ((r - start) / (end - start)).clamp(0.0, 1.0);
    1.0 - 10.0 * t.powi(3) + 15.0 * t.powi(4) - 6.0 * t.powi(5)
}

#[test]
fn scaled_pairs_match_the_closed_forms() {
    let structure = helium(&[[0.0; 3], [0.4, 0.0, 0.0]]);
    let builder = MmSystem::builder(structure.shared_topology())
        .with_lennard_jones(
            Quantity::new(vec![0.3, 0.34], NANOMETER),
            Quantity::new(vec![0.5, 0.2], KILOJOULE_PER_MOLE),
            SigmaMixing::Arithmetic,
        )
        .with_charges(Quantity::new(vec![0.5, -0.25], ELEMENTARY_CHARGE));
    // The pair may name its atoms in either order.
    for atoms in [[at(0), at(1)], [at(1), at(0)]] {
        let scaled = ScaledPair::new(atoms, 0.5, 0.25).unwrap();
        let system = builder.clone().with_scaled_pairs(vec![scaled]);
        let potential = MmPotential::new(system.build().unwrap());
        let [vdw, coulomb] = energies(&potential, &structure);
        let expected = 0.5 * lennard_jones(0.32, 0.1_f64.sqrt(), 0.4);
        assert!((vdw - expected).abs() < 1e-15);
        assert!((coulomb - 0.25 * COULOMB * -0.125 / 0.4).abs() < 1e-13);
    }
}

#[test]
fn geometric_mixing_reproduces_uffs_lennard_jones_form() {
    let (x1, x2, d1, d2) = (0.3851_f64, 0.35_f64, 0.4393_f64, 0.251_f64);
    let to_sigma = 2_f64.powf(-1.0 / 6.0);
    let structure = helium(&[[0.0; 3], [0.31, 0.12, -0.05]]);
    let system = MmSystem::builder(structure.shared_topology())
        .with_lennard_jones(
            Quantity::new(vec![x1 * to_sigma, x2 * to_sigma], NANOMETER),
            Quantity::new(vec![d1, d2], KILOJOULE_PER_MOLE),
            SigmaMixing::Geometric,
        )
        .build()
        .unwrap();
    let potential = MmPotential::new(system);
    let r = 0.31_f64.hypot(0.12).hypot(0.05);
    let (xij, dij) = ((x1 * x2).sqrt(), (d1 * d2).sqrt());
    let expected = dij * ((xij / r).powi(12) - 2.0 * (xij / r).powi(6));
    let [vdw, _] = energies(&potential, &structure);
    assert!((vdw - expected).abs() < 1e-12 * expected.abs());
    // The minimum sits at the geometric mean of the distances.
    let minimum = vec![Point3::origin(), Point3::new(xij, 0.0, 0.0)];
    let minimum = moved(&structure, minimum);
    assert!((energies(&potential, &minimum)[0] + dij).abs() < 1e-12);
}

#[test]
fn coincident_atoms_fail_only_when_they_interact() {
    let structure = helium(&[[0.1; 3], [0.1; 3], [0.5, 0.0, 0.0]]);
    let atoms = structure.topology().atom_ids()[..2].to_vec();
    let builder = MmSystem::builder(structure.shared_topology()).with_lennard_jones(
        Quantity::new(vec![0.3; 3], NANOMETER),
        Quantity::new(vec![0.1; 3], KILOJOULE_PER_MOLE),
        SigmaMixing::Arithmetic,
    );
    let interacting = MmPotential::new(builder.clone().build().unwrap());
    assert_eq!(
        interacting.energy(structure.as_structure_view()),
        Err(EvaluationError::InvalidGeometry {
            term: TermKey::NONBONDED_PAIR,
            atoms,
            kind: SingularGeometry::CoincidentAtoms,
        })
    );
    // Excluded pairs are never evaluated.
    let excluded = builder.clone().with_exclusions(vec![[at(0), at(1)]]);
    let excluded = MmPotential::new(excluded.build().unwrap());
    let [vdw, _] = energies(&excluded, &structure);
    let r = 0.4_f64.hypot(0.1).hypot(0.1);
    assert!((vdw - 2.0 * lennard_jones(0.3, 0.1, r)).abs() < 1e-12 * vdw.abs());
    // Neither are atoms without an interaction.
    let inert = MmPotential::new(
        MmSystem::builder(structure.shared_topology())
            .with_charges(Quantity::new(vec![0.0, 1.0, 1.0], ELEMENTARY_CHARGE))
            .build()
            .unwrap(),
    );
    let [_, coulomb] = energies(&inert, &structure);
    assert!((coulomb - COULOMB / r).abs() < 1e-12 * coulomb);
}

#[test]
fn cutoffs_and_dielectrics_match_their_closed_forms() {
    let (start, end) = (0.9, 1.2);
    let epsilon = 0.1_f64.sqrt();
    let four_r = Dielectric::ProportionalToDistance(Quantity::new(40.0, PER_NANOMETER));
    type Bare = fn(f64) -> f64;
    let dielectrics: [(Dielectric, Bare, Bare); 3] = [
        (Dielectric::default(), |r| 1.0 / r, |r| -1.0 / (r * r)),
        (Dielectric::Constant(4.0), |r| 0.25 / r, |r| -0.25 / (r * r)),
        (four_r, |r| 0.025 / (r * r), |r| -0.05 / (r * r * r)),
    ];
    let vdw = VdwCutoff::Switched {
        start: nm(start),
        end: nm(end),
    };
    let switched = CoulombCutoff::Switched {
        start: nm(start),
        end: nm(end),
    };
    let product = COULOMB * -0.125;
    for (dielectric, value, slope) in dielectrics {
        let (open, place) = pair(VdwCutoff::None, CoulombCutoff::None, dielectric);
        let (cut, cut_at) = pair(vdw, switched, dielectric);
        let shift = CoulombCutoff::ShiftedForce(nm(end));
        let (shifted, shifted_at) = pair(vdw, shift, dielectric);
        for r in [0.3, 0.5, 0.899, 0.95, 1.05, 1.19, 1.2, 1.3, 5.0] {
            let [vdw, coulomb] = energies(&open, &place(r));
            assert!((vdw - lennard_jones(0.32, epsilon, r)).abs() < 1e-12 * vdw.abs());
            assert!((coulomb - product * value(r)).abs() < 1e-12 * coulomb.abs());
            let factor = switch(r, start, end);
            for (found, expected) in energies(&cut, &cut_at(r)).into_iter().zip([vdw, coulomb]) {
                if r < start {
                    assert_eq!(found, expected, "a pair below the switch is unchanged");
                } else if r >= end {
                    assert_eq!(found, 0.0);
                } else {
                    assert!((found - factor * expected).abs() < 1e-12 * expected.abs());
                }
            }
            let [_, found] = energies(&shifted, &shifted_at(r));
            let expected = if r < end {
                product * (value(r) - value(end) - (r - end) * slope(end))
            } else {
                0.0
            };
            assert!((found - expected).abs() < 1e-12 * product.abs() * value(r));
        }
    }
}

fn place_points(r: f64) -> Vec<Point3> {
    vec![Point3::origin(), Point3::new(0.6 * r, 0.0, 0.8 * r)]
}

/// The gradient along the pair's axis, on the second atom.
fn pull(potential: &MmPotential, structure: &Structure) -> f64 {
    let evaluation = potential.evaluate(structure.as_structure_view()).unwrap();
    let g = evaluation.gradient().into_value();
    assert_eq!((g[0].x, g[0].z), (-g[1].x, -g[1].z));
    0.6 * g[1].x + 0.8 * g[1].z
}

#[test]
fn gradients_differentiate_every_cutoff_and_stay_continuous() {
    let switch = |start: f64, end: f64| (nm(start), nm(end));
    let (start, end) = switch(0.5, 0.7);
    let vdw = VdwCutoff::Switched { start, end };
    let (start, end) = switch(0.55, 0.8);
    let coulombs = [
        CoulombCutoff::None,
        CoulombCutoff::Switched { start, end },
        CoulombCutoff::ShiftedForce(nm(0.8)),
    ];
    let dielectrics = [
        Dielectric::Constant(2.0),
        Dielectric::ProportionalToDistance(Quantity::new(10.0, PER_NANOMETER)),
    ];
    for coulomb in coulombs {
        for dielectric in dielectrics {
            let (potential, place) = pair(vdw, coulomb, dielectric);
            let total = |r: f64| energies(&potential, &place(r)).iter().sum::<f64>();
            let h = 1e-5;
            for step in 0..120 {
                // Between the edges, where the second derivative may jump.
                let r = 0.2825 + 0.005 * f64::from(step);
                let numerical = (8.0 * (total(r + h) - total(r - h))
                    - (total(r + 2.0 * h) - total(r - 2.0 * h)))
                    / (12.0 * h);
                let analytic = pull(&potential, &place(r));
                assert!(
                    (analytic - numerical).abs() < 1e-6 * (1.0 + analytic.abs()),
                    "{coulomb:?} {dielectric:?} at {r} nm: {analytic} against {numerical}"
                );
            }
            // Across each boundary neither the energy nor the gradient steps.
            for edge in [0.5, 0.55, 0.7, 0.8] {
                let (below, above) = (place(edge * (1.0 - 1e-9)), place(edge * (1.0 + 1e-9)));
                let steps = [
                    total(edge * (1.0 - 1e-9)) - total(edge * (1.0 + 1e-9)),
                    pull(&potential, &below) - pull(&potential, &above),
                ];
                assert!(
                    steps.iter().all(|step| step.abs() < 1e-5),
                    "{steps:?} at {edge}"
                );
            }
        }
    }
}

/// The first model of a deposited structure in Kekule's test data.
fn deposited(name: &str) -> Structure {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../kekule/tests/fixtures/mmcif")
        .join(name);
    let text = std::fs::read_to_string(path).unwrap();
    let document = kekule::mmcif::parse_str(&text, Default::default()).unwrap();
    let interpretation = document.interpret(Default::default()).unwrap();
    interpretation.into_parts().0
}

/// Parameters by element, close to a protein force field's; bonds at their
/// present lengths; exclusions and scaled 1-4 pairs from the graph.
fn parameterized(structure: &Structure) -> MmSystem {
    let topology = structure.topology();
    let x = structure.positions().values().into_value();
    let neighbors: Vec<Vec<usize>> = topology
        .atoms()
        .map(|atom| atom.neighbors().map(|b| b.index().index()).collect())
        .collect();
    let (mut bonds, mut exclusions, mut scaled) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..neighbors.len() {
        let mut depth = std::collections::BTreeMap::from([(i, 0)]);
        let mut shell = vec![i];
        for d in 1..=3 {
            let mut next = Vec::new();
            for &b in shell.iter().flat_map(|&a| &neighbors[a]) {
                if let std::collections::btree_map::Entry::Vacant(entry) = depth.entry(b) {
                    entry.insert(d);
                    next.push(b);
                }
            }
            shell = next;
        }
        for (&j, &d) in depth.range(i + 1..) {
            if d < 3 {
                exclusions.push([at(i), at(j)]);
            } else {
                scaled.push(ScaledPair::new([at(i), at(j)], 0.5, 1.0 / 1.2).unwrap());
            }
            if d == 1 {
                let k = Quantity::new(2.5e5, KILOJOULE_PER_MOLE_PER_SQUARE_NANOMETER);
                bonds.push(HarmonicBond::new([at(i), at(j)], k, nm((x[i] - x[j]).norm())).unwrap());
            }
        }
    }
    let (mut sigma, mut epsilon, mut charge) = (Vec::new(), Vec::new(), Vec::new());
    for (i, atom) in topology.atoms().enumerate() {
        let (s, e, q) = match atom.atom().element() {
            Element::C => (0.34, 0.45, 0.2),
            Element::N => (0.325, 0.71, -0.4),
            Element::O => (0.3, 0.8, -0.5),
            Element::S => (0.356, 1.05, -0.1),
            // Atoms that take no part in one of the interactions.
            Element::P => (0.37, 0.84, 0.0),
            _ => (0.2, 0.0, 1.0),
        };
        sigma.push(s);
        epsilon.push(e);
        // No two atoms alike, so that a wrong partner shows.
        charge.push(q * (1.0 + 1e-3 * (i % 17) as f64));
    }
    MmSystem::builder(structure.shared_topology())
        .with_bonds(bonds)
        .with_exclusions(exclusions)
        .with_scaled_pairs(scaled)
        .with_lennard_jones(
            Quantity::new(sigma, NANOMETER),
            Quantity::new(epsilon, KILOJOULE_PER_MOLE),
            SigmaMixing::Arithmetic,
        )
        .with_charges(Quantity::new(charge, ELEMENTARY_CHARGE))
        .build()
        .unwrap()
}

/// A system's bonds, and its nonbonded pairs one after another in the order of
/// their atoms: the sums every other way of evaluating must reproduce.
struct Plain {
    system: MmSystem,
    bonded: MmPotential,
    /// The scales of each atom's excluded and scaled pairs with later atoms.
    scales: Vec<Vec<(usize, [f64; 2])>>,
}

impl Plain {
    fn new(system: &MmSystem) -> Self {
        let bonded = MmSystem::builder(system.shared_topology())
            .with_bonds(system.bonds().to_vec())
            .build()
            .unwrap();
        let mut scales = vec![Vec::new(); system.topology().atom_count()];
        let mut set = |[a, b]: [TopologyAtomIndex; 2], value: [f64; 2]| {
            let (a, b) = (a.index(), b.index());
            scales[a.min(b)].push((a.max(b), value));
        };
        for &pair in system.exclusions() {
            set(pair, [0.0; 2]);
        }
        for pair in system.scaled_pairs() {
            let value = [pair.vdw_scale(), pair.electrostatics_scale()];
            set(pair.atoms(), value);
        }
        Self {
            system: system.clone(),
            bonded: MmPotential::new(bonded),
            scales,
        }
    }
}

impl Potential for Plain {
    fn topology(&self) -> &Topology {
        self.system.topology()
    }

    fn component_keys(&self) -> &[ComponentKey] {
        static KEYS: [ComponentKey; 6] = [
            ComponentKey::BONDS,
            ComponentKey::ANGLES,
            ComponentKey::PROPER_TORSIONS,
            ComponentKey::IMPROPER_TORSIONS,
            ComponentKey::VAN_DER_WAALS,
            ComponentKey::ELECTROSTATICS,
        ];
        &KEYS
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        let bonded = self.bonded.evaluate(structure)?;
        let mut gradient = bonded.gradient().into_value().to_vec();
        let x = structure.positions().values().into_value();
        let system = &self.system;
        let sigma = system.sigma().unwrap().into_value();
        let epsilon = system.epsilon().unwrap().into_value();
        let charge = system.charges().unwrap().into_value();
        let (mut vdw, mut coulomb) = (0.0, 0.0);
        let mut scales = vec![[1.0; 2]; x.len()];
        for i in 0..x.len() {
            for &(j, value) in &self.scales[i] {
                scales[j] = value;
            }
            for j in i + 1..x.len() {
                let [vs, qs] = std::mem::replace(&mut scales[j], [1.0; 2]);
                let r = x[i] - x[j];
                let r2 = r.norm_squared();
                let mut add = |scale: f64| {
                    gradient[i] += r * scale;
                    gradient[j] += r * -scale;
                };
                if vs * epsilon[i] * epsilon[j] != 0.0 {
                    let mixed = (sigma[i] + sigma[j]) / 2.0;
                    let s2 = mixed * mixed / r2;
                    let s6 = s2 * s2 * s2;
                    let s12 = s6 * s6;
                    let depth = (epsilon[i] * epsilon[j]).sqrt();
                    let energy = vs * 4.0 * depth * (s12 - s6);
                    let scale = vs * 24.0 * depth * (s6 - 2.0 * s12) / r2;
                    let (energy, scale) = match system.vdw_cutoff() {
                        VdwCutoff::None => (energy, scale),
                        VdwCutoff::SigmaMultiple(m) if s2 * m * m < 1.0 => (0.0, 0.0),
                        VdwCutoff::SigmaMultiple(_) => (energy, scale),
                        VdwCutoff::Switched { start, end } => {
                            switched(r2, energy, scale, start.into_value(), end.into_value())
                        }
                        other => panic!("{other:?} is not in this test"),
                    };
                    vdw += energy;
                    add(scale);
                }
                if qs * charge[i] * charge[j] != 0.0 {
                    let constant = match system.dielectric() {
                        Dielectric::Constant(value) => COULOMB / value,
                        other => panic!("{other:?} is not in this test"),
                    };
                    let product = qs * constant * charge[i] * charge[j];
                    let energy = product / r2.sqrt();
                    let scale = -energy / r2;
                    let (energy, scale) = match system.coulomb_cutoff() {
                        CoulombCutoff::None => (energy, scale),
                        CoulombCutoff::ShiftedForce(end) => {
                            let end = end.into_value();
                            if r2 < end * end {
                                let (value, r) = (1.0 / end, r2.sqrt());
                                let slope = value / end;
                                (
                                    energy - product * (value - slope * (r - end)),
                                    scale + product * slope / r,
                                )
                            } else {
                                (0.0, 0.0)
                            }
                        }
                        other => panic!("{other:?} is not in this test"),
                    };
                    coulomb += energy;
                    add(scale);
                }
            }
        }
        let energies = bonded
            .energy()
            .components()
            .iter()
            .map(EnergyComponent::energy);
        let mut energies: Vec<_> = energies.collect();
        energies[4] = Quantity::new(vdw, CANONICAL_ENERGY_UNIT);
        energies.push(Quantity::new(coulomb, CANONICAL_ENERGY_UNIT));
        let keys = self.component_keys().iter().cloned();
        let components = keys
            .zip(energies)
            .map(|(key, e)| EnergyComponent::new(key, e));
        Evaluation::new(
            structure,
            Energy::from_components(components)?,
            Quantity::new(gradient, CANONICAL_GRADIENT_UNIT),
        )
    }
}

fn switched(r2: f64, energy: f64, scale: f64, start: f64, end: f64) -> (f64, f64) {
    let r = r2.sqrt();
    let t = ((r - start) / (end - start)).clamp(0.0, 1.0);
    let factor = 1.0 - t * t * t * (10.0 - t * (15.0 - 6.0 * t));
    let slope = -30.0 * t * t * (1.0 - t) * (1.0 - t) / (end - start);
    (energy * factor, scale * factor + energy * slope / r)
}

/// Asserts equal bits, and names the first difference.
fn assert_same(found: (&Energy, &[Vector3]), expected: &Evaluation, what: &str) {
    for (found, expected) in found
        .0
        .components()
        .iter()
        .zip(expected.energy().components())
    {
        assert_eq!(found, expected, "{what}");
    }
    assert_eq!(found.0, expected.energy(), "{what}");
    let gradient = expected.gradient().into_value();
    assert_eq!(found.1.len(), gradient.len());
    for (atom, (found, expected)) in found.1.iter().zip(gradient).enumerate() {
        assert_eq!(found, expected, "{what}: the gradient of atom {atom}");
    }
}

fn threads(count: usize) -> ScopedThreads {
    ScopedThreads::new(NonZeroUsize::new(count).unwrap())
}

/// The cutoffs of a local relaxation, or none that any pair reaches.
fn with_cutoffs(system: MmSystem, end: f64) -> MmSystem {
    system
        .with_vdw_cutoff(VdwCutoff::Switched {
            start: nm(0.8 * end),
            end: nm(end),
        })
        .unwrap()
        .with_coulomb_cutoff(CoulombCutoff::ShiftedForce(nm(end)))
        .unwrap()
}

/// Every coordinate moved by up to `most` nm, differently for each `seed`.
fn jittered(points: &[Point3], most: f64, seed: u64) -> Vec<Point3> {
    let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        most * ((state >> 11) as f64 / (1_u64 << 52) as f64 - 1.0)
    };
    let mut moved = |p: &Point3| Point3::new(p.x + next(), p.y + next(), p.z + next());
    points.iter().map(&mut moved).collect()
}

#[test]
fn lists_and_threads_reproduce_the_plain_sum_bit_for_bit() {
    // Trypsin with its calcium ion, inhibitor and waters.
    let structure = deposited("3PTB.cif");
    let system = parameterized(&structure);
    let systems = [
        ("all pairs", system.clone()),
        (
            "a van der Waals cutoff alone",
            system
                .clone()
                .with_vdw_cutoff(VdwCutoff::SigmaMultiple(2.5))
                .unwrap(),
        ),
        ("both cutoffs", with_cutoffs(system.clone(), 1.0)),
        (
            "both cutoffs and a dielectric",
            with_cutoffs(system, 0.7)
                .with_dielectric(Dielectric::Constant(4.0))
                .unwrap(),
        ),
    ];
    let view = structure.as_structure_view();
    for (what, system) in systems {
        let expected = Plain::new(&system).evaluate(view).unwrap();
        let potential = MmPotential::new(system);
        let evaluation = potential.evaluate(view).unwrap();
        let gradient = evaluation.gradient().into_value();
        assert_same((evaluation.energy(), gradient), &expected, what);
        assert_eq!(
            &potential.energy(view).unwrap(),
            expected.energy(),
            "{what}"
        );
        for count in [1, 2, 12] {
            let executor = threads(count);
            let run = Run::new().with_executor(&executor);
            let mut workspace = Workspace::new();
            for turn in ["a new workspace", "a used workspace"] {
                let energy = potential
                    .evaluate_into_with(view, &mut workspace, run)
                    .unwrap();
                let what = format!("{what}, {count} threads, {turn}");
                assert_same(
                    (&energy, workspace.gradient().into_value()),
                    &expected,
                    &what,
                );
            }
        }
    }
}

#[test]
fn components_have_the_sums_of_the_total() {
    let structure = deposited("1IRO.cif");
    let potential = MmPotential::new(with_cutoffs(parameterized(&structure), 1.0));
    let view = structure.as_structure_view();
    let total = potential.evaluate(view).unwrap();
    let components = potential.evaluate_components(view).unwrap();
    assert_eq!(components.len(), 6);
    let mut sum = vec![Vector3::zero(); structure.atom_count()];
    for (component, energy) in components.iter().zip(total.energy().components()) {
        assert_eq!(component.energy(), energy.energy());
        for (sum, g) in sum.iter_mut().zip(component.gradient().value()) {
            *sum += *g;
        }
    }
    for (sum, g) in sum.iter().zip(total.gradient().into_value()) {
        assert!((*sum - *g).norm() < 1e-9 * (1.0 + g.norm()));
    }
}

#[test]
fn a_cutoff_beyond_every_pair_changes_nothing() {
    let structure = deposited("1IRO.cif");
    let system = parameterized(&structure);
    let cut = system
        .clone()
        .with_vdw_cutoff(VdwCutoff::Switched {
            start: nm(50.0),
            end: nm(60.0),
        })
        .unwrap()
        .with_coulomb_cutoff(CoulombCutoff::Switched {
            start: nm(50.0),
            end: nm(60.0),
        })
        .unwrap();
    let view = structure.as_structure_view();
    let all = MmPotential::new(system).evaluate(view).unwrap();
    assert_eq!(MmPotential::new(cut).evaluate(view).unwrap(), all);
}

#[test]
fn a_kept_list_follows_moving_atoms() {
    let structure = deposited("1IRO.cif");
    let system = with_cutoffs(parameterized(&structure), 0.8);
    let start = structure.positions().values().into_value().to_vec();
    let plain = Plain::new(&system);
    let potential = MmPotential::new(system);
    let two = threads(2);
    let mut kept = [0.0, 0.02, 0.15, 0.5].map(|skin| {
        let potential = potential.clone().with_list_skin(nm(skin)).unwrap();
        (skin, potential, Workspace::new())
    });
    // Steps that use up a skin of 0.15 nm several times over, alternating
    // between one thread and two, which keep different lists; the last goes
    // back to where the first list was built.
    let mut points = start.clone();
    for step in 0..12 {
        points = match step {
            11 => start.clone(),
            _ => jittered(&points, 0.03, step),
        };
        let structure = moved(&structure, points.clone());
        let view = structure.as_structure_view();
        let expected = plain.evaluate(view).unwrap();
        let run = if step % 3 == 2 {
            Run::new().with_executor(&two)
        } else {
            Run::new()
        };
        for (skin, potential, workspace) in &mut kept {
            let energy = potential.evaluate_into_with(view, workspace, run).unwrap();
            let what = format!("a skin of {skin} nm at step {step}");
            assert_same(
                (&energy, workspace.gradient().into_value()),
                &expected,
                &what,
            );
        }
    }
}

#[test]
fn a_workspace_serves_different_potentials_in_turn() {
    let structure = deposited("1IRO.cif");
    let view = structure.as_structure_view();
    let system = parameterized(&structure);
    let waters_and_all = AtomSelection::all(structure.shared_topology());
    let short = MmPotential::new(with_cutoffs(system.clone(), 0.6));
    let potentials = [
        short.clone(),
        MmPotential::new(with_cutoffs(system.clone(), 1.0)),
        short.clone().with_fixed_atoms(&waters_and_all).unwrap(),
        short.with_list_skin(nm(0.3)).unwrap(),
        MmPotential::new(system),
    ];
    let mut workspace = Workspace::new();
    for _ in 0..2 {
        for potential in &potentials {
            let energy = potential.evaluate_into(view, &mut workspace).unwrap();
            let expected = potential.evaluate(view).unwrap();
            let gradient = workspace.gradient().into_value();
            assert_same((&energy, gradient), &expected, "a shared workspace");
        }
    }
}

#[test]
fn a_gradient_differentiates_the_energy_across_list_rebuilds() {
    let structure = deposited("1IRO.cif");
    let system = with_cutoffs(parameterized(&structure), 0.6);
    // The skin is used up by a third of the way along the line.
    let potential = MmPotential::new(system).with_list_skin(nm(0.02)).unwrap();
    let start = structure.positions().values().into_value().to_vec();
    let end = jittered(&start, 0.03, 5);
    let mut workspace = Workspace::new();
    let mut at = |t: f64| {
        let points = start.iter().zip(&end).map(|(a, b)| *a + (*b - *a) * t);
        let structure = moved(&structure, points.collect());
        let view = structure.as_structure_view();
        let energy = potential.evaluate_into(view, &mut workspace).unwrap();
        let gradient = workspace.gradient().into_value().iter();
        let slope = gradient
            .zip(start.iter().zip(&end))
            .map(|(g, (a, b))| g.dot(*b - *a))
            .sum::<f64>();
        (energy.total().into_value(), slope)
    };
    let h = 1e-4;
    for step in 0..=20 {
        let t = 0.05 * f64::from(step);
        let slope = at(t).1;
        let far = at(t + 2.0 * h).0 - at(t - 2.0 * h).0;
        let near = at(t + h).0 - at(t - h).0;
        let numerical = (8.0 * near - far) / (12.0 * h);
        assert!(
            (slope - numerical).abs() < 1e-6 * (1.0 + slope.abs()),
            "at {t}: {slope} against {numerical}"
        );
    }
}

#[test]
fn a_minimization_takes_the_same_steps_with_a_list_and_threads() {
    let structure = deposited("1IRO.cif");
    let system = with_cutoffs(parameterized(&structure), 0.8);
    let options = MinimizeOptions::default()
        .with_max_iterations(40)
        .with_gradient_tolerance(Quantity::new(10.0, KILOJOULE_PER_MOLE_PER_NANOMETER))
        .unwrap();
    let start = moved(
        &structure,
        jittered(structure.positions().values().into_value(), 0.01, 1),
    );
    let view = start.as_structure_view();
    let expected = minimize(&Plain::new(&system), view, &options).unwrap();
    let potential = MmPotential::new(system);
    assert_eq!(minimize(&potential, view, &options).unwrap(), expected);
    let executor = Counting(threads(3), AtomicUsize::new(0));
    let threaded = minimize_with(
        &potential,
        view,
        &options,
        |_| ControlFlow::Continue(()),
        Run::new().with_executor(&executor),
    );
    assert_eq!(threaded.unwrap(), expected);
    assert!(
        executor.1.into_inner() >= expected.evaluations(),
        "the minimizer passes its executor on"
    );
    // The atoms moved farther than the default list serves.
    let final_points = expected.positions().values().into_value();
    let points = view.positions().values().into_value();
    let farthest = points
        .iter()
        .zip(final_points)
        .map(|(a, b)| (*a - *b).norm());
    assert!(farthest.fold(0.0, f64::max) > 0.075);
}

/// An executor that counts how often it is used.
struct Counting(ScopedThreads, AtomicUsize);

impl Executor for Counting {
    fn parallelism(&self) -> NonZeroUsize {
        self.0.parallelism()
    }

    fn run(&self, count: usize, body: &(dyn Fn(usize) + Sync)) {
        self.1.fetch_add(1, Ordering::Relaxed);
        self.0.run(count, body);
    }
}

#[test]
fn fixed_atoms_leave_out_a_constant() {
    let structure = deposited("1IRO.cif");
    let topology = structure.shared_topology();
    let fixed: Vec<_> = (0..structure.atom_count()).filter(|i| i % 3 != 0).collect();
    let selection =
        AtomSelection::from_indices(Arc::clone(&topology), fixed.iter().map(|&i| at(i))).unwrap();
    let system = parameterized(&structure);
    for system in [with_cutoffs(system.clone(), 0.8), system] {
        let whole = MmPotential::new(system);
        let partial = whole.clone().with_fixed_atoms(&selection).unwrap();
        let evaluate = |points: Vec<Point3>| {
            let structure = moved(&structure, points);
            let view = structure.as_structure_view();
            let executor = threads(2);
            let run = Run::new().with_executor(&executor);
            let mut workspace = Workspace::new();
            let energy = partial
                .evaluate_into_with(view, &mut workspace, run)
                .unwrap();
            let expected = partial.evaluate(view).unwrap();
            let gradient = workspace.gradient().into_value();
            assert_same((&energy, gradient), &expected, "fixed atoms on two threads");
            (whole.evaluate(view).unwrap(), expected)
        };
        let start = structure.positions().values().into_value().to_vec();
        let mut end = jittered(&start, 0.01, 3);
        for &i in &fixed {
            end[i] = start[i];
        }
        let differences = [start, end].map(|points| {
            let (whole, partial) = evaluate(points);
            let (a, b) = (
                whole.gradient().into_value(),
                partial.gradient().into_value(),
            );
            for i in (0..a.len()).step_by(3) {
                assert_eq!(a[i], b[i], "the gradient of the moving atom {i}");
            }
            whole.energy().total().into_value() - partial.energy().total().into_value()
        });
        assert!(differences[0].abs() > 1.0);
        let scale = 1.0 + differences[0].abs();
        assert!((differences[0] - differences[1]).abs() < 1e-8 * scale);
        // An empty selection leaves out nothing again.
        let none = AtomSelection::from_indices(Arc::clone(&topology), []).unwrap();
        let view = structure.as_structure_view();
        let again = partial.with_fixed_atoms(&none).unwrap().evaluate(view);
        assert_eq!(again, whole.evaluate(view));
    }
    let other = AtomSelection::all(kekule::smiles::to_topology("O").unwrap());
    let error = MmPotential::new(parameterized(&structure)).with_fixed_atoms(&other);
    assert_eq!(
        error.unwrap_err(),
        MmSystemError::TopologyMismatch(TopologyMismatch::Selection)
    );
}

#[test]
fn threads_name_the_first_coincident_pair() {
    let structure = deposited("1IRO.cif");
    let system = parameterized(&structure);
    let mut points = structure.positions().values().into_value().to_vec();
    let n = points.len();
    // Two pairs in different work items; the first in order is (40, n - 1).
    points[n - 1] = points[40];
    points[n - 200] = points[n - 230];
    let broken = moved(&structure, points);
    for system in [with_cutoffs(system.clone(), 0.8), system] {
        let potential = MmPotential::new(system);
        let view = broken.as_structure_view();
        let expected = potential.evaluate(view).unwrap_err();
        let atoms = [40, n - 1].map(|i| structure.topology().atom_ids()[i]);
        assert_eq!(
            expected,
            EvaluationError::InvalidGeometry {
                term: TermKey::NONBONDED_PAIR,
                atoms: atoms.to_vec(),
                kind: SingularGeometry::CoincidentAtoms,
            }
        );
        let executor = threads(4);
        let run = Run::new().with_executor(&executor);
        let mut workspace = Workspace::new();
        let found = potential.evaluate_into_with(view, &mut workspace, run);
        assert_eq!(found, Err(expected));
        // The workspace serves the next evaluation all the same.
        let view = structure.as_structure_view();
        let energy = potential
            .evaluate_into_with(view, &mut workspace, run)
            .unwrap();
        let expected = potential.evaluate(view).unwrap();
        assert_same(
            (&energy, workspace.gradient().into_value()),
            &expected,
            "after an error",
        );
    }
}

#[test]
fn a_cancelled_evaluation_stops_and_can_be_repeated() {
    let structure = deposited("1IRO.cif");
    let view = structure.as_structure_view();
    let system = parameterized(&structure);
    for system in [with_cutoffs(system.clone(), 0.8), system] {
        let potential = MmPotential::new(system);
        let expected = potential.evaluate(view).unwrap();
        for count in [1, 3] {
            let executor = threads(count);
            let mut workspace = Workspace::new();
            // The check says yes from the third time on it is asked.
            let asked = Arc::new(AtomicUsize::new(0));
            let counter = Arc::clone(&asked);
            let cancellation =
                Cancellation::new(move || counter.fetch_add(1, Ordering::Relaxed) >= 2);
            let run = Run::new().with_executor(&executor);
            let stopped = run.with_cancellation(&cancellation);
            assert!(matches!(
                potential.evaluate_into_with(view, &mut workspace, stopped),
                Err(EvaluationError::Cancelled(_))
            ));
            assert!(asked.load(Ordering::Relaxed) >= 3);
            let energy = potential
                .evaluate_into_with(view, &mut workspace, run)
                .unwrap();
            let gradient = workspace.gradient().into_value();
            assert_same((&energy, gradient), &expected, "after a cancellation");
        }
        // A cancellation inside an evaluation cancels the minimization.
        let asked = AtomicUsize::new(0);
        let cancellation = Cancellation::new(move || asked.fetch_add(1, Ordering::Relaxed) >= 4);
        let result = minimize_with(
            &potential,
            view,
            &MinimizeOptions::default(),
            |_| ControlFlow::Continue(()),
            Run::new().with_cancellation(&cancellation),
        );
        assert!(matches!(result, Err(MinimizationError::Cancelled(_))));
    }
}

#[test]
fn scattered_atoms_are_listed_too() {
    // Two clusters a micrometre apart, and atoms on one line: boxes that a
    // grid of cells as wide as the cutoff could not hold.
    let mut points = Vec::new();
    for i in 0..300 {
        let (a, b, c) = (i % 5, i / 5 % 6, i / 30);
        let offset = if i % 2 == 0 { 0.0 } else { 1000.0 };
        points.push([
            offset + 0.35 * f64::from(a),
            0.35 * f64::from(b) - offset,
            0.35 * f64::from(c),
        ]);
    }
    for i in 0..60 {
        points.push([500.0, 500.0, 25.0 * f64::from(i)]);
    }
    let structure = helium(&points);
    let n = points.len();
    let system = MmSystem::builder(structure.shared_topology())
        .with_lennard_jones(
            Quantity::new(vec![0.3; n], NANOMETER),
            Quantity::new(vec![0.1; n], KILOJOULE_PER_MOLE),
            SigmaMixing::Arithmetic,
        )
        .with_charges(Quantity::new(
            (0..n).map(|i| if i % 4 < 2 { 0.1 } else { -0.1 }).collect(),
            ELEMENTARY_CHARGE,
        ))
        .build()
        .unwrap();
    let system = with_cutoffs(system, 0.9);
    let expected = Plain::new(&system).evaluate(structure.as_structure_view());
    let found = MmPotential::new(system).evaluate(structure.as_structure_view());
    assert_eq!(found, expected);
}

#[test]
fn cutoffs_dielectrics_and_skins_are_checked() {
    let topology = kekule::smiles::to_topology("[He].[He]").unwrap();
    let system = MmSystem::builder(topology).build().unwrap();
    assert_eq!(system.coulomb_cutoff(), CoulombCutoff::None);
    assert_eq!(system.dielectric(), Dielectric::Constant(1.0));
    let invalid = |parameter, value| MmSystemError::InvalidParameter { parameter, value };
    let texts = [
        (
            system
                .clone()
                .with_vdw_cutoff(VdwCutoff::Switched {
                    start: nm(1.2),
                    end: nm(1.0),
                })
                .unwrap_err(),
            "The switch at 1.2 nm does not start before the cutoff at 1 nm.",
        ),
        (
            system
                .clone()
                .with_coulomb_cutoff(CoulombCutoff::Switched {
                    start: nm(-0.5),
                    end: nm(1.0),
                })
                .unwrap_err(),
            "A switch distance of -0.5 nm is not positive.",
        ),
        (
            system
                .clone()
                .with_coulomb_cutoff(CoulombCutoff::ShiftedForce(nm(0.0)))
                .unwrap_err(),
            "A cutoff distance of 0 nm is not positive.",
        ),
        (
            system
                .clone()
                .with_dielectric(Dielectric::Constant(0.0))
                .unwrap_err(),
            "A dielectric of 0 is not positive.",
        ),
        (
            system
                .clone()
                .with_dielectric(Dielectric::ProportionalToDistance(Quantity::new(
                    -4.0,
                    PER_NANOMETER,
                )))
                .unwrap_err(),
            "A dielectric per distance of -4 1/nm is not positive.",
        ),
        (
            MmPotential::new(system.clone())
                .with_list_skin(nm(-0.1))
                .unwrap_err(),
            "A neighbor list skin of -0.1 nm is negative.",
        ),
    ];
    for (error, text) in texts {
        assert_eq!(error.to_string(), text);
    }
    assert_eq!(
        system
            .clone()
            .with_vdw_cutoff(VdwCutoff::SigmaMultiple(0.0))
            .unwrap_err(),
        invalid(MmParameter::VdwCutoffMultiple, 0.0)
    );
    let angle = Quantity::new(1.0, RADIAN);
    assert!(matches!(
        system
            .clone()
            .with_coulomb_cutoff(CoulombCutoff::ShiftedForce(angle)),
        Err(MmSystemError::Unit(_))
    ));
    // The builder checks the same settings.
    let builder = || MmSystem::builder(system.shared_topology());
    let unusable = [
        builder().with_coulomb_cutoff(CoulombCutoff::ShiftedForce(angle)),
        builder().with_dielectric(Dielectric::Constant(f64::NAN)),
        builder().with_vdw_cutoff(VdwCutoff::Switched {
            start: nm(1.0),
            end: nm(1.0),
        }),
    ];
    for builder in unusable {
        assert!(builder.build().is_err());
    }
}
