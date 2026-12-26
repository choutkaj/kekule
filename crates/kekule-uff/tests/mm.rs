//! UFF energies and gradients of the lowered molecular-mechanics system
//! against an independent evaluation of the public parameterization, the
//! lowering's order contract, layout binding, and minimization.
#![cfg(feature = "mm")]

use std::sync::Arc;

use kekule::diagnostics::TopologyMismatch;
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::structure::{Positions, Structure, StructureView};
use kekule::topology::{Topology, TopologyBuilder};
use kekule::units::{Quantity, KILOJOULE_PER_MOLE_PER_NANOMETER, NANOMETER};
use kekule_mm::MmPotential;
use kekule_potentials::{
    minimize, ComponentKey, EvaluationError, MinimizationStatus, MinimizeOptions, Potential,
    SingularGeometry, TermKey, Workspace,
};
use kekule_uff::UffParameters;

/// Acetaldehyde with explicit hydrogens: H0 C1 H2 H3 C4 H5 O6. It has every
/// UFF term: general and trigonal angle forms, an sp3-sp2 torsion and the
/// inversions of the carbonyl carbon.
const ACETALDEHYDE: &str = "[H]C([H])([H])C([H])=O";
const GEOMETRY: [[f64; 3]; 7] = [
    [-0.036, 0.101, 0.002],
    [0.0, 0.0, 0.0],
    [-0.037, -0.052, 0.088],
    [-0.034, -0.049, -0.090],
    [0.151, 0.003, -0.004],
    [0.207, -0.092, 0.010],
    [0.214, 0.108, 0.001],
];

fn topology(instances: usize) -> Arc<Topology> {
    let mut molecule = kekule::smiles::to_molecules(ACETALDEHYDE)
        .unwrap()
        .remove(0);
    molecule.perceive().unwrap();
    let mut builder = TopologyBuilder::new();
    let definition = builder.add_molecule_definition(molecule).unwrap();
    for _ in 0..instances {
        builder.add_instance(definition).unwrap();
    }
    Arc::new(builder.build().unwrap())
}

/// Instances are offset along z so intermolecular pairs are evaluated at full strength.
fn structure(topology: &Arc<Topology>) -> Structure {
    let points = (0..topology.atom_count())
        .map(|i| {
            let [x, y, z] = GEOMETRY[i % 7];
            Point3::new(x, y + 0.01 * (i / 7) as f64, z + 0.42 * (i / 7) as f64)
        })
        .collect::<Vec<_>>();
    Structure::new(
        Arc::clone(topology),
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
    )
    .unwrap()
}

fn parameterize(structure: &Structure) -> UffParameters {
    kekule_uff::parameterize(structure.as_structure_view()).unwrap()
}

fn sub(a: Point3, b: Point3) -> [f64; 3] {
    [a.x - b.x, a.y - b.y, a.z - b.z]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// Independent UFF energy from the public parameterization, in the order
/// bonds, angles, torsions, inversions and van der Waals, using textbook
/// formulas: acos angles, the IUPAC signed dihedral, the out-of-plane angle
/// as an asin, and an explicit pair loop over all atoms.
fn reference_energy(p: &UffParameters, structure: &Structure) -> [f64; 5] {
    let x = |atom| structure.position(atom).unwrap().into_value();
    let mut e = [0.0; 5];
    for b in p.bonds() {
        let r = norm(sub(x(b.atoms()[0]), x(b.atoms()[1])));
        e[0] += 0.5 * b.k().into_value() * (r - b.length().into_value()).powi(2);
    }
    for a in p.angles() {
        let u = sub(x(a.atoms()[0]), x(a.atoms()[1]));
        let v = sub(x(a.atoms()[2]), x(a.atoms()[1]));
        let theta = (dot(u, v) / (norm(u) * norm(v))).acos();
        let theta0 = a.angle().into_value();
        let k = a.k().into_value();
        e[1] += match a.periodicity() {
            None => {
                let c2 = 1.0 / (4.0 * theta0.sin().powi(2));
                let c1 = -4.0 * c2 * theta0.cos();
                let c0 = c2 * (2.0 * theta0.cos().powi(2) + 1.0);
                k * (c0 + c1 * theta.cos() + c2 * (2.0 * theta).cos())
            }
            Some(1) => k * (1.0 + theta.cos()),
            Some(n) => {
                let n = f64::from(n);
                let penalty = if theta.cos() > 0.8660 {
                    4.184 * (-20.0 * (theta - theta0 + 0.25)).exp()
                } else {
                    0.0
                };
                k / (n * n) * (1.0 - (n * theta).cos()) + penalty
            }
        };
    }
    for t in p.torsions() {
        let [a, b, c, d] = t.atoms().map(x);
        let (b1, b2, b3) = (sub(b, a), sub(c, b), sub(d, c));
        let (n1, n2) = (cross(b1, b2), cross(b2, b3));
        let unit = b2.map(|v| v / norm(b2));
        let phi = dot(unit, cross(n1, n2)).atan2(dot(n1, n2));
        let n = f64::from(t.periodicity());
        e[2] += t.k().into_value() * (1.0 + (n * phi - t.phase().into_value()).cos());
    }
    for i in p.inversions() {
        let [a, center, c, d] = i.atoms().map(x);
        let normal = cross(sub(a, center), sub(c, center));
        let bond = sub(d, center);
        let omega = (dot(normal, bond) / (norm(normal) * norm(bond))).asin();
        let [c0, c1, c2] = i.coefficients();
        e[3] += i.k().into_value() * (c0 + c1 * omega.cos() + c2 * (2.0 * omega).cos());
    }
    let ids = p.topology().atom_ids();
    let types = p.atom_types();
    for i in 0..ids.len() {
        for j in i + 1..ids.len() {
            let pair = [ids[i], ids[j]];
            if p.excluded_pairs()
                .iter()
                .any(|excluded| *excluded == pair || *excluded == [pair[1], pair[0]])
            {
                continue;
            }
            let r = norm(sub(x(ids[i]), x(ids[j])));
            let xij = (types[i].vdw_distance().into_value() * types[j].vdw_distance().into_value())
                .sqrt();
            let dij =
                (types[i].vdw_depth().into_value() * types[j].vdw_depth().into_value()).sqrt();
            e[4] += dij * ((xij / r).powi(12) - 2.0 * (xij / r).powi(6));
        }
    }
    e
}

#[test]
fn energy_components_match_an_independent_uff_reference() {
    let topology = topology(2);
    let structure = structure(&topology);
    let parameters = parameterize(&structure);
    // The parameterization covers every term kind, so the comparison does.
    assert!(parameters
        .angles()
        .iter()
        .any(|a| a.periodicity().is_none()));
    assert!(parameters
        .angles()
        .iter()
        .any(|a| a.periodicity() == Some(3)));
    assert_eq!(parameters.torsions().len(), 2 * 6);
    assert_eq!(parameters.inversions().len(), 2 * 3);
    let energy = MmPotential::new(parameters.to_mm_system().unwrap())
        .energy(structure.as_structure_view())
        .unwrap();
    let reference = reference_energy(&parameters, &structure);
    let keys = [
        ComponentKey::BONDS,
        ComponentKey::ANGLES,
        ComponentKey::PROPER_TORSIONS,
        ComponentKey::IMPROPER_TORSIONS,
        ComponentKey::VAN_DER_WAALS,
    ];
    assert_eq!(
        energy
            .components()
            .iter()
            .map(|c| c.key().clone())
            .collect::<Vec<_>>(),
        keys
    );
    for (key, expected) in keys.iter().zip(reference) {
        let actual = energy.component(key).unwrap().into_value();
        assert!(
            (actual - expected).abs() <= 1e-10 * (1.0 + expected.abs()),
            "{key:?}: {actual} != {expected}"
        );
        assert!(actual != 0.0, "{key:?} contributes nothing");
    }
    assert_eq!(energy.component(&ComponentKey::ELECTROSTATICS), None);
}

#[test]
fn gradient_differentiates_energy_and_components_add_up() {
    let topology = topology(2);
    let structure = structure(&topology);
    let potential = MmPotential::new(parameterize(&structure).to_mm_system().unwrap());
    let evaluation = potential.evaluate(structure.as_structure_view()).unwrap();
    let gradient = evaluation.gradient().into_value();
    let points = structure.positions().values().into_value().to_vec();
    let energy_at = |points: &[Point3]| {
        let mut moved = structure.clone();
        moved
            .geometry_mut()
            .set_positions(Quantity::new(points, NANOMETER))
            .unwrap();
        potential
            .energy(moved.as_structure_view())
            .unwrap()
            .total()
            .into_value()
    };
    for atom in 0..points.len() {
        for axis in 0..3 {
            let estimate = |h: f64| {
                let shift = |sign: f64| {
                    let mut moved = points.clone();
                    let p = &mut moved[atom];
                    *[&mut p.x, &mut p.y, &mut p.z][axis] += sign * h;
                    energy_at(&moved)
                };
                (shift(1.0) - shift(-1.0)) / (2.0 * h)
            };
            let numerical = (4.0 * estimate(5e-6) - estimate(1e-5)) / 3.0;
            let g = gradient[atom];
            let analytic = [g.x, g.y, g.z][axis];
            assert!(
                (analytic - numerical).abs() <= 1e-5 * (1.0 + numerical.abs()),
                "atom {atom} axis {axis}: {analytic} != {numerical}"
            );
        }
    }

    let components = potential
        .evaluate_components(structure.as_structure_view())
        .unwrap();
    for (atom, total) in gradient.iter().enumerate() {
        let sum = components.iter().fold(Vector3::zero(), |sum, c| {
            let g = c.gradient().value()[atom];
            Vector3::new(sum.x + g.x, sum.y + g.y, sum.z + g.z)
        });
        assert!((sum - *total).norm() < 1e-9);
    }
    for (component, reported) in components.iter().zip(evaluation.energy().components()) {
        assert_eq!(component.key(), reported.key());
        assert_eq!(component.energy(), reported.energy());
    }
}

#[test]
fn energy_is_rigid_motion_invariant_and_gradient_has_no_net_force() {
    let topology = topology(2);
    let structure = structure(&topology);
    let potential = MmPotential::new(parameterize(&structure).to_mm_system().unwrap());
    let reference = potential.evaluate(structure.as_structure_view()).unwrap();
    let net = reference
        .gradient()
        .into_value()
        .iter()
        .fold([0.0; 3], |n, g| [n[0] + g.x, n[1] + g.y, n[2] + g.z]);
    assert!(norm(net) < 1e-9, "net gradient {net:?}");

    let (c, s) = (0.3_f64.cos(), 0.3_f64.sin());
    let moved = structure
        .positions()
        .values()
        .into_value()
        .iter()
        .map(|p| Point3::new(c * p.x - s * p.y + 1.7, s * p.x + c * p.y - 0.4, p.z + 2.2))
        .collect::<Vec<_>>();
    let mut transformed = structure.clone();
    transformed
        .geometry_mut()
        .set_positions(Quantity::new(moved, NANOMETER))
        .unwrap();
    let total = |m: &Structure| {
        potential
            .energy(m.as_structure_view())
            .unwrap()
            .total()
            .into_value()
    };
    assert!(
        (total(&transformed) - total(&structure)).abs() < 1e-10 * total(&structure).abs().max(1.0)
    );
}

#[test]
fn potential_binds_its_layout_and_rejects_periodic_cells() {
    let topology = topology(1);
    let structure = structure(&topology);
    let potential = MmPotential::new(parameterize(&structure).to_mm_system().unwrap());
    assert!(Arc::ptr_eq(&potential.shared_topology(), &topology));
    let other = self::structure(&self::topology(1));
    assert_eq!(
        potential.energy(other.as_structure_view()),
        Err(EvaluationError::TopologyMismatch(
            TopologyMismatch::Structure
        ))
    );
    let cell = PeriodicCell::orthorhombic(
        Quantity::new(Vector3::new(3.0, 3.0, 3.0), NANOMETER),
        [true; 3],
    )
    .unwrap();
    let mut periodic = structure.clone();
    periodic.geometry_mut().set_cell(Some(cell));
    assert_eq!(
        potential.evaluate(periodic.as_structure_view()),
        Err(EvaluationError::UnsupportedPeriodicCell)
    );
}

#[test]
fn singular_coordinates_name_the_qualified_atoms() {
    let topology = topology(2);
    let mut structure = structure(&topology);
    let potential = MmPotential::new(parameterize(&structure).to_mm_system().unwrap());
    let ids = structure.topology().atom_ids().to_vec();
    // Place one instance's oxygen onto the other instance's methyl carbon.
    let carbon = structure.position(ids[1]).unwrap();
    structure.set_position(ids[13], carbon).unwrap();
    let expected = Err(EvaluationError::InvalidGeometry {
        term: TermKey::NONBONDED_PAIR,
        atoms: vec![ids[1], ids[13]],
        kind: SingularGeometry::CoincidentAtoms,
    });
    assert_eq!(potential.energy(structure.as_structure_view()), expected);
    assert_eq!(
        potential
            .evaluate(structure.as_structure_view())
            .map(|evaluation| evaluation.into_energy()),
        expected
    );
    assert_eq!(
        potential.evaluate_into(structure.as_structure_view(), &mut Workspace::new()),
        expected
    );
    // Folding the carbonyl carbon's substituents onto a line leaves its
    // out-of-plane angles undefined.
    let mut flat = self::structure(&topology);
    let [c, o] = [4, 6].map(|i| flat.position(ids[i]).unwrap().into_value());
    let along = c + (c - o);
    flat.set_position(ids[5], Quantity::new(along, NANOMETER))
        .unwrap();
    let error = potential.energy(flat.as_structure_view()).unwrap_err();
    let mut workspace = Workspace::new();
    assert_eq!(
        potential.evaluate_into(flat.as_structure_view(), &mut workspace),
        Err(error.clone())
    );
    assert_eq!(
        potential.evaluate(flat.as_structure_view()).unwrap_err(),
        error
    );
    assert!(
        matches!(
            &error,
            EvaluationError::InvalidGeometry {
                term,
                kind: SingularGeometry::DegenerateOutOfPlane,
                ..
            } if *term == TermKey::INVERSION
        ),
        "{error:?}"
    );
}

#[test]
fn minimization_relaxes_bonds_toward_their_rest_lengths() {
    let topology = topology(1);
    let structure = structure(&topology);
    let parameters = parameterize(&structure);
    let potential = MmPotential::new(parameters.to_mm_system().unwrap());
    let options = MinimizeOptions::default()
        .with_gradient_tolerance(Quantity::new(1e-3, KILOJOULE_PER_MOLE_PER_NANOMETER))
        .unwrap()
        .with_max_iterations(5_000);
    let result = minimize(&potential, structure.as_structure_view(), &options).unwrap();
    assert_eq!(result.status(), MinimizationStatus::Converged);
    assert!(
        result.final_evaluation().energy().total().into_value()
            < result.initial_energy().total().into_value()
    );
    let minimized = result.to_structure(structure.as_structure_view()).unwrap();
    for b in parameters.bonds() {
        let r = norm(sub(
            minimized.position(b.atoms()[0]).unwrap().into_value(),
            minimized.position(b.atoms()[1]).unwrap().into_value(),
        ));
        assert!(
            (r - b.length().into_value()).abs() < 0.002,
            "bond length {r}"
        );
    }
}

#[test]
fn evaluate_into_reuses_a_workspace_and_matches_evaluate() {
    let topology = topology(2);
    let structure = structure(&topology);
    let potential = MmPotential::new(parameterize(&structure).to_mm_system().unwrap());
    assert_eq!(
        potential.component_keys(),
        [
            ComponentKey::BONDS,
            ComponentKey::ANGLES,
            ComponentKey::PROPER_TORSIONS,
            ComponentKey::IMPROPER_TORSIONS,
            ComponentKey::VAN_DER_WAALS,
        ]
    );
    let capabilities = potential.capabilities();
    assert!(capabilities.cheap_energy() && !capabilities.periodic_cells());

    let other_topology = self::topology(1);
    let other = self::structure(&other_topology);
    let other_potential = MmPotential::new(parameterize(&other).to_mm_system().unwrap());
    let mut displaced = structure.clone();
    let ids = displaced.topology().atom_ids().to_vec();
    let shifted =
        displaced.position(ids[4]).unwrap().into_value() + Vector3::new(0.01, -0.02, 0.005);
    displaced
        .set_position(ids[4], Quantity::new(shifted, NANOMETER))
        .unwrap();
    // One workspace serves both potentials and every structure, in any order.
    let mut workspace = Workspace::new();
    for (potential, structure) in [
        (&potential, &structure),
        (&other_potential, &other),
        (&potential, &displaced),
        (&potential, &structure),
    ] {
        let view = structure.as_structure_view();
        let evaluation = potential.evaluate(view).unwrap();
        let energy = potential.evaluate_into(view, &mut workspace).unwrap();
        assert_eq!(&energy, evaluation.energy());
        assert_eq!(workspace.gradient(), evaluation.gradient());
        assert_eq!(energy, potential.energy(view).unwrap());
    }
    // Failures are those of `evaluate`.
    let mut periodic = structure.clone();
    periodic.geometry_mut().set_cell(Some(
        PeriodicCell::orthorhombic(
            Quantity::new(Vector3::new(3.0, 3.0, 3.0), NANOMETER),
            [true; 3],
        )
        .unwrap(),
    ));
    assert_eq!(
        potential.evaluate_into(periodic.as_structure_view(), &mut workspace),
        Err(EvaluationError::UnsupportedPeriodicCell)
    );
    assert_eq!(
        potential.evaluate_into(other.as_structure_view(), &mut workspace),
        Err(EvaluationError::TopologyMismatch(
            TopologyMismatch::Structure
        ))
    );
}

#[test]
fn potentials_are_shareable_trait_objects() {
    fn assert_send_sync<T: Send + Sync>() {}
    assert_send_sync::<MmPotential>();
    let topology = topology(1);
    let structure = structure(&topology);
    let potential: Box<dyn Potential> = Box::new(MmPotential::new(
        parameterize(&structure).to_mm_system().unwrap(),
    ));
    let view: StructureView<'_> = structure.as_structure_view();
    let result = minimize(potential.as_ref(), view, &MinimizeOptions::default()).unwrap();
    assert!(result.iterations() > 0);
}

/// Zinc, which UFF types and Gasteiger has no parameters for.
#[test]
fn eeq_graph_charges_add_electrostatics_where_gasteiger_has_no_parameters() {
    use kekule::charges::{self, EeqGraph, Gasteiger};

    let topology = kekule::smiles::to_topology("Cl[Zn]Cl.Cl[Zn]Cl").unwrap();
    assert!(charges::assign(&Gasteiger::default(), Arc::clone(&topology)).is_err());
    let points = [0.0, 0.4]
        .iter()
        .flat_map(|&y| [-0.207, 0.0, 0.207].map(|x| Point3::new(x + y / 2.0, y, 0.0)))
        .collect::<Vec<_>>();
    let positions = Positions::new(Quantity::new(points, NANOMETER)).unwrap();
    let structure = Structure::new(topology, positions).unwrap();
    let view = structure.as_structure_view();

    let q = charges::assign(&EeqGraph, structure.shared_topology()).unwrap();
    let system = kekule_uff::parameterize(view)
        .unwrap()
        .to_mm_system()
        .unwrap()
        .with_electrostatics(q.to_quantity())
        .unwrap();
    let energy = MmPotential::new(system).energy(view).unwrap();
    // Each zinc lies nearest a chlorine of the other molecule.
    let coulomb = energy.component(&ComponentKey::ELECTROSTATICS).unwrap();
    assert!(coulomb.into_value() < 0.0);
}

#[test]
fn gasteiger_charges_add_coulomb_over_every_pair_but_the_excluded() {
    use kekule::charges::{self, Gasteiger};

    // The Coulomb constant in kJ nm / (mol e^2), as CODATA 2018 gives it.
    const COULOMB: f64 = 138.935_457_644_381_98;
    let topology = topology(2);
    let structure = structure(&topology);
    let parameters = parameterize(&structure);
    let q = charges::assign(&Gasteiger::default(), Arc::clone(&topology)).unwrap();
    let plain = parameters.to_mm_system().unwrap();
    let system = plain.clone().with_electrostatics(q.to_quantity()).unwrap();
    assert_eq!(system.exclusions(), plain.exclusions());
    assert!(system.scaled_pairs().is_empty());
    let potential = MmPotential::new(system.clone());
    assert_eq!(potential.component_keys().len(), 6);
    let energy = potential.energy(structure.as_structure_view()).unwrap();

    let excluded: std::collections::BTreeSet<_> = system
        .exclusions()
        .iter()
        .map(|pair| (pair[0].index(), pair[1].index()))
        .collect();
    let points = structure.positions().values().into_value();
    let q = q.charges().into_value();
    let mut expected = 0.0;
    let mut pairs = 0;
    for i in 0..topology.atom_count() {
        for j in i + 1..topology.atom_count() {
            if excluded.contains(&(i, j)) {
                continue;
            }
            pairs += 1;
            expected += COULOMB * q[i] * q[j] / norm(sub(points[i], points[j]));
        }
    }
    // Each acetaldehyde has 21 pairs, of which 6 bonds and 9 angles are
    // excluded, and the two instances share 49 pairs.
    assert_eq!(pairs, 2 * (21 - 15) + 49);
    let actual = energy
        .component(&ComponentKey::ELECTROSTATICS)
        .unwrap()
        .into_value();
    assert!((actual - expected).abs() < 1e-10, "{actual} != {expected}");
    // The other components are those of the system without charges.
    let neutral = MmPotential::new(plain)
        .energy(structure.as_structure_view())
        .unwrap();
    for key in &potential.component_keys()[..5] {
        assert_eq!(energy.component(key), neutral.component(key));
    }
}

#[test]
fn van_der_waals_pairs_end_at_ten_minimum_distances() {
    // Two hydrogen molecules side by side; UFF's H_ minimum distance is
    // 0.2886 nm, so pairs interact up to 2.886 nm.
    let mut molecule = kekule::smiles::to_molecules("[H][H]").unwrap().remove(0);
    molecule.perceive().unwrap();
    let mut builder = TopologyBuilder::new();
    let definition = builder.add_molecule_definition(molecule).unwrap();
    builder.add_instance(definition).unwrap();
    builder.add_instance(definition).unwrap();
    let topology = Arc::new(builder.build().unwrap());
    let vdw = |separation: f64| {
        let points = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 0.074, 0.0),
            Point3::new(separation, 0.0, 0.0),
            Point3::new(separation, 0.074, 0.0),
        ];
        let structure = Structure::new(
            Arc::clone(&topology),
            Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
        )
        .unwrap();
        let potential = MmPotential::new(parameterize(&structure).to_mm_system().unwrap());
        let components = potential
            .evaluate_components(structure.as_structure_view())
            .unwrap();
        let vdw = components
            .iter()
            .find(|c| *c.key() == ComponentKey::VAN_DER_WAALS)
            .unwrap();
        (vdw.energy().into_value(), vdw.gradient().value()[2].norm())
    };
    // Within the cutoff all four pairs attract weakly.
    let (inside, gradient) = vdw(2.8);
    assert!(inside < 0.0 && inside > -1e-5, "{inside}");
    assert!(gradient > 0.0);
    // The parallel pairs at 2.8855 nm interact; the diagonal pairs, 0.95 pm
    // longer, do not.
    let (straddling, _) = vdw(2.8855);
    let (x, d) = (0.2886_f64, 0.044 * 4.184);
    let pair = d * ((x / 2.8855_f64).powi(12) - 2.0 * (x / 2.8855_f64).powi(6));
    assert!(
        (straddling - 2.0 * pair).abs() < 1e-15,
        "{straddling} != {}",
        2.0 * pair
    );
    assert_eq!(vdw(2.9), (0.0, 0.0));
}

/// Molecules from SMILES with hydrogens added, one instance each, the heavy
/// atoms at `heavy` (nm, in SMILES order) and each hydrogen tetrahedrally
/// 0.11 nm from its atom, minimized under UFF.
fn minimized(molecules: &[(&str, &[[f64; 3]])]) -> (UffParameters, Structure) {
    let mut builder = TopologyBuilder::new();
    let mut coordinates = Vec::new();
    for &(text, heavy) in molecules {
        let mut molecule = kekule::smiles::to_molecules(text).unwrap().remove(0);
        molecule.perceive().unwrap();
        molecule.add_hydrogens(Default::default()).unwrap();
        let mut points: Vec<[f64; 3]> = heavy.to_vec();
        let mut placed = vec![0; molecule.atom_count()];
        for atom in molecule.atom_ids().skip(heavy.len()) {
            let parent = molecule.neighbors(atom).unwrap().next().unwrap();
            let origin = points[parent.index()];
            // Away from the parent's heavy neighbors.
            let mut axis = [0.0; 3];
            for other in molecule.neighbors(parent).unwrap() {
                if other.index() < heavy.len() {
                    let d = sub3(points[other.index()], origin);
                    axis = [0, 1, 2].map(|i| axis[i] + d[i] / norm(d));
                }
            }
            let u = if norm(axis) > 0.0 {
                axis.map(|v| v / norm(axis))
            } else {
                [0.0, 0.0, 1.0]
            };
            let helper = if u[0].abs() < 0.9 {
                [1.0, 0.0, 0.0]
            } else {
                [0.0, 1.0, 0.0]
            };
            let p1 = cross(u, helper).map(|v| v / norm(cross(u, helper)));
            let p2 = cross(u, p1);
            let phi = 2.0 * std::f64::consts::PI / 3.0 * f64::from(placed[parent.index()]);
            placed[parent.index()] += 1;
            let s = 8.0_f64.sqrt() / 3.0;
            let direction =
                [0, 1, 2].map(|i| -u[i] / 3.0 + s * (phi.cos() * p1[i] + phi.sin() * p2[i]));
            points.push([0, 1, 2].map(|i| origin[i] + 0.11 * direction[i]));
        }
        coordinates.push(points);
        let definition = builder.add_molecule_definition(molecule).unwrap();
        builder.add_instance(definition).unwrap();
    }
    let topology = Arc::new(builder.build().unwrap());
    let points = topology
        .atom_ids()
        .iter()
        .map(|atom| {
            let [x, y, z] = coordinates[atom.instance().index()][atom.atom().index()];
            Point3::new(x, y, z)
        })
        .collect::<Vec<_>>();
    let structure = Structure::new(
        topology,
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
    )
    .unwrap();
    let parameters = parameterize(&structure);
    let potential = MmPotential::new(parameters.to_mm_system().unwrap());
    let options = MinimizeOptions::default()
        .with_gradient_tolerance(Quantity::new(1e-3, KILOJOULE_PER_MOLE_PER_NANOMETER))
        .unwrap()
        .with_max_iterations(5_000);
    let result = minimize(&potential, structure.as_structure_view(), &options).unwrap();
    assert_eq!(result.status(), MinimizationStatus::Converged);
    assert!(
        result.final_evaluation().energy().total().into_value()
            < result.initial_energy().total().into_value()
    );
    let minimized = result.to_structure(structure.as_structure_view()).unwrap();
    (parameters, minimized)
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// The angle at the second atom, in degrees.
fn degrees(structure: &Structure, atoms: [kekule::topology::InstanceAtomId; 3]) -> f64 {
    let [a, b, c] = atoms.map(|atom| structure.position(atom).unwrap().into_value());
    let (u, v) = (sub(a, b), sub(c, b));
    (dot(u, v) / (norm(u) * norm(v)))
        .clamp(-1.0, 1.0)
        .acos()
        .to_degrees()
}

#[test]
fn approximated_centers_minimize_to_the_geometry_of_their_hybridization() {
    // Dimethylzinc bent to 156 degrees straightens: zinc is sp, and its
    // approximated row keeps the linear angle form.
    let (parameters, structure) = minimized(&[(
        "C[Zn]C",
        &[[-0.19, 0.0, 0.0], [0.0, 0.04, 0.0], [0.19, 0.0, 0.0]],
    )]);
    let ids = parameters.topology().atom_ids();
    assert_eq!(parameters.approximated_atoms(), [ids[1]]);
    let angle = degrees(&structure, [ids[0], ids[1], ids[2]]);
    assert!(angle > 178.0, "C-Zn-C {angle}");

    // A distorted SF6 becomes octahedral.
    let (parameters, structure) = minimized(&[(
        "FS(F)(F)(F)(F)F",
        &[
            [0.158, 0.02, 0.0],
            [0.0, 0.0, 0.0],
            [-0.15, 0.0, 0.03],
            [0.01, 0.155, 0.0],
            [0.0, -0.16, 0.02],
            [0.02, 0.0, 0.157],
            [-0.03, 0.01, -0.155],
        ],
    )]);
    let ids = parameters.topology().atom_ids();
    assert_eq!(parameters.approximated_atoms(), [ids[1]]);
    let fluorines = [0, 2, 3, 4, 5, 6];
    let (mut right, mut straight) = (0, 0);
    for (n, &a) in fluorines.iter().enumerate() {
        for &c in &fluorines[n + 1..] {
            let angle = degrees(&structure, [ids[a], ids[1], ids[c]]);
            if (angle - 90.0).abs() < 2.0 {
                right += 1;
            } else if angle > 178.0 {
                straight += 1;
            } else {
                panic!("F-S-F {angle}");
            }
        }
    }
    assert_eq!([right, straight], [12, 3]);
}

#[test]
fn a_ligand_beside_a_free_ion_minimizes() {
    let (parameters, _) = minimized(&[
        (
            "CC(=O)[O-]",
            &[
                [0.0, 0.0, 0.0],
                [0.15, 0.0, 0.0],
                [0.22, 0.11, 0.0],
                [0.22, -0.11, 0.0],
            ],
        ),
        ("[Zn+2]", &[[0.4, -0.25, 0.0]]),
    ]);
    assert_eq!(parameters.atom_types().last().unwrap().label(), "Zn3+2");
    assert_eq!(parameters.approximated_atoms(), []);
}

#[test]
fn lowering_keeps_the_order_of_every_term_list() {
    use kekule::topology::{InstanceAtomId, TopologyAtomIndex};
    use kekule_mm::{CosineAngleForm, SigmaMixing, VdwCutoff};

    let topology = topology(2);
    let structure = structure(&topology);
    let parameters = parameterize(&structure);
    let system = parameters.to_mm_system().unwrap();
    let dense = |atoms: &[InstanceAtomId]| -> Vec<TopologyAtomIndex> {
        atoms
            .iter()
            .map(|&atom| topology.atom_index(atom).unwrap())
            .collect()
    };
    assert!(Arc::ptr_eq(&system.shared_topology(), &topology));

    assert_eq!(system.bonds().len(), parameters.bonds().len());
    for (lowered, bond) in system.bonds().iter().zip(parameters.bonds()) {
        assert_eq!(lowered.atoms().to_vec(), dense(&bond.atoms()));
        assert_eq!(lowered.k(), bond.k());
        assert_eq!(lowered.length(), bond.length());
    }
    assert!(system.harmonic_angles().is_empty());
    assert_eq!(system.cosine_angles().len(), parameters.angles().len());
    for (lowered, angle) in system.cosine_angles().iter().zip(parameters.angles()) {
        assert_eq!(lowered.atoms().to_vec(), dense(&angle.atoms()));
        assert_eq!(lowered.k(), angle.k());
        match (lowered.form(), angle.periodicity()) {
            (CosineAngleForm::Periodic { n, theta0 }, Some(periodicity)) => {
                assert_eq!(n, periodicity);
                assert_eq!(theta0, angle.angle());
            }
            (CosineAngleForm::General { coefficients }, None) => {
                // The form has its minimum at the natural angle.
                let theta0 = angle.angle().into_value();
                let [c0, c1, c2] = coefficients;
                let slope = -c1 * theta0.sin() - 2.0 * c2 * (2.0 * theta0).sin();
                assert!(slope.abs() < 1e-9 * (1.0 + c0.abs()), "{slope}");
            }
            (form, periodicity) => panic!("{form:?} lowered from {periodicity:?}"),
        }
    }
    assert_eq!(system.proper_torsions().len(), parameters.torsions().len());
    for (lowered, torsion) in system.proper_torsions().iter().zip(parameters.torsions()) {
        assert_eq!(lowered.atoms().to_vec(), dense(&torsion.atoms()));
        let [term] = lowered.terms() else {
            panic!("a UFF torsion lowers to one Fourier term");
        };
        assert_eq!(term.k(), torsion.k());
        assert_eq!(term.periodicity(), u32::from(torsion.periodicity()));
        assert_eq!(term.phase(), torsion.phase());
    }
    assert!(system.improper_torsions().is_empty());
    assert_eq!(system.inversions().len(), parameters.inversions().len());
    for (lowered, inversion) in system.inversions().iter().zip(parameters.inversions()) {
        assert_eq!(lowered.atoms().to_vec(), dense(&inversion.atoms()));
        assert_eq!(lowered.k(), inversion.k());
        assert_eq!(lowered.coefficients(), inversion.coefficients());
    }

    // The exclusions are the excluded pairs sorted by dense index, duplicates
    // removed.
    let mut expected = parameters
        .excluded_pairs()
        .iter()
        .map(|pair| {
            let mut pair = dense(pair);
            pair.sort_unstable();
            pair
        })
        .collect::<Vec<_>>();
    expected.sort_unstable();
    expected.dedup();
    let lowered = system
        .exclusions()
        .iter()
        .map(|pair| pair.to_vec())
        .collect::<Vec<_>>();
    assert_eq!(lowered, expected);
    assert!(system.scaled_pairs().is_empty());
    assert!(system.constraints().is_empty());
    assert_eq!(system.sigma_mixing(), Some(SigmaMixing::Geometric));
    assert!(
        matches!(system.vdw_cutoff(), VdwCutoff::SigmaMultiple(m) if (m - 11.2246).abs() < 1e-4)
    );
    let sigma = system.sigma().unwrap().into_value();
    let epsilon = system.epsilon().unwrap().into_value();
    for ((s, e), kind) in sigma.iter().zip(epsilon).zip(parameters.atom_types()) {
        let minimum = kind.vdw_distance().into_value();
        assert!((s * 2f64.powf(1.0 / 6.0) - minimum).abs() < 1e-15);
        assert_eq!(*e, kind.vdw_depth().into_value());
    }
    // No charges, so no electrostatics: UFF keeps five components.
    assert!(system.charges().is_none());
    assert_eq!(MmPotential::new(system.clone()).component_keys().len(), 5);
    let masses = system.masses().unwrap().into_value();
    assert_eq!(masses.len(), topology.atom_count());
    assert!((masses[1] - 12.011).abs() < 1e-3, "carbon {}", masses[1]);
}

/// Points at `length` nm from a center at the origin along `directions`, the
/// center second, as SMILES such as `FP(F)F` order it, each displaced by a few
/// hundredths of a nanometre.
fn distorted(length: f64, directions: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let mut points: Vec<[f64; 3]> = directions
        .iter()
        .enumerate()
        .map(|(n, &d)| {
            let shift = |i: usize| 0.025 * (1.7 * n as f64 + 2.3 * i as f64 + 0.4).sin();
            [0, 1, 2].map(|i| length * d[i] / norm(d) + shift(i))
        })
        .collect();
    points.insert(1, [0.0; 3]);
    points
}

/// The sorted angles at atom 1 between atoms 0 and 2 to `neighbors`.
fn angles_at_center(structure: &Structure, neighbors: usize) -> Vec<f64> {
    let ids = structure.topology().atom_ids();
    let ends: Vec<_> = (0..=neighbors).filter(|&n| n != 1).collect();
    let mut angles = Vec::new();
    for (n, &a) in ends.iter().enumerate() {
        for &c in &ends[n + 1..] {
            angles.push(degrees(structure, [ids[a], ids[1], ids[c]]));
        }
    }
    angles.sort_by(f64::total_cmp);
    angles
}

#[test]
fn substituents_that_almost_coincide_separate() {
    // Hexachloroplatinate with two ligands 25 degrees apart.
    let direction = |degrees: f64| {
        let (sin, cos) = degrees.to_radians().sin_cos();
        [cos, sin, 0.01]
    };
    let octahedral = distorted(
        0.2,
        &[
            direction(0.0),
            direction(25.0),
            direction(180.0),
            direction(270.0),
            [0.0, 0.1, 1.0],
            [0.0, 0.1, -1.0],
        ],
    );
    let (_, structure) = minimized(&[("Cl[Pt-2](Cl)(Cl)(Cl)(Cl)Cl", &octahedral)]);
    let angles = angles_at_center(&structure, 6);
    assert!((angles[0] - 90.0).abs() < 2.0, "{angles:?}");
}

#[test]
fn coordination_centers_minimize_to_their_known_shapes() {
    let x = [1.0, 0.0, 0.0];
    let y = [0.0, 1.0, 0.0];
    let z = [0.0, 0.0, 1.0];
    let back = |v: [f64; 3]| v.map(|c| -c);
    let square = [x, y, back(x), back(y)];
    let tetrahedron = [
        [1.0, 1.0, 1.0],
        [1.0, -1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
    ];
    let octahedron = [x, y, z, back(x), back(y), back(z)];
    let see_saw = [z, back(z), x, [-0.5, 0.87, 0.0]];
    let flat = [90.0, 90.0, 90.0, 90.0, 180.0, 180.0];
    let straight = [&[90.0; 12][..], &[180.0; 3][..]].concat();
    // SMILES, directions of the distorted start, and the expected angles.
    type Case<'a> = (&'a str, &'a [[f64; 3]], &'a [f64]);
    let cases: [Case; 13] = [
        ("Cl[Pt-2](Cl)(Cl)Cl", &square, &flat),
        ("Cl[Au-](Cl)(Cl)Cl", &square, &flat),
        // Even from a tetrahedral start.
        ("Cl[Pd-2](Cl)(Cl)Cl", &tetrahedron, &flat),
        ("F[Xe](F)(F)F", &square, &flat),
        ("Cl[Pt-2](Cl)(Cl)(Cl)(Cl)Cl", &octahedron, &straight),
        ("O=[Os](=O)(=O)=O", &tetrahedron, &[109.47; 6]),
        ("[O-][Mn](=O)(=O)=O", &tetrahedron, &[109.47; 6]),
        ("O=Cl(=O)(=O)[O-]", &tetrahedron, &[109.47; 6]),
        ("Cl[Au-]Cl", &[x, [-1.0, 0.4, 0.0]], &[180.0]),
        ("F[Xe]F", &[x, [-1.0, 0.4, 0.0]], &[180.0]),
        ("ClI(Cl)Cl", &[z, back(z), x], &[90.0, 90.0, 180.0]),
        (
            "FS(F)(F)F",
            &see_saw,
            &[90.0, 90.0, 90.0, 90.0, 120.0, 180.0],
        ),
        // The hydride's angle; the methyl groups are free.
        ("Cl[Bi](Cl)Cl", &[x, y, z], &[90.0; 3]),
    ];
    for (smiles, directions, expected) in cases {
        let points = distorted(0.2, directions);
        let (_, structure) = minimized(&[(smiles, &points)]);
        let angles = angles_at_center(&structure, directions.len());
        assert_eq!(angles.len(), expected.len(), "{smiles}");
        for (angle, expected) in angles.iter().zip(expected) {
            assert!((angle - expected).abs() < 2.0, "{smiles}: {angles:?}");
        }
    }
}
