//! OpenFF energies and gradients of the lowered molecular-mechanics system
//! against an independent SMIRNOFF reference, the lowering's order contract,
//! layout binding, evaluation of every structure view, and minimization with
//! and without fixed atoms.

use std::sync::Arc;

use kekule::diagnostics::{Countable, LengthMismatch, TopologyMismatch};
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::molecule::Molecule;
use kekule::structure::{Geometry, Order, StructureSet, TimeAxis};
use kekule::structure::{Positions, Structure, StructureView};
use kekule::topology::{AtomSelection, Topology};
use kekule::traj::FrameBuffer;
use kekule::units::{Quantity, ELEMENTARY_CHARGE, NANOMETER};
use kekule_mm::openff::{ForceField, OpenffConversionError, ParameterizedTopology, VdwMethod};
use kekule_mm::{MmPotential, MmSystemError};
use kekule_potentials::{
    minimize, ComponentKey, EvaluationError, MinimizationScope, MinimizationStatus,
    MinimizeOptions, Potential, SingularGeometry, TermKey, Workspace,
};

// Deliberately simple, distinct numbers make every handler visible in the
// energy; the reference below recomputes it independently of the kernels.
const TOY: &str = r#"<SMIRNOFF version="0.3" aromaticity_model="OEAroModel_MDL">
<Bonds version="0.4"><Bond smirks="[*:1]~[*:2]" id="b" length="0.11*nanometer" k="200000*kilojoule_per_mole/nanometer**2"/></Bonds>
<Angles version="0.3"><Angle smirks="[*:1]~[*:2]~[*:3]" id="a" angle="110*degree" k="150*kilojoule_per_mole/radian**2"/></Angles>
<ProperTorsions version="0.4"><Proper smirks="[*:1]~[*:2]~[*:3]~[*:4]" id="t" periodicity1="3" phase1="0*degree" k1="1.5*kilojoule_per_mole" periodicity2="1" phase2="45*degree" k2="0.4*kilojoule_per_mole" idivf2="1"/></ProperTorsions>
<ImproperTorsions version="0.3"><Improper smirks="[*:1]~[#6X3:2](~[*:3])~[*:4]" id="i" periodicity1="2" phase1="180*degree" k1="4.5*kilojoule_per_mole"/></ImproperTorsions>
<vdW version="0.4"><Atom smirks="[*:1]" id="v" sigma="0.3*nanometer" epsilon="0.2*kilojoule_per_mole"/><Atom smirks="[#1:1]" id="vh" sigma="0.25*nanometer" epsilon="0.05*kilojoule_per_mole"/></vdW>
<Electrostatics version="0.4" scale14="0.8333333333"/>
<LibraryCharges version="0.3">
<LibraryCharge smirks="[#1:1]" id="qh" charge1="0.1*elementary_charge"/>
<LibraryCharge smirks="[#6X4:1]" id="qc4" charge1="-0.3*elementary_charge"/>
<LibraryCharge smirks="[#6X3:1]" id="qc3" charge1="0.3*elementary_charge"/>
<LibraryCharge smirks="[#8:1]" id="qo" charge1="-0.4*elementary_charge"/>
</LibraryCharges>
</SMIRNOFF>"#;

/// Acetaldehyde with explicit hydrogens: H0 C1 H2 H3 C4 H5 O6.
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

fn acetaldehyde() -> Arc<Molecule> {
    let mut molecule = kekule::smiles::to_molecules(ACETALDEHYDE)
        .unwrap()
        .remove(0);
    molecule.perceive().unwrap();
    Arc::new(molecule)
}

fn topology(instances: usize) -> Arc<Topology> {
    Arc::new(Topology::from_molecules(vec![acetaldehyde(); instances]).unwrap())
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

fn parameterize(topology: &Arc<Topology>) -> ParameterizedTopology {
    ForceField::from_offxml(TOY)
        .unwrap()
        .parameterize(
            Arc::clone(topology),
            kekule_mm::openff::ChargeMethod::LibraryOnly,
        )
        .unwrap()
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

/// Independent SMIRNOFF energy from the public parameterization, using
/// textbook formulas: acos angles, the IUPAC/OpenMM signed dihedral
/// `atan2(b2_hat . (n1 x n2), n1 . n2)`, and an explicit pair loop that looks
/// exceptions up by atom identity.
fn reference_energy(p: &ParameterizedTopology, structure: &Structure) -> [f64; 6] {
    let x = |atom| structure.position(atom).unwrap().into_value();
    let mut e = [0.0; 6];
    for b in p.bonds() {
        let r = norm(sub(x(b.atoms()[0]), x(b.atoms()[1])));
        e[0] += 0.5 * b.parameter().k().value() * (r - b.parameter().length().value()).powi(2);
    }
    for a in p.angles() {
        let u = sub(x(a.atoms()[0]), x(a.atoms()[1]));
        let v = sub(x(a.atoms()[2]), x(a.atoms()[1]));
        let theta = (dot(u, v) / (norm(u) * norm(v))).acos();
        e[1] += 0.5 * a.parameter().k().value() * (theta - a.parameter().angle().value()).powi(2);
    }
    for (slot, torsions) in [(2, p.proper_torsions()), (3, p.improper_torsions())] {
        for t in torsions {
            let [a, b, c, d] = t.atoms().map(x);
            let (b1, b2, b3) = (sub(b, a), sub(c, b), sub(d, c));
            let (n1, n2) = (cross(b1, b2), cross(b2, b3));
            let phi = dot(cross(n1, n2), b2.map(|v| v / norm(b2))).atan2(dot(n1, n2));
            for term in t.parameter().terms() {
                e[slot] += term.k().value() / term.idivf()
                    * (1.0 + (f64::from(term.periodicity()) * phi - term.phase().value()).cos());
            }
        }
    }
    let ids = structure.topology().atom_ids();
    let charges = p.charges().value();
    for i in 0..ids.len() {
        for j in i + 1..ids.len() {
            let exception = p
                .pair_exceptions()
                .iter()
                .find(|e| e.atoms() == [ids[i], ids[j]] || e.atoms() == [ids[j], ids[i]]);
            let (vs, qs) =
                exception.map_or((1.0, 1.0), |e| (e.vdw_scale(), e.electrostatics_scale()));
            let r = norm(sub(x(ids[i]), x(ids[j])));
            let (a, b) = (&p.vdw()[i], &p.vdw()[j]);
            let sigma = (a.sigma().value() + b.sigma().value()) / 2.0;
            let epsilon = (a.epsilon().value() * b.epsilon().value()).sqrt();
            e[4] += vs * 4.0 * epsilon * ((sigma / r).powi(12) - (sigma / r).powi(6));
            e[5] += qs * 138.935_457_644_381_98 * charges[i] * charges[j] / r;
        }
    }
    e
}

#[test]
fn energy_components_match_an_independent_smirnoff_reference() {
    let topology = topology(2);
    let p = parameterize(&topology);
    assert!(!p.improper_torsions().is_empty() && !p.pair_exceptions().is_empty());
    let structure = structure(&topology);
    let potential = MmPotential::new(p.to_mm_system().unwrap());
    let energy = potential.energy(structure.as_structure_view()).unwrap();
    let expected = reference_energy(&p, &structure);
    let keys = [
        ComponentKey::BONDS,
        ComponentKey::ANGLES,
        ComponentKey::PROPER_TORSIONS,
        ComponentKey::IMPROPER_TORSIONS,
        ComponentKey::VAN_DER_WAALS,
        ComponentKey::ELECTROSTATICS,
    ];
    assert_eq!(
        energy
            .components()
            .iter()
            .map(|c| c.key().clone())
            .collect::<Vec<_>>(),
        keys
    );
    for (key, expected) in keys.iter().zip(expected) {
        let actual = energy.component(key).unwrap().into_value();
        assert!(expected != 0.0, "{key} must contribute");
        assert!(
            (actual - expected).abs() <= 1e-10 * (1.0 + expected.abs()),
            "{key}: {actual} != {expected}"
        );
    }
    let sum: f64 = expected.iter().sum();
    assert!((energy.total().into_value() - sum).abs() <= 1e-10 * (1.0 + sum.abs()));

    let evaluation = potential.evaluate(structure.as_structure_view()).unwrap();
    assert_eq!(evaluation.energy(), &energy);
    assert!(Arc::ptr_eq(&evaluation.shared_topology(), &topology));
}

#[test]
fn gradient_differentiates_energy_and_components_add_up() {
    let topology = topology(2);
    let potential = MmPotential::new(parameterize(&topology).to_mm_system().unwrap());
    let structure = structure(&topology);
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
        let mut sum = Vector3::zero();
        for c in &components {
            let g = c.gradient().value()[atom];
            sum = Vector3::new(sum.x + g.x, sum.y + g.y, sum.z + g.z);
        }
        assert!(
            norm(sub(
                Point3::new(sum.x, sum.y, sum.z),
                Point3::new(total.x, total.y, total.z)
            )) < 1e-9
        );
    }
    for (component, reported) in components.iter().zip(evaluation.energy().components()) {
        assert_eq!(component.key(), reported.key());
        assert_eq!(component.energy(), reported.energy());
    }
}

#[test]
fn energy_is_rigid_motion_invariant_and_gradient_has_no_net_force() {
    let topology = topology(2);
    let potential = MmPotential::new(parameterize(&topology).to_mm_system().unwrap());
    let structure = structure(&topology);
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
    let potential = MmPotential::new(parameterize(&topology).to_mm_system().unwrap());
    assert!(Arc::ptr_eq(&potential.shared_topology(), &topology));
    let structure = structure(&topology);
    // An independently published equal topology is a different layout.
    let other = self::structure(&self::topology(1));
    assert_eq!(
        potential.energy(other.as_structure_view()),
        Err(EvaluationError::TopologyMismatch(
            TopologyMismatch::Structure
        ))
    );
    // Reperception publishes a new snapshot of the same layout, so the
    // prepared potential evaluates both identically.
    let mut perceived = structure.clone();
    perceived.perceive().unwrap();
    let evaluation = potential.evaluate(perceived.as_structure_view()).unwrap();
    assert!(Arc::ptr_eq(
        &evaluation.shared_topology(),
        &perceived.shared_topology()
    ));
    assert_eq!(
        evaluation.energy().total(),
        potential
            .energy(structure.as_structure_view())
            .unwrap()
            .total()
    );

    let cell = PeriodicCell::orthorhombic(
        Quantity::new(Vector3::new(3.0, 3.0, 3.0), NANOMETER),
        [true; 3],
    )
    .unwrap();
    let mut periodic = structure.clone();
    periodic.geometry_mut().set_cell(Some(cell));
    assert_eq!(
        potential.energy(periodic.as_structure_view()),
        Err(EvaluationError::UnsupportedPeriodicCell)
    );
    let set = StructureSet::from_structures([periodic]).unwrap();
    assert_eq!(
        potential.evaluate(set.get(0).unwrap().as_structure_view()),
        Err(EvaluationError::UnsupportedPeriodicCell)
    );
}

#[test]
fn set_members_and_trajectory_frames_evaluate_like_structures() {
    let topology = topology(1);
    let potential = MmPotential::new(parameterize(&topology).to_mm_system().unwrap());
    let structure = structure(&topology);
    let expected = potential.evaluate(structure.as_structure_view()).unwrap();

    let set = StructureSet::from_structures([structure.clone()]).unwrap();
    assert_eq!(
        potential
            .evaluate(set.get(0).unwrap().as_structure_view())
            .unwrap(),
        expected
    );
    let frame = Geometry::new(structure.positions().clone());
    let mut trajectory = StructureSet::from_geometries(Arc::clone(&topology), [frame]).unwrap();
    trajectory
        .set_order(Some(Order::Time(TimeAxis::default())))
        .unwrap();
    assert_eq!(
        potential
            .evaluate(trajectory.get(0).unwrap().as_structure_view())
            .unwrap(),
        expected
    );
    let mut buffer = FrameBuffer::new(Arc::clone(&topology));
    buffer
        .geometry_mut()
        .set_positions(structure.positions().values())
        .unwrap();
    assert_eq!(
        potential.evaluate(buffer.as_structure_view()).unwrap(),
        expected
    );
}

#[test]
fn singular_coordinates_name_the_qualified_atoms() {
    let topology = topology(2);
    let potential = MmPotential::new(parameterize(&topology).to_mm_system().unwrap());
    let mut structure = structure(&topology);
    let ids = structure.topology().atom_ids().to_vec();
    // Place one instance's oxygen onto the other instance's methyl carbon.
    let carbon = structure.position(ids[1]).unwrap();
    structure.set_position(ids[13], carbon).unwrap();
    let expected = EvaluationError::InvalidGeometry {
        term: TermKey::NONBONDED_PAIR,
        atoms: vec![ids[1], ids[13]],
        kind: SingularGeometry::CoincidentAtoms,
    };
    assert_eq!(
        potential.energy(structure.as_structure_view()),
        Err(expected.clone())
    );
    assert_eq!(
        potential.evaluate(structure.as_structure_view()),
        Err(expected.clone())
    );
    assert_eq!(
        potential.evaluate_into(structure.as_structure_view(), &mut Workspace::new()),
        Err(expected)
    );
}

#[test]
fn replacement_charges_change_only_electrostatics() {
    let topology = topology(1);
    let p = parameterize(&topology);
    let structure = structure(&topology);
    let assigned = MmPotential::new(p.to_mm_system().unwrap());
    let neutral = MmPotential::new(
        p.to_mm_system()
            .unwrap()
            .with_charges(Quantity::new(vec![0.0; 7], ELEMENTARY_CHARGE))
            .unwrap(),
    );
    assert_eq!(neutral.system().charges().unwrap().into_value(), &[0.0; 7]);
    let (a, n) = (
        assigned.energy(structure.as_structure_view()).unwrap(),
        neutral.energy(structure.as_structure_view()).unwrap(),
    );
    for c in a.components() {
        let other = n.component(c.key()).unwrap();
        if *c.key() == ComponentKey::ELECTROSTATICS {
            assert_ne!(c.energy(), other);
            assert_eq!(other.into_value(), 0.0);
        } else {
            assert_eq!(c.energy(), other);
        }
    }
    assert!(matches!(
        p.to_mm_system()
            .unwrap()
            .with_charges(Quantity::new(vec![0.0; 6], ELEMENTARY_CHARGE)),
        Err(MmSystemError::ParameterCountMismatch(mismatch))
            if mismatch == LengthMismatch::new(Countable::PartialCharge, 7, 6)
    ));
    assert!(p
        .to_mm_system()
        .unwrap()
        .with_charges(Quantity::new(vec![0.0; 7], NANOMETER))
        .is_err());
}

#[test]
fn nonperiodic_vdw_cutoff_is_rejected_at_preparation() {
    let xml = TOY.replace(
        r#"<vdW version="0.4">"#,
        r#"<vdW version="0.4" nonperiodic_method="cutoff">"#,
    );
    let topology = topology(1);
    let p = ForceField::from_offxml(&xml)
        .unwrap()
        .parameterize(
            Arc::clone(&topology),
            kekule_mm::openff::ChargeMethod::LibraryOnly,
        )
        .unwrap();
    let error = p.to_mm_system().unwrap_err();
    assert_eq!(
        error,
        OpenffConversionError::UnsupportedVdwMethod(VdwMethod::Cutoff)
    );
    assert_eq!(
        error.to_string(),
        "The potential does not support the nonperiodic vdW method \"cutoff\". \
         It supports only \"no-cutoff\"."
    );
}

#[test]
fn minimization_reaches_a_stationary_point_without_changing_its_input() {
    let topology = topology(2);
    let potential = MmPotential::new(parameterize(&topology).to_mm_system().unwrap());
    let structure = structure(&topology);
    let original = structure.clone();
    let options = MinimizeOptions::default()
        .with_gradient_tolerance(Quantity::new(
            1e-3,
            kekule::units::KILOJOULE_PER_MOLE_PER_NANOMETER,
        ))
        .unwrap()
        .with_max_iterations(5_000);
    let result = minimize(&potential, structure.as_structure_view(), &options).unwrap();
    assert_eq!(result.status(), MinimizationStatus::Converged);
    assert_eq!(structure, original);
    let initial = result.initial_energy().total().into_value();
    let last = result.final_evaluation();
    assert!(last.energy().total().into_value() < initial);
    assert!(last.max_gradient_norm().into_value() <= 1e-3);

    let minimized = result.to_structure(structure.as_structure_view()).unwrap();
    assert!(Arc::ptr_eq(&minimized.shared_topology(), &topology));
    assert_eq!(minimized.positions(), result.positions());
    assert_eq!(
        &potential.evaluate(minimized.as_structure_view()).unwrap(),
        result.final_evaluation()
    );
    // Bonds relax to their 0.11 nm equilibrium within a small strain.
    for b in parameterize(&topology).bonds() {
        let r = norm(sub(
            minimized.position(b.atoms()[0]).unwrap().into_value(),
            minimized.position(b.atoms()[1]).unwrap().into_value(),
        ));
        assert!((r - 0.11).abs() < 0.01, "bond length {r}");
    }
    let unrelated = self::structure(&self::topology(2));
    assert!(result.to_structure(unrelated.as_structure_view()).is_err());
}

#[test]
fn a_molecule_relaxes_against_a_fixed_neighbour() {
    let topology = topology(2);
    let potential = MmPotential::new(parameterize(&topology).to_mm_system().unwrap());
    let structure = structure(&topology);
    // The second instance moves; the first stays fixed but still interacts.
    let moving = AtomSelection::from_predicate(Arc::clone(&topology), |atom| {
        atom.id().instance().index() == 1
    });
    let options = MinimizeOptions::default()
        .with_gradient_tolerance(Quantity::new(
            1e-3,
            kekule::units::KILOJOULE_PER_MOLE_PER_NANOMETER,
        ))
        .unwrap()
        .with_max_iterations(5_000);
    let scoped = options
        .clone()
        .with_scope(MinimizationScope::moving(moving.clone()));
    let result = minimize(&potential, structure.as_structure_view(), &scoped).unwrap();
    assert_eq!(result.status(), MinimizationStatus::Converged);
    assert!(result.max_gradient().into_value() <= 1e-3);
    let before = structure.positions().values().into_value();
    let after = result.positions().values().into_value();
    for (index, (a, b)) in before.iter().zip(after).enumerate() {
        if moving.contains(topology.atom_ids()[index]) {
            continue;
        }
        assert_eq!(
            [a.x, a.y, a.z].map(f64::to_bits),
            [b.x, b.y, b.z].map(f64::to_bits)
        );
    }
    // The moving atoms of the final evaluation are stationary; the fixed ones
    // carry the intermolecular forces.
    let minimized = result.to_structure(structure.as_structure_view()).unwrap();
    for atom in topology.atom_ids() {
        let gradient = result
            .final_evaluation()
            .gradient_for(minimized.as_structure_view(), *atom)
            .unwrap()
            .into_value()
            .norm();
        if moving.contains(*atom) {
            assert!(gradient <= 1e-3);
        }
    }
    assert!(result.final_evaluation().max_gradient_norm().into_value() > 1e-2);
    // Without its neighbour, the same molecule relaxes elsewhere.
    let alone = structure.subset(&moving).unwrap();
    let single = MmPotential::new(
        parameterize(&alone.shared_topology())
            .to_mm_system()
            .unwrap(),
    );
    let isolated = minimize(&single, alone.as_structure_view(), &options).unwrap();
    let shift = after[7..]
        .iter()
        .zip(isolated.positions().values().into_value())
        .map(|(a, b)| (*a - *b).norm())
        .fold(0.0, f64::max);
    assert!(shift > 1e-4, "neighbour changed nothing: {shift}");
}

#[test]
fn evaluate_into_reuses_a_workspace_and_matches_evaluate() {
    let topology = topology(2);
    let structure = structure(&topology);
    let potential = MmPotential::new(parameterize(&topology).to_mm_system().unwrap());
    assert_eq!(
        potential.component_keys(),
        [
            ComponentKey::BONDS,
            ComponentKey::ANGLES,
            ComponentKey::PROPER_TORSIONS,
            ComponentKey::IMPROPER_TORSIONS,
            ComponentKey::VAN_DER_WAALS,
            ComponentKey::ELECTROSTATICS,
        ]
    );

    let other_topology = self::topology(1);
    let other = self::structure(&other_topology);
    let other_potential = MmPotential::new(parameterize(&other_topology).to_mm_system().unwrap());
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
    let potential: Box<dyn Potential> = Box::new(MmPotential::new(
        parameterize(&topology).to_mm_system().unwrap(),
    ));
    let structure = structure(&topology);
    let view: StructureView<'_> = structure.as_structure_view();
    let result = minimize(potential.as_ref(), view, &MinimizeOptions::default()).unwrap();
    assert!(result.iterations() > 0);
}

#[test]
fn atom_parameters_follow_an_interleaved_dense_order() {
    use kekule::molecule::AtomId;
    use kekule::topology::edit::TopologyEditor;
    use kekule::topology::{AtomSiteMetadata, InstanceAtomId, MoleculeInstanceId};

    let ordered = topology(2);
    // Alternate the two instances atom by atom, as a source file's rows may:
    // an added atom placed in a residue follows the residue's earlier atoms.
    let molecule = acetaldehyde();
    let mut editor = TopologyEditor::new();
    let added = [0, 1].map(|_| editor.add_molecule(Arc::clone(&molecule)).unwrap());
    let chain = editor.add_chain("A", None).unwrap();
    for local in 0..7 {
        let residue = editor.add_residue(chain, "UNK", None, None, None).unwrap();
        for instance in &added {
            let atom = instance.atoms()[&AtomId::new(local)];
            editor
                .add_atom_site(residue, atom, AtomSiteMetadata::default())
                .unwrap();
        }
    }
    let interleaved = Arc::new(editor.finish().unwrap());
    let interleaved_order = (0..7).flat_map(|local| {
        [0, 1].map(|instance| {
            InstanceAtomId::new(MoleculeInstanceId::new(instance), AtomId::new(local))
        })
    });
    assert_eq!(
        interleaved.atom_ids(),
        interleaved_order.collect::<Vec<_>>()
    );
    let reference = structure(&ordered);
    let moved = Structure::new(
        Arc::clone(&interleaved),
        Positions::new(Quantity::new(
            interleaved
                .atom_ids()
                .iter()
                .map(|&atom| reference.position(atom).unwrap().into_value())
                .collect::<Vec<_>>(),
            NANOMETER,
        ))
        .unwrap(),
    )
    .unwrap();

    let (source, target) = (parameterize(&ordered), parameterize(&interleaved));
    for (dense, &atom) in interleaved.atom_ids().iter().enumerate() {
        let original = ordered.atom_index(atom).unwrap().index();
        assert_eq!(target.vdw()[dense].sigma(), source.vdw()[original].sigma());
        assert_eq!(
            target.vdw()[dense].epsilon(),
            source.vdw()[original].epsilon()
        );
        assert_eq!(
            target.charges().value()[dense],
            source.charges().value()[original]
        );
    }
    let expected = MmPotential::new(source.to_mm_system().unwrap())
        .energy(reference.as_structure_view())
        .unwrap()
        .total()
        .into_value();
    let actual = MmPotential::new(target.to_mm_system().unwrap())
        .energy(moved.as_structure_view())
        .unwrap()
        .total()
        .into_value();
    assert!((actual - expected).abs() <= 1e-10 * (1.0 + expected.abs()));
}

#[test]
fn lowering_keeps_the_order_of_every_term_list() {
    use kekule::topology::{InstanceAtomId, TopologyAtomIndex};
    use kekule::units::{CANONICAL_ANGLE_UNIT, CANONICAL_ENERGY_UNIT, CANONICAL_LENGTH_UNIT};
    use kekule_mm::SigmaMixing;

    let xml = TOY.replace(
        "</SMIRNOFF>",
        r#"<Constraints version="0.3"><Constraint smirks="[#1:1]-[*:2]" id="c"/></Constraints>
</SMIRNOFF>"#,
    );
    let topology = topology(2);
    let p = ForceField::from_offxml(&xml)
        .unwrap()
        .parameterize(
            Arc::clone(&topology),
            kekule_mm::openff::ChargeMethod::LibraryOnly,
        )
        .unwrap();
    let system = p.to_mm_system().unwrap();
    let dense = |atoms: &[InstanceAtomId]| -> Vec<TopologyAtomIndex> {
        atoms
            .iter()
            .map(|&atom| topology.atom_index(atom).unwrap())
            .collect()
    };
    assert!(Arc::ptr_eq(&system.shared_topology(), &topology));

    assert_eq!(system.bonds().len(), p.bonds().len());
    for (lowered, term) in system.bonds().iter().zip(p.bonds()) {
        assert_eq!(lowered.atoms().to_vec(), dense(&term.atoms()));
        assert_eq!(
            lowered.length().into_value(),
            term.parameter()
                .length()
                .value_in(CANONICAL_LENGTH_UNIT)
                .unwrap()
        );
    }
    assert_eq!(system.harmonic_angles().len(), p.angles().len());
    for (lowered, term) in system.harmonic_angles().iter().zip(p.angles()) {
        assert_eq!(lowered.atoms().to_vec(), dense(&term.atoms()));
        assert_eq!(
            lowered.angle().into_value(),
            term.parameter()
                .angle()
                .value_in(CANONICAL_ANGLE_UNIT)
                .unwrap()
        );
    }
    assert!(system.cosine_angles().is_empty());
    for (lowered, assigned) in [
        (system.proper_torsions(), p.proper_torsions()),
        (system.improper_torsions(), p.improper_torsions()),
    ] {
        assert!(!assigned.is_empty());
        assert_eq!(lowered.len(), assigned.len());
        for (lowered, term) in lowered.iter().zip(assigned) {
            assert_eq!(lowered.atoms().to_vec(), dense(&term.atoms()));
            assert_eq!(lowered.terms().len(), term.parameter().terms().len());
            for (fourier, t) in lowered.terms().iter().zip(term.parameter().terms()) {
                let k = t.k().value_in(CANONICAL_ENERGY_UNIT).unwrap() / t.idivf();
                assert_eq!(fourier.k().into_value(), k);
                assert_eq!(fourier.periodicity(), t.periodicity());
            }
        }
    }
    assert!(system.inversions().is_empty());
    assert!(!p.constraints().is_empty());
    assert_eq!(system.constraints().len(), p.constraints().len());
    for (lowered, term) in system.constraints().iter().zip(p.constraints()) {
        assert_eq!(lowered.atoms().to_vec(), dense(&term.atoms()));
        assert_eq!(
            lowered.distance().into_value(),
            term.parameter()
                .distance()
                .value_in(CANONICAL_LENGTH_UNIT)
                .unwrap()
        );
    }

    // Exceptions with both scales zero are exclusions, the 1-4 pairs scaled.
    assert_eq!(
        system.exclusions().len() + system.scaled_pairs().len(),
        p.pair_exceptions().len()
    );
    let zero = p
        .pair_exceptions()
        .iter()
        .filter(|e| e.vdw_scale() == 0.0 && e.electrostatics_scale() == 0.0);
    for (lowered, exception) in system.exclusions().iter().zip(zero) {
        assert_eq!(lowered.to_vec(), dense(&exception.atoms()));
    }
    let scaled = p
        .pair_exceptions()
        .iter()
        .filter(|e| e.vdw_scale() != 0.0 || e.electrostatics_scale() != 0.0);
    for (lowered, exception) in system.scaled_pairs().iter().zip(scaled) {
        assert_eq!(lowered.atoms().to_vec(), dense(&exception.atoms()));
        assert_eq!(lowered.vdw_scale(), exception.vdw_scale());
        assert_eq!(
            lowered.electrostatics_scale(),
            exception.electrostatics_scale()
        );
    }
    assert!(!system.scaled_pairs().is_empty());
    assert_eq!(system.sigma_mixing(), Some(SigmaMixing::Arithmetic));
    assert_eq!(
        system.charges().unwrap().into_value(),
        p.charges().value().as_slice()
    );
    assert!(system.masses().is_some());
    assert_eq!(MmPotential::new(system).component_keys().len(), 6);
}
