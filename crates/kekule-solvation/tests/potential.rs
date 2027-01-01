//! The potential's contract: components, gradients, invariances, failures.

mod common;

use std::sync::Arc;

use common::{assert_close, charges, combined, golden, norm, structure, Golden};
use kekule::diagnostics::TopologyMismatch;
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::topology::{AtomIndex, Topology};
use kekule_mm::MmPotential;
use kekule_potentials::names::terms;
use kekule_potentials::{EvaluationErrorKind, Potential, SingularGeometry, Sum, Workspace};
use kekule_solvation::{AlpbOptions, AlpbParameters, AlpbPotential, GbsaPotential};

fn find(id: &str) -> &'static Golden {
    golden().iter().find(|golden| golden.id == id).unwrap()
}

/// The largest ion of the golden set: every term is nonzero.
fn ion() -> &'static Golden {
    golden()
        .iter()
        .filter(|golden| golden.energies[1] != 0.0)
        .max_by_key(|golden| golden.charges.len())
        .unwrap()
}

fn total(potential: &AlpbPotential, topology: &Arc<Topology>, points: Vec<Point3>) -> f64 {
    let structure = structure(topology, points);
    let energy = potential.energy(structure.as_structure_view()).unwrap();
    energy.total().as_kj_per_mol()
}

#[test]
fn components_have_their_keys_and_sum_to_the_total() {
    let (potential, structure) = ion().prepare();
    let view = structure.as_structure_view();
    let names = [
        "alpb.generalized_born",
        "alpb.shape",
        "alpb.surface_tension",
        "alpb.charge_surface",
        "alpb.shift",
    ];
    assert_eq!(potential.component_names(), names);
    let evaluation = potential.evaluate(view).unwrap();
    let components = potential.evaluate_components(view).unwrap();
    let mut sum = vec![Vector3::zero(); structure.atom_count()];
    for (component, expected) in components.iter().zip(evaluation.energy().components()) {
        assert_eq!(component.name(), expected.name);
        assert_eq!(component.energy(), expected.energy);
        for (sum, &g) in sum.iter_mut().zip(component.gradient()) {
            *sum += g;
        }
    }
    assert_eq!(components.len(), names.len());
    let gradient = evaluation.gradient();
    let difference: Vec<Vector3> = sum.iter().zip(gradient).map(|(&a, &b)| a - b).collect();
    assert!(norm(&difference) < 1e-12 * norm(gradient));
}

/// Every route computes the same numbers, whatever a workspace was used for.
#[test]
fn energies_do_not_depend_on_the_route() {
    let (potential, structure) = ion().prepare();
    let view = structure.as_structure_view();
    let evaluation = potential.evaluate(view).unwrap();
    assert_eq!(&potential.energy(view).unwrap(), evaluation.energy());
    let mut workspace = Workspace::new();
    let (other, other_structure) = golden()[0].prepare();
    other
        .evaluate_into(other_structure.as_structure_view(), &mut workspace)
        .unwrap();
    for _ in 0..2 {
        let energy = potential.evaluate_into(view, &mut workspace).unwrap();
        assert_eq!(&energy, evaluation.energy());
        assert_eq!(workspace.gradient(), evaluation.gradient());
    }
}

#[test]
fn gradients_match_finite_differences() {
    const STEP: f64 = 1e-6;
    let golden = ion();
    let (potential, structure) = golden.prepare();
    let topology = potential.shared_topology();
    let evaluation = potential.evaluate(structure.as_structure_view()).unwrap();
    let gradient = evaluation.gradient();
    for (i, &analytic) in gradient.iter().enumerate() {
        let direction = Vector3::new(0.6, -0.64, 0.48);
        let moved = |step: f64| {
            let mut points = golden.points.clone();
            points[i] = points[i] + direction * step;
            total(&potential, &topology, points)
        };
        let numerical = (moved(STEP) - moved(-STEP)) / (2.0 * STEP);
        assert_close(analytic.dot(direction), numerical, 1e-5, "gradient");
    }
}

#[test]
fn rigid_motions_leave_the_energy_almost_unchanged() {
    let golden = ion();
    let (potential, _) = golden.prepare();
    let topology = potential.shared_topology();
    let reference = total(&potential, &topology, golden.points.clone());
    let shifted = golden.points.iter();
    let shifted = shifted.map(|&p| p + Vector3::new(3.0, -2.0, 7.0));
    let translated = total(&potential, &topology, shifted.collect());
    assert_close(translated, reference, 1e-11, "translation");
    // A quarter turn maps the grid to itself; other turns change areas.
    let quarter = golden.points.iter().map(|p| Point3::new(-p.y, p.x, p.z));
    let rotated = total(&potential, &topology, quarter.collect());
    assert_close(rotated, reference, 1e-11, "quarter turn");
    let (sin, cos) = 0.7_f64.sin_cos();
    let turned = golden.points.iter();
    let turned = turned.map(|p| Point3::new(p.x, cos * p.y - sin * p.z, sin * p.y + cos * p.z));
    let rotated = total(&potential, &topology, turned.collect());
    assert!((rotated - reference).abs() < 0.5, "{rotated} {reference}");
}

/// Two copies of one molecule, far apart: one solute with one shift, whose
/// electrostatics still couple.
#[test]
fn copies_form_one_solute() {
    let golden = find("mobley_5631798");
    let topology = Arc::new(combined([&golden.molecule, &golden.molecule]));
    let values = [golden.charges.clone(), golden.charges.clone()].concat();
    let charges = charges(&topology, values, "test.stored");
    let options = AlpbOptions {
        any_charge_model: true,
    };
    let potential = AlpbPotential::new_with(&charges, &AlpbParameters::ash(), &options).unwrap();
    let mut points = golden.points.clone();
    points.extend(
        golden
            .points
            .iter()
            .map(|&p| p + Vector3::new(1e4, 0.0, 0.0)),
    );
    let structure = structure(&topology, points);
    let energy = potential.energy(structure.as_structure_view()).unwrap();
    for (component, &single) in energy.components().iter().zip(&golden.energies) {
        let copies = if component.name == AlpbPotential::SHIFT {
            1.0
        } else {
            2.0
        };
        assert_close(
            component.energy.as_kj_per_mol(),
            copies * single,
            1e-8,
            component.name,
        );
    }
}

/// Above 512 atoms, pair slopes are not kept and spheres are found through
/// cells; copies of a molecule on a lattice have its energy and gradient.
#[test]
fn large_solutes_agree_with_their_parts() {
    let golden = find("mobley_5631798");
    let n = golden.charges.len();
    let copies = 140;
    let topology = Arc::new(combined(std::iter::repeat_n(&golden.molecule, copies)));
    assert!(topology.atom_count() > 512);
    let offset = |copy: usize| {
        let [x, y, z] = [copy % 5, copy / 5 % 5, copy / 25].map(|i| 2e3 * i as f64);
        Vector3::new(x, y, z)
    };
    let points = (0..copies).flat_map(|copy| golden.points.iter().map(move |&p| p + offset(copy)));
    let charges = charges(&topology, golden.charges.repeat(copies), "test.stored");
    let options = AlpbOptions {
        any_charge_model: true,
    };
    let potential = AlpbPotential::new_with(&charges, &AlpbParameters::ash(), &options).unwrap();
    let structure = structure(&topology, points.collect());
    let evaluation = potential.evaluate(structure.as_structure_view()).unwrap();
    let surface = |name: &str| evaluation.energy().component(name).unwrap().as_kj_per_mol();
    for (name, single) in [
        (AlpbPotential::GENERALIZED_BORN, golden.energies[0]),
        (AlpbPotential::SURFACE_TENSION, golden.energies[2]),
        (AlpbPotential::CHARGE_SURFACE, golden.energies[3]),
    ] {
        assert_close(surface(name), copies as f64 * single, 1e-7, name);
    }
    let (single, alone) = golden.prepare();
    let expected = single.evaluate(alone.as_structure_view()).unwrap();
    let expected = expected.gradient();
    for chunk in evaluation.gradient().chunks(n) {
        let difference: Vec<_> = chunk.iter().zip(expected).map(|(&a, &b)| a - b).collect();
        assert!(norm(&difference) < 1e-6 * norm(expected));
    }
}

#[test]
fn sums_with_another_potential_keep_the_components() {
    let golden = ion();
    let (potential, structure) = golden.prepare();
    let expected = potential.energy(structure.as_structure_view()).unwrap();
    let sum = Sum::builder(potential.shared_topology())
        .with_part("test.solvent", potential)
        .build()
        .unwrap();
    let found = sum.energy(structure.as_structure_view()).unwrap();
    assert_eq!(found, expected);
}

/// Force-field and solvent component names differ, so an MM potential sums
/// with either solvent model without prefixes: the sum lists the parts'
/// components in part order.
#[test]
fn force_field_and_solvent_sums_concatenate_the_parts_components() {
    let golden = ion();
    let topology = golden.topology();
    let structure = structure(&topology, golden.points.clone());
    let view = structure.as_structure_view();
    let charges = charges(&topology, golden.charges.clone(), "test.stored");
    let system = kekule_mm::uff::parameterize(view)
        .unwrap()
        .to_mm_system()
        .unwrap()
        .with_electrostatics(golden.charges.clone())
        .unwrap();
    let mm = MmPotential::new(system);
    assert_eq!(mm.component_names().len(), 6);
    let options = AlpbOptions {
        any_charge_model: true,
    };
    let alpb = AlpbPotential::new_with(&charges, &AlpbParameters::ash(), &options).unwrap();
    let gbsa = GbsaPotential::new(&charges).unwrap();
    let solvents: [Arc<dyn Potential>; 2] = [Arc::new(alpb), Arc::new(gbsa)];
    for solvent in solvents {
        let sum = Sum::builder(Arc::clone(&topology))
            .with_part("test.mm", mm.clone())
            .with_part("test.solvent", Arc::clone(&solvent))
            .build()
            .unwrap();
        let expected: Vec<&str> = (mm.component_names().iter())
            .chain(solvent.component_names())
            .copied()
            .collect();
        assert_eq!(sum.component_names(), expected);
        let energy = sum.energy(view).unwrap();
        let names: Vec<&str> = energy.components().iter().map(|c| c.name).collect();
        assert_eq!(names, expected);
    }
}

#[test]
fn unsupported_structures_are_rejected() {
    let golden = find("mobley_5631798");
    let (potential, structure) = golden.prepare();

    let (_, other) = ion().prepare();
    assert!(matches!(
        potential
            .energy(other.as_structure_view())
            .map_err(|error| error.kind().clone()),
        Err(EvaluationErrorKind::TopologyMismatch(
            TopologyMismatch::Structure
        ))
    ));

    let mut points = golden.points.clone();
    points[3] = points[1];
    let coincident = common::structure(&potential.shared_topology(), points);
    let atom = AtomIndex::new;
    match potential
        .evaluate(coincident.as_structure_view())
        .map_err(|error| error.kind().clone())
    {
        Err(EvaluationErrorKind::InvalidGeometry { term, atoms, kind }) => {
            assert_eq!(term, terms::SOLVATION);
            assert_eq!(atoms, [atom(1), atom(3)]);
            assert!(matches!(kind, SingularGeometry::CoincidentAtoms));
        }
        other => panic!("{other:?}"),
    }

    let mut periodic = structure;
    let edges = Vector3::new(5.0, 5.0, 5.0);
    let cell = PeriodicCell::orthorhombic(edges, [true; 3]).unwrap();
    periodic.geometry_mut().set_cell(Some(cell));
    assert!(matches!(
        potential
            .evaluate_components(periodic.as_structure_view())
            .map_err(|error| error.kind().clone()),
        Err(EvaluationErrorKind::UnsupportedPeriodicCell)
    ));
}
