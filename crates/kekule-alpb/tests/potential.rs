//! The potential's contract: components, gradients, invariances, failures.

mod common;

use std::sync::Arc;

use common::{assert_close, charges, norm, parameters, samples, structure, Sample};
use kekule::diagnostics::TopologyMismatch;
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::molecule::AtomId;
use kekule::topology::{InstanceAtomId, MoleculeInstanceId, Topology};
use kekule::units::{Quantity, NANOMETER};
use kekule_alpb::{AlpbOptions, AlpbPotential};
use kekule_potentials::{
    ComponentKey, EvaluationError, Potential, SingularGeometry, Sum, TermKey, Workspace,
};

fn find(id: &str) -> &'static Sample {
    samples().iter().find(|sample| sample.id == id).unwrap()
}

/// The largest ion of the molecules: every term is nonzero.
fn ion() -> &'static Sample {
    samples()
        .iter()
        .filter(|sample| sample.net_charge != 0)
        .max_by_key(|sample| sample.charges.len())
        .unwrap()
}

/// The energy of every component of a molecule alone, kJ/mol.
fn energies(sample: &Sample) -> Vec<f64> {
    let (potential, structure) = sample.prepare();
    let energy = potential.energy(structure.as_structure_view()).unwrap();
    let components = energy.components().iter();
    components.map(|c| c.energy().into_value()).collect()
}

fn total(potential: &AlpbPotential, topology: &Arc<Topology>, points: Vec<Point3>) -> f64 {
    let structure = structure(topology, points);
    let energy = potential.energy(structure.as_structure_view()).unwrap();
    energy.total().into_value()
}

#[test]
fn components_have_their_keys_and_sum_to_the_total() {
    let (potential, structure) = ion().prepare();
    let view = structure.as_structure_view();
    let keys = [
        "alpb.generalized_born",
        "alpb.shape",
        "alpb.surface_tension",
        "alpb.hydrogen_bond",
        "alpb.shift",
    ];
    let found: Vec<_> = potential.component_keys().iter().collect();
    assert_eq!(found.iter().map(|k| k.as_str()).collect::<Vec<_>>(), keys);
    let evaluation = potential.evaluate(view).unwrap();
    let components = potential.evaluate_components(view).unwrap();
    let mut sum = vec![Vector3::zero(); structure.atom_count()];
    for (component, expected) in components.iter().zip(evaluation.energy().components()) {
        assert_eq!(component.key(), expected.key());
        assert_eq!(component.energy(), expected.energy());
        for (sum, &g) in sum.iter_mut().zip(component.gradient().value()) {
            *sum += g;
        }
    }
    assert_eq!(components.len(), keys.len());
    assert!(components.iter().all(|c| c.energy().into_value() != 0.0));
    let gradient = evaluation.gradient().into_value();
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
    let (other, other_structure) = samples()[0].prepare();
    other
        .evaluate_into(other_structure.as_structure_view(), &mut workspace)
        .unwrap();
    for _ in 0..2 {
        let energy = potential.evaluate_into(view, &mut workspace).unwrap();
        assert_eq!(&energy, evaluation.energy());
        assert_eq!(workspace.gradient(), evaluation.gradient());
    }
    let capabilities = potential.capabilities();
    assert!(capabilities.cheap_energy() && !capabilities.periodic_cells());
}

#[test]
fn gradients_match_finite_differences() {
    const STEP: f64 = 1e-6;
    let sample = ion();
    let (potential, structure) = sample.prepare();
    let topology = potential.shared_topology();
    let evaluation = potential.evaluate(structure.as_structure_view()).unwrap();
    let gradient = evaluation.gradient().into_value();
    for (i, &analytic) in gradient.iter().enumerate() {
        let direction = Vector3::new(0.6, -0.64, 0.48);
        let moved = |step: f64| {
            let mut points = sample.points.clone();
            points[i] = points[i] + direction * step;
            total(&potential, &topology, points)
        };
        let numerical = (moved(STEP) - moved(-STEP)) / (2.0 * STEP);
        assert_close(analytic.dot(direction), numerical, 1e-5, "gradient");
    }
}

#[test]
fn rigid_motions_leave_the_energy_almost_unchanged() {
    let sample = ion();
    let (potential, _) = sample.prepare();
    let topology = potential.shared_topology();
    let reference = total(&potential, &topology, sample.points.clone());
    let shifted = sample.points.iter();
    let shifted = shifted.map(|&p| p + Vector3::new(3.0, -2.0, 7.0));
    let translated = total(&potential, &topology, shifted.collect());
    assert_close(translated, reference, 1e-11, "translation");
    // A quarter turn maps the grid to itself; other turns change areas.
    let quarter = sample.points.iter().map(|p| Point3::new(-p.y, p.x, p.z));
    let rotated = total(&potential, &topology, quarter.collect());
    assert_close(rotated, reference, 1e-11, "quarter turn");
    let (sin, cos) = 0.7_f64.sin_cos();
    let turned = sample.points.iter();
    let turned = turned.map(|p| Point3::new(p.x, cos * p.y - sin * p.z, sin * p.y + cos * p.z));
    let rotated = total(&potential, &topology, turned.collect());
    assert!((rotated - reference).abs() < 0.5, "{rotated} {reference}");
}

/// Two copies of one definition, far apart: one solute with one shift, whose
/// electrostatics still couple.
#[test]
fn instances_form_one_solute() {
    let sample = find("mobley_5631798");
    let topology = Arc::new(
        Topology::from_molecules([sample.molecule.clone(), sample.molecule.clone()]).unwrap(),
    );
    let values = [sample.charges.clone(), sample.charges.clone()].concat();
    let charges = charges(&topology, values, "test.stored");
    let options = AlpbOptions::default().with_any_charge_model(true);
    let potential = AlpbPotential::new(&charges, &parameters(), options).unwrap();
    let mut points = sample.points.clone();
    points.extend(
        sample
            .points
            .iter()
            .map(|&p| p + Vector3::new(1e4, 0.0, 0.0)),
    );
    let structure = structure(&topology, points);
    let energy = potential.energy(structure.as_structure_view()).unwrap();
    for (component, &single) in energy.components().iter().zip(&energies(sample)) {
        let copies = if component.key() == &AlpbPotential::SHIFT {
            1.0
        } else {
            2.0
        };
        let what = component.key().to_string();
        assert_close(
            component.energy().into_value(),
            copies * single,
            1e-8,
            &what,
        );
    }
}

/// Above 512 atoms, pair slopes are not kept and spheres are found through
/// cells; copies of a molecule on a lattice have its energy and gradient.
#[test]
fn large_solutes_agree_with_their_parts() {
    let sample = find("mobley_5631798");
    let n = sample.charges.len();
    let copies = 140;
    let topology =
        Arc::new(Topology::from_molecules(vec![sample.molecule.clone(); copies]).unwrap());
    assert!(topology.atom_count() > 512);
    let offset = |copy: usize| {
        let [x, y, z] = [copy % 5, copy / 5 % 5, copy / 25].map(|i| 2e3 * i as f64);
        Vector3::new(x, y, z)
    };
    let points = (0..copies).flat_map(|copy| sample.points.iter().map(move |&p| p + offset(copy)));
    let charges = charges(&topology, sample.charges.repeat(copies), "test.stored");
    let options = AlpbOptions::default().with_any_charge_model(true);
    let potential = AlpbPotential::new(&charges, &parameters(), options).unwrap();
    let structure = structure(&topology, points.collect());
    let evaluation = potential.evaluate(structure.as_structure_view()).unwrap();
    let surface = |key: &ComponentKey| evaluation.energy().component(key).unwrap().into_value();
    let single = energies(sample);
    for (key, single) in [
        (AlpbPotential::GENERALIZED_BORN, single[0]),
        (AlpbPotential::SURFACE_TENSION, single[2]),
        (AlpbPotential::HYDROGEN_BOND, single[3]),
    ] {
        assert_close(surface(&key), copies as f64 * single, 1e-7, key.as_str());
    }
    let (single, alone) = sample.prepare();
    let expected = single.evaluate(alone.as_structure_view()).unwrap();
    let expected = expected.gradient().into_value();
    for chunk in evaluation.gradient().into_value().chunks(n) {
        let difference: Vec<_> = chunk.iter().zip(expected).map(|(&a, &b)| a - b).collect();
        assert!(norm(&difference) < 1e-6 * norm(expected));
    }
}

#[test]
fn sums_with_another_potential_keep_the_components() {
    let sample = ion();
    let (potential, structure) = sample.prepare();
    let expected = potential.energy(structure.as_structure_view()).unwrap();
    let sum = Sum::builder(potential.shared_topology())
        .with_part(ComponentKey::from_static("test.solvent"), potential)
        .build()
        .unwrap();
    let found = sum.energy(structure.as_structure_view()).unwrap();
    assert_eq!(found, expected);
}

#[test]
fn unsupported_structures_are_rejected() {
    let sample = find("mobley_5631798");
    let (potential, structure) = sample.prepare();

    let (_, other) = ion().prepare();
    assert!(matches!(
        potential.energy(other.as_structure_view()),
        Err(EvaluationError::TopologyMismatch(
            TopologyMismatch::Structure
        ))
    ));

    let mut points = sample.points.clone();
    points[3] = points[1];
    let coincident = common::structure(&potential.shared_topology(), points);
    let atom = |i| InstanceAtomId::new(MoleculeInstanceId::new(0), AtomId::new(i));
    match potential.evaluate(coincident.as_structure_view()) {
        Err(EvaluationError::InvalidGeometry { term, atoms, kind }) => {
            assert_eq!(term, TermKey::SOLVATION);
            assert_eq!(atoms, [atom(1), atom(3)]);
            assert!(matches!(kind, SingularGeometry::CoincidentAtoms));
        }
        other => panic!("{other:?}"),
    }

    let mut periodic = structure;
    let edges = Quantity::new(Vector3::new(5.0, 5.0, 5.0), NANOMETER);
    let cell = PeriodicCell::orthorhombic(edges, [true; 3]).unwrap();
    periodic.geometry_mut().set_cell(Some(cell));
    assert!(matches!(
        potential.evaluate_components(periodic.as_structure_view()),
        Err(EvaluationError::UnsupportedPeriodicCell)
    ));
}
