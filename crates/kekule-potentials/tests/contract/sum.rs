//! Sums of potentials.

use std::sync::atomic::Ordering;
use std::sync::Arc;

use kekule::diagnostics::TopologyMismatch;
use kekule::math::Vector3;
use kekule::topology::AtomIndex;
use kekule::units::MolarEnergy;
use kekule_potentials::names::components;
use kekule_potentials::{
    minimize, Energy, EnergyComponent, EvaluationError, EvaluationErrorKind, MinimizationStatus,
    MinimizeOptions, Potential, PotentialError, PotentialErrorKind, SingularGeometry, Sum,
    Workspace,
};

use crate::support::{
    assert_into_matches, moved, start, structure_of, Cached, Calls, EnergyOnly, Failing, Probe,
    Quadratic, Split,
};

fn energies(components: &[EnergyComponent]) -> Vec<(&'static str, f64)> {
    components
        .iter()
        .map(|c| (c.name, c.energy.as_kj_per_mol()))
        .collect()
}

#[test]
fn an_undecomposed_part_collapses_to_its_label() {
    let structure = start();
    let view = structure.as_structure_view();
    let bowl = Quadratic::new(&structure, 2.0);
    let expected = bowl.evaluate(view).unwrap();
    let sum = Sum::builder(structure.shared_topology())
        .with_part("test.bowl", Quadratic::new(&structure, 2.0))
        .build()
        .unwrap();
    assert_eq!(sum.component_names(), ["test.bowl"]);
    let energy = sum.energy(view).unwrap();
    assert_eq!(
        energies(energy.components()),
        [("test.bowl", expected.energy().total().as_kj_per_mol())]
    );
    assert_eq!(energy.total(), expected.energy().total());
    let evaluation = sum.evaluate(view).unwrap();
    assert_eq!(evaluation.energy(), &energy);
    assert_eq!(evaluation.gradient(), expected.gradient());
}

#[test]
fn decomposed_parts_pass_their_components_through() {
    let structure = start();
    let view = structure.as_structure_view();
    let split = Split::new(&structure).evaluate(view).unwrap();
    let bowl = Quadratic::new(&structure, 2.0).evaluate(view).unwrap();
    let sum = Sum::builder(structure.shared_topology())
        .with_part("test.split", Split::new(&structure))
        .with_part("test.bowl", Quadratic::new(&structure, 2.0))
        .build()
        .unwrap();
    assert_eq!(sum.component_names(), ["test.a", "test.b", "test.bowl"]);
    let energy = sum.energy(view).unwrap();
    let mut expected = energies(split.energy().components());
    expected.push(("test.bowl", bowl.energy().total().as_kj_per_mol()));
    assert_eq!(energies(energy.components()), expected);
    let total: f64 = energy
        .components()
        .iter()
        .map(|c| c.energy.as_kj_per_mol())
        .sum();
    assert_eq!(energy.total().as_kj_per_mol(), total);
    assert_eq!(sum.evaluate(view).unwrap().energy(), &energy);

    let labels = sum.parts().map(|(label, _)| label).collect::<Vec<_>>();
    assert_eq!(labels, ["test.split", "test.bowl"]);
    assert_eq!(sum.parts().len(), 2);
    let (_, first) = sum.parts().next().unwrap();
    assert_eq!(first.component_names(), ["test.a", "test.b"]);
    assert!(Arc::ptr_eq(
        &sum.shared_topology(),
        &structure.shared_topology()
    ));
}

#[test]
fn builds_reject_inconsistent_parts() {
    let structure = start();
    let topology = structure.shared_topology();
    let kind = |error: PotentialError| error.kind().clone();
    let empty = Sum::builder(Arc::clone(&topology)).build().unwrap_err();
    assert_eq!(kind(empty), PotentialErrorKind::Empty);
    assert_eq!(
        kind(
            Sum::builder(Arc::clone(&topology))
                .with_part("test.bowl", Quadratic::new(&structure, 1.0))
                .with_part("test.bowl", Quadratic::new(&structure, 2.0))
                .build()
                .unwrap_err()
        ),
        PotentialErrorKind::DuplicateLabel("test.bowl")
    );
    assert_eq!(
        kind(
            Sum::builder(Arc::clone(&topology))
                .with_part("test.left", Split::new(&structure))
                .with_part("test.right", Split::new(&structure))
                .build()
                .unwrap_err()
        ),
        PotentialErrorKind::DuplicateComponent {
            name: "test.a",
            first: "test.left",
            part: "test.right",
        }
    );
    // An undecomposed part's label is its component name.
    assert_eq!(
        kind(
            Sum::builder(Arc::clone(&topology))
                .with_part("test.split", Split::new(&structure))
                .with_part("test.b", Quadratic::new(&structure, 1.0))
                .build()
                .unwrap_err()
        ),
        PotentialErrorKind::DuplicateComponent {
            name: "test.b",
            first: "test.split",
            part: "test.b",
        }
    );
    // A part repeating a name of its own.
    let mut repeating = Split::new(&structure);
    repeating.names = vec!["test.a", "test.a"];
    assert_eq!(
        kind(
            Sum::builder(Arc::clone(&topology))
                .with_part("test.split", repeating)
                .build()
                .unwrap_err()
        ),
        PotentialErrorKind::DuplicateComponent {
            name: "test.a",
            first: "test.split",
            part: "test.split",
        }
    );
    // An independently equal topology does not share the layout.
    let other = structure_of(
        kekule::smiles::read("CCO", &Default::default())
            .unwrap()
            .topology,
        &[[0.0; 3], [0.1, 0.0, 0.0], [0.2, 0.0, 0.0]],
    );
    assert_eq!(
        kind(
            Sum::builder(Arc::clone(&topology))
                .with_part("test.bowl", Quadratic::new(&structure, 1.0))
                .with_part("test.other", Quadratic::new(&other, 1.0))
                .build()
                .unwrap_err()
        ),
        PotentialErrorKind::PartTopologyMismatch { part: "test.other" }
    );
}

#[test]
fn build_errors_are_sentences() {
    let structure = start();
    let topology = structure.shared_topology();
    assert_eq!(
        Sum::builder(Arc::clone(&topology))
            .build()
            .unwrap_err()
            .to_string(),
        "The sum has no parts."
    );
    assert_eq!(
        Sum::builder(Arc::clone(&topology))
            .with_part("test.bowl", Quadratic::new(&structure, 1.0))
            .with_part("test.bowl", Quadratic::new(&structure, 2.0))
            .build()
            .unwrap_err()
            .to_string(),
        "Two parts of the sum are labeled \"test.bowl\"."
    );
    let other = structure_of(
        kekule::smiles::read("CCO", &Default::default())
            .unwrap()
            .topology,
        &[[0.0; 3], [0.1, 0.0, 0.0], [0.2, 0.0, 0.0]],
    );
    assert_eq!(
        Sum::builder(Arc::clone(&topology))
            .with_part("test.bowl", Quadratic::new(&structure, 1.0))
            .with_part(components::SOLVATION, Quadratic::new(&other, 1.0))
            .build()
            .unwrap_err()
            .to_string(),
        "The \"solvation\" part has a different topology layout."
    );
    let van_der_waals = || {
        let mut part = Split::new(&structure);
        part.names = vec![components::VAN_DER_WAALS];
        part
    };
    assert_eq!(
        Sum::builder(Arc::clone(&topology))
            .with_part("test.vdw", van_der_waals())
            .with_part("alpb.model", van_der_waals())
            .build()
            .unwrap_err()
            .to_string(),
        "The \"alpb.model\" part repeats the \"van_der_waals\" component of the \"test.vdw\" part."
    );
    let bonds = || {
        let mut part = Split::new(&structure);
        part.names = vec![components::BONDS];
        part
    };
    assert_eq!(
        Sum::builder(Arc::clone(&topology))
            .with_part("first", bonds())
            .with_part("test.bowl", Quadratic::new(&structure, 1.0))
            .with_part("second", bonds())
            .build()
            .unwrap_err()
            .to_string(),
        "The \"second\" part repeats the \"bonds\" component of the \"first\" part."
    );
    let mut repeating = Split::new(&structure);
    repeating.names = vec!["test.a", "test.a"];
    assert_eq!(
        Sum::builder(Arc::clone(&topology))
            .with_part("test.split", repeating)
            .build()
            .unwrap_err()
            .to_string(),
        "The \"test.split\" part repeats the \"test.a\" component of the \"test.split\" part."
    );
}

#[test]
fn undeclared_components_fail_at_evaluation() {
    let structure = start();
    let view = structure.as_structure_view();
    let mut liar = Split::new(&structure);
    liar.reported = Some(vec!["test.a", "test.c"]);
    let mut hiding = Split::new(&structure);
    hiding.names.clear();
    hiding.reported = Some(vec!["test.a", "test.b"]);
    let expected = |label: &'static str| EvaluationErrorKind::UndeclaredComponents { part: label };
    let kind = |error: EvaluationError| error.kind().clone();
    for (label, potential) in [("test.liar", liar), ("test.hiding", hiding)] {
        let sum = Sum::builder(structure.shared_topology())
            .with_part("test.bowl", Quadratic::new(&structure, 1.0))
            .with_part(label, potential)
            .build()
            .unwrap();
        assert_eq!(sum.energy(view).map_err(kind), Err(expected(label)));
        assert_eq!(sum.evaluate(view).map_err(kind), Err(expected(label)));
        assert_eq!(
            sum.evaluate_into(view, &mut Workspace::new()).map_err(kind),
            Err(expected(label))
        );
    }
}

#[test]
fn energy_asks_parts_only_for_energies() {
    let structure = start();
    let view = structure.as_structure_view();
    let calls = Arc::new(Calls::default());
    let sum = Sum::builder(structure.shared_topology())
        .with_part(
            "test.constant",
            EnergyOnly {
                topology: structure.shared_topology(),
                energy: 3.0,
            },
        )
        .with_part(
            "test.probe",
            Probe {
                inner: Split::new(&structure),
                calls: Arc::clone(&calls),
            },
        )
        .build()
        .unwrap();
    let energy = sum.energy(view).unwrap();
    assert_eq!(
        energy.component("test.constant").unwrap().as_kj_per_mol(),
        3.0
    );
    assert_eq!(calls.compute_energy.load(Ordering::Relaxed), 1);
    assert_eq!(calls.compute.load(Ordering::Relaxed), 0);
}

#[test]
fn gradients_add_and_evaluate_into_reaches_each_part() {
    let structure = start();
    let view = structure.as_structure_view();
    let calls = Arc::new(Calls::default());
    let parts: [Arc<dyn Potential>; 3] = [
        Arc::new(Quadratic::new(&structure, 2.0)),
        Arc::new(Cached(Quadratic::new(&structure, 0.5))),
        Arc::new(Probe {
            inner: Split::new(&structure),
            calls: Arc::clone(&calls),
        }),
    ];
    let mut builder = Sum::builder(structure.shared_topology());
    for (label, potential) in ["test.bowl", "test.cached", "test.probe"]
        .iter()
        .zip(&parts)
    {
        builder = builder.with_part(label, Arc::clone(potential));
    }
    let sum = builder.build().unwrap();
    let mut expected = vec![Vector3::zero(); 3];
    for potential in &parts {
        let evaluation = potential.evaluate(view).unwrap();
        for (total, g) in expected.iter_mut().zip(evaluation.gradient()) {
            *total += *g;
        }
    }
    calls.compute.store(0, Ordering::Relaxed);
    let mut workspace = Workspace::new();
    let energy = sum.evaluate_into(view, &mut workspace).unwrap();
    assert_eq!(workspace.gradient(), expected);
    assert_eq!(calls.compute.load(Ordering::Relaxed), 1);
    assert_eq!(calls.compute_energy.load(Ordering::Relaxed), 0);
    // Each part kept its own child workspace.
    assert_eq!(workspace.part(2).gradient().len(), 3);
    assert_eq!(
        energy.total().as_kj_per_mol(),
        energy
            .components()
            .iter()
            .map(|c| c.energy.as_kj_per_mol())
            .sum::<f64>()
    );
    let again = sum.evaluate_into(view, &mut workspace).unwrap();
    assert_eq!(again, energy);
    assert_eq!(workspace.gradient(), expected);
    assert_into_matches(&sum, view, &mut workspace);
    assert_into_matches(
        &sum,
        moved(&structure, 0.1).as_structure_view(),
        &mut workspace,
    );
}

#[test]
fn the_first_failing_part_fails_the_sum() {
    let structure = start();
    let view = structure.as_structure_view();
    let atom = AtomIndex::new(0);
    let singular = EvaluationError::invalid_geometry(
        "test.wall",
        vec![atom],
        SingularGeometry::CoincidentAtoms,
    );
    let failing = |error: &EvaluationError| Failing {
        topology: structure.shared_topology(),
        error: error.clone(),
    };
    let sum = Sum::builder(structure.shared_topology())
        .with_part("test.bowl", Quadratic::new(&structure, 1.0))
        .with_part("test.first", failing(&singular))
        .with_part(
            "test.second",
            failing(&Energy::new(MolarEnergy::from_kj_per_mol(f64::NAN)).unwrap_err()),
        )
        .build()
        .unwrap();
    assert_eq!(sum.energy(view), Err(singular.clone()));
    assert_eq!(sum.evaluate(view), Err(singular.clone()));
    assert_eq!(
        sum.evaluate_into(view, &mut Workspace::new()),
        Err(singular)
    );
    // A view of another topology is rejected by the sum itself.
    let other = structure_of(
        kekule::smiles::read("CCO", &Default::default())
            .unwrap()
            .topology,
        &[[0.0; 3], [0.1, 0.0, 0.0], [0.2, 0.0, 0.0]],
    );
    let mismatch = Err(EvaluationErrorKind::TopologyMismatch(
        TopologyMismatch::Structure,
    ));
    let kind = |error: EvaluationError| error.kind().clone();
    assert_eq!(
        sum.energy(other.as_structure_view()).map_err(kind),
        mismatch.clone()
    );
    assert_eq!(
        sum.evaluate_into(other.as_structure_view(), &mut Workspace::new())
            .map_err(kind),
        mismatch
    );
}

#[test]
fn sums_nest_and_minimize() {
    let structure = start();
    let inner = Sum::builder(structure.shared_topology())
        .with_part("test.split", Split::new(&structure))
        .with_part("test.bowl", Quadratic::new(&structure, 1.0))
        .build()
        .unwrap();
    let outer = Sum::builder(structure.shared_topology())
        .with_part("test.inner", inner.clone())
        .with_part("test.cached", Cached(Quadratic::new(&structure, 3.0)))
        .build()
        .unwrap();
    assert_eq!(
        outer.component_names(),
        ["test.a", "test.b", "test.bowl", "test.cached"]
    );
    let view = structure.as_structure_view();
    assert_into_matches(&outer, view, &mut Workspace::new());
    let result = minimize(&outer, view, &MinimizeOptions::default()).unwrap();
    assert_eq!(result.status, MinimizationStatus::Converged);
    let final_energy = result.final_evaluation.energy();
    assert_eq!(final_energy.components().len(), 4);
    assert!(
        final_energy.total().as_kj_per_mol() < outer.energy(view).unwrap().total().as_kj_per_mol()
    );
    assert_eq!(
        result.initial_energy.component("test.cached"),
        Some(
            Cached(Quadratic::new(&structure, 3.0))
                .energy(view)
                .unwrap()
                .total()
        )
    );
}
