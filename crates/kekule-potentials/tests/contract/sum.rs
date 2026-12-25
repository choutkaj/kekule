//! Sums of potentials.

use std::sync::atomic::Ordering;
use std::sync::Arc;

use kekule::diagnostics::TopologyMismatch;
use kekule::math::Vector3;
use kekule::parallel::Run;
use kekule::units::{Quantity, CANONICAL_ENERGY_UNIT};
use kekule_potentials::{
    minimize, Capabilities, ComponentKey, EnergyComponent, EvaluationError, KeyError,
    MinimizationStatus, MinimizeOptions, Potential, SingularGeometry, Sum, SumError, TermKey,
    Workspace, MAX_KEY_LEN,
};

use crate::support::{
    assert_into_matches, key, moved, start, structure_of, Cached, Calls, Capable, Claimed,
    EnergyOnly, Failing, Probe, Quadratic, Split,
};

fn energies(components: &[EnergyComponent]) -> Vec<(ComponentKey, f64)> {
    components
        .iter()
        .map(|c| (c.key().clone(), c.energy().into_value()))
        .collect()
}

#[test]
fn an_undecomposed_part_collapses_to_its_label() {
    let structure = start();
    let view = structure.as_structure_view();
    let bowl = Quadratic::new(&structure, 2.0);
    let expected = bowl.evaluate(view).unwrap();
    let sum = Sum::builder(structure.shared_topology())
        .with_part(key("test.bowl"), Quadratic::new(&structure, 2.0))
        .build()
        .unwrap();
    assert_eq!(sum.component_keys(), [key("test.bowl")]);
    let energy = sum.energy(view).unwrap();
    assert_eq!(
        energies(energy.components()),
        [(key("test.bowl"), expected.energy().total().into_value())]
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
        .with_part(key("test.split"), Split::new(&structure))
        .with_part(key("test.bowl"), Quadratic::new(&structure, 2.0))
        .build()
        .unwrap();
    assert_eq!(
        sum.component_keys(),
        [key("test.a"), key("test.b"), key("test.bowl")]
    );
    let energy = sum.energy(view).unwrap();
    let mut expected = energies(split.energy().components());
    expected.push((key("test.bowl"), bowl.energy().total().into_value()));
    assert_eq!(energies(energy.components()), expected);
    let total: f64 = energy
        .components()
        .iter()
        .map(|c| c.energy().into_value())
        .sum();
    assert_eq!(energy.total().into_value(), total);
    assert_eq!(sum.evaluate(view).unwrap().energy(), &energy);

    let labels = sum
        .parts()
        .map(|(label, _)| label.clone())
        .collect::<Vec<_>>();
    assert_eq!(labels, [key("test.split"), key("test.bowl")]);
    assert_eq!(sum.parts().len(), 2);
    let (_, first) = sum.parts().next().unwrap();
    assert_eq!(first.component_keys(), [key("test.a"), key("test.b")]);
    assert!(Arc::ptr_eq(
        &sum.shared_topology(),
        &structure.shared_topology()
    ));
}

#[test]
fn prefixing_keys_decomposed_parts_by_label() {
    let structure = start();
    let sum = Sum::builder(structure.shared_topology())
        .with_part(key("test.left"), Split::new(&structure))
        .with_part(key("test.right"), Split::new(&structure))
        .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
        .with_prefixed_components(true)
        .build()
        .unwrap();
    assert_eq!(
        sum.component_keys(),
        [
            key("test.left.test.a"),
            key("test.left.test.b"),
            key("test.right.test.a"),
            key("test.right.test.b"),
            key("test.bowl"),
        ]
    );
    let energy = sum.energy(structure.as_structure_view()).unwrap();
    assert_eq!(energy.components()[2].key(), &key("test.right.test.a"));
    assert_eq!(
        energy.components()[0].energy(),
        energy.components()[2].energy()
    );
    // Well-known labels and keys prefix the same way.
    let sum = Sum::builder(structure.shared_topology())
        .with_part(ComponentKey::SOLVATION, Split::new(&structure))
        .with_prefixed_components(true)
        .build()
        .unwrap();
    assert_eq!(sum.component_keys()[0], key("solvation.test.a"));
}

#[test]
fn builds_reject_inconsistent_parts() {
    let structure = start();
    let topology = structure.shared_topology();
    assert_eq!(
        Sum::builder(Arc::clone(&topology)).build().unwrap_err(),
        SumError::Empty
    );
    assert_eq!(
        Sum::builder(Arc::clone(&topology))
            .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
            .with_part(key("test.bowl"), Quadratic::new(&structure, 2.0))
            .build()
            .unwrap_err(),
        SumError::DuplicateLabel(key("test.bowl"))
    );
    assert_eq!(
        Sum::builder(Arc::clone(&topology))
            .with_part(key("test.left"), Split::new(&structure))
            .with_part(key("test.right"), Split::new(&structure))
            .build()
            .unwrap_err(),
        SumError::DuplicateComponent {
            key: key("test.a"),
            part: key("test.right"),
        }
    );
    // An undecomposed part's label is its component key.
    assert_eq!(
        Sum::builder(Arc::clone(&topology))
            .with_part(key("test.split"), Split::new(&structure))
            .with_part(key("test.b"), Quadratic::new(&structure, 1.0))
            .build()
            .unwrap_err(),
        SumError::DuplicateComponent {
            key: key("test.b"),
            part: key("test.b"),
        }
    );
    // A part repeating a key of its own.
    let mut repeating = Split::new(&structure);
    repeating.keys = vec![key("test.a"), key("test.a")];
    assert_eq!(
        Sum::builder(Arc::clone(&topology))
            .with_part(key("test.split"), repeating)
            .build()
            .unwrap_err(),
        SumError::DuplicateComponent {
            key: key("test.a"),
            part: key("test.split"),
        }
    );
    // An independently equal topology does not share the layout.
    let other = structure_of(
        kekule::smiles::to_topology("CCO").unwrap(),
        &[[0.0; 3], [0.1, 0.0, 0.0], [0.2, 0.0, 0.0]],
    );
    assert_eq!(
        Sum::builder(Arc::clone(&topology))
            .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
            .with_part(key("test.other"), Quadratic::new(&other, 1.0))
            .build()
            .unwrap_err(),
        SumError::TopologyMismatch {
            part: key("test.other")
        }
    );
    // Prefixes can make a key too long.
    let long = ComponentKey::new(format!("test.{}", "l".repeat(MAX_KEY_LEN - 10))).unwrap();
    let error = Sum::builder(Arc::clone(&topology))
        .with_part(long.clone(), Split::new(&structure))
        .with_prefixed_components(true)
        .build()
        .unwrap_err();
    let prefixed = format!("{}.test.a", long.as_str());
    let cause = ComponentKey::new(prefixed.clone()).unwrap_err();
    assert_eq!(
        error,
        SumError::Key {
            part: long.clone(),
            error: cause.clone(),
        }
    );
    assert_eq!(
        error.to_string(),
        format!("Cannot prefix the components of the {long} part.")
    );
    let source = std::error::Error::source(&error).unwrap();
    assert_eq!(source.to_string(), cause.to_string());
    assert!(source.downcast_ref::<KeyError>().is_some());
    assert_eq!(cause.text(), prefixed);
}

#[test]
fn build_errors_are_sentences() {
    assert_eq!(SumError::Empty.to_string(), "The sum has no parts.");
    assert_eq!(
        SumError::DuplicateLabel(key("test.bowl")).to_string(),
        "Two parts of the sum are labeled \"test.bowl\"."
    );
    assert_eq!(
        SumError::TopologyMismatch {
            part: ComponentKey::SOLVATION
        }
        .to_string(),
        "The solvation part has a different topology layout."
    );
    assert_eq!(
        SumError::DuplicateComponent {
            key: ComponentKey::VAN_DER_WAALS,
            part: key("alpb.model"),
        }
        .to_string(),
        "The \"alpb.model\" part repeats the van der Waals component."
    );
}

#[test]
fn undeclared_components_fail_at_evaluation() {
    let structure = start();
    let view = structure.as_structure_view();
    let mut liar = Split::new(&structure);
    liar.reported = Some(vec![key("test.a"), key("test.c")]);
    let mut hiding = Split::new(&structure);
    hiding.keys.clear();
    hiding.reported = Some(vec![key("test.a"), key("test.b")]);
    let expected = |label: &'static str| EvaluationError::UndeclaredComponents { part: key(label) };
    for (label, potential) in [("test.liar", liar), ("test.hiding", hiding)] {
        let sum = Sum::builder(structure.shared_topology())
            .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
            .with_part(key(label), potential)
            .build()
            .unwrap();
        assert_eq!(sum.energy(view), Err(expected(label)));
        assert_eq!(sum.evaluate(view), Err(expected(label)));
        assert_eq!(
            sum.evaluate_into(view, &mut Workspace::new()),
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
            key("test.constant"),
            EnergyOnly {
                topology: structure.shared_topology(),
                energy: 3.0,
            },
        )
        .with_part(
            key("test.probe"),
            Probe {
                inner: Split::new(&structure),
                calls: Arc::clone(&calls),
            },
        )
        .build()
        .unwrap();
    let energy = sum.energy(view).unwrap();
    assert_eq!(
        energy
            .component(&key("test.constant"))
            .unwrap()
            .into_value(),
        3.0
    );
    assert_eq!(calls.energy.load(Ordering::Relaxed), 1);
    assert_eq!(calls.evaluate.load(Ordering::Relaxed), 0);
    assert_eq!(calls.evaluate_into.load(Ordering::Relaxed), 0);
    assert!(sum.capabilities().cheap_energy());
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
        builder = builder.with_part(key(label), Arc::clone(potential));
    }
    let sum = builder.build().unwrap();
    let mut expected = vec![Vector3::zero(); 3];
    for potential in &parts {
        let evaluation = potential.evaluate(view).unwrap();
        for (total, g) in expected.iter_mut().zip(evaluation.gradient().into_value()) {
            *total += *g;
        }
    }
    calls.evaluate.store(0, Ordering::Relaxed);
    let mut workspace = Workspace::new();
    let energy = sum.evaluate_into(view, &mut workspace).unwrap();
    assert_eq!(workspace.gradient().into_value(), expected);
    assert_eq!(calls.evaluate_into.load(Ordering::Relaxed), 1);
    assert_eq!(calls.evaluate.load(Ordering::Relaxed), 0);
    // Each part kept its own child workspace.
    assert_eq!(workspace.part(2).gradient().into_value().len(), 3);
    assert_eq!(
        energy.total().into_value(),
        energy
            .components()
            .iter()
            .map(|c| c.energy().into_value())
            .sum::<f64>()
    );
    // Its parts are given the sum's run.
    calls.threads.lock().unwrap().clear();
    let run = Run::new().with_executor(&Claimed(7));
    let again = sum.evaluate_into_with(view, &mut workspace, run).unwrap();
    assert_eq!(again, energy);
    assert_eq!(workspace.gradient().into_value(), expected);
    assert_eq!(*calls.threads.lock().unwrap(), [7]);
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
    let atom = structure.topology().atom_ids()[0];
    let singular = EvaluationError::InvalidGeometry {
        term: TermKey::new("test.wall").unwrap(),
        atoms: vec![atom],
        kind: SingularGeometry::CoincidentAtoms,
    };
    let failing = |error: &EvaluationError| Failing {
        topology: structure.shared_topology(),
        error: error.clone(),
    };
    let sum = Sum::builder(structure.shared_topology())
        .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
        .with_part(key("test.first"), failing(&singular))
        .with_part(
            key("test.second"),
            failing(&EvaluationError::NonFiniteEnergy),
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
        kekule::smiles::to_topology("CCO").unwrap(),
        &[[0.0; 3], [0.1, 0.0, 0.0], [0.2, 0.0, 0.0]],
    );
    let mismatch = Err(EvaluationError::TopologyMismatch(
        TopologyMismatch::Structure,
    ));
    assert_eq!(sum.energy(other.as_structure_view()), mismatch.clone());
    assert_eq!(
        sum.evaluate_into(other.as_structure_view(), &mut Workspace::new()),
        mismatch
    );
}

#[test]
fn capabilities_combine_periodic_cells_by_and_cheap_energy_by_or() {
    let structure = start();
    let capable = |capabilities| Capable {
        inner: Quadratic::new(&structure, 1.0),
        capabilities,
    };
    let periodic = Capabilities::new().with_periodic_cells(true);
    let cheap = Capabilities::new().with_cheap_energy(true);
    let both = periodic.with_cheap_energy(true);
    let combined = |a, b| {
        Sum::builder(structure.shared_topology())
            .with_part(key("test.a"), capable(a))
            .with_part(key("test.b"), capable(b))
            .build()
            .unwrap()
            .capabilities()
    };
    assert_eq!(combined(periodic, periodic), periodic);
    assert_eq!(combined(periodic, both), both);
    assert_eq!(combined(both, cheap), cheap);
    assert_eq!(combined(periodic, Capabilities::new()), Capabilities::new());
    assert_eq!(combined(Capabilities::new(), cheap), cheap);
}

#[test]
fn sums_nest_and_minimize() {
    let structure = start();
    let inner = Sum::builder(structure.shared_topology())
        .with_part(key("test.split"), Split::new(&structure))
        .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
        .build()
        .unwrap();
    let outer = Sum::builder(structure.shared_topology())
        .with_part(key("test.inner"), inner.clone())
        .with_part(key("test.cached"), Cached(Quadratic::new(&structure, 3.0)))
        .with_prefixed_components(true)
        .build()
        .unwrap();
    assert_eq!(
        outer.component_keys(),
        [
            key("test.inner.test.a"),
            key("test.inner.test.b"),
            key("test.inner.test.bowl"),
            key("test.cached"),
        ]
    );
    let view = structure.as_structure_view();
    assert_into_matches(&outer, view, &mut Workspace::new());
    let result = minimize(&outer, view, &MinimizeOptions::default()).unwrap();
    assert_eq!(result.status(), MinimizationStatus::Converged);
    let final_energy = result.final_evaluation().energy();
    assert_eq!(final_energy.components().len(), 4);
    assert!(final_energy.total().into_value() < outer.energy(view).unwrap().total().into_value());
    assert_eq!(
        result.initial_energy().component(&key("test.cached")),
        Some(Quantity::new(
            Cached(Quadratic::new(&structure, 3.0))
                .energy(view)
                .unwrap()
                .total()
                .into_value(),
            CANONICAL_ENERGY_UNIT
        ))
    );
}
