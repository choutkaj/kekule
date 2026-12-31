//! Sums of potentials.

use std::sync::atomic::Ordering;
use std::sync::Arc;

use kekule::diagnostics::TopologyMismatch;
use kekule::math::Vector3;
use kekule::parallel::Run;
use kekule::topology::AtomIndex;
use kekule::units::MolarEnergy;
use kekule_potentials::{
    minimize, ComponentKey, Energy, EnergyComponent, EvaluationError, EvaluationErrorKind,
    MinimizationStatus, MinimizeOptions, Potential, PotentialError, PotentialErrorKind,
    SingularGeometry, Sum, TermKey, Workspace, MAX_KEY_LEN,
};

use crate::support::{
    assert_into_matches, key, moved, start, structure_of, Cached, Calls, Claimed, EnergyOnly,
    Failing, Probe, Quadratic, Split,
};

fn energies(components: &[EnergyComponent]) -> Vec<(ComponentKey, f64)> {
    components
        .iter()
        .map(|c| (c.key.clone(), c.energy.as_kj_per_mol()))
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
        [(key("test.bowl"), expected.energy().total().as_kj_per_mol())]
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
    expected.push((key("test.bowl"), bowl.energy().total().as_kj_per_mol()));
    assert_eq!(energies(energy.components()), expected);
    let total: f64 = energy
        .components()
        .iter()
        .map(|c| c.energy.as_kj_per_mol())
        .sum();
    assert_eq!(energy.total().as_kj_per_mol(), total);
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
    assert_eq!(energy.components()[2].key, key("test.right.test.a"));
    assert_eq!(energy.components()[0].energy, energy.components()[2].energy);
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
    let kind = |error: PotentialError| error.kind().clone();
    let empty = Sum::builder(Arc::clone(&topology)).build().unwrap_err();
    assert_eq!(kind(empty), PotentialErrorKind::Empty);
    assert_eq!(
        kind(
            Sum::builder(Arc::clone(&topology))
                .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
                .with_part(key("test.bowl"), Quadratic::new(&structure, 2.0))
                .build()
                .unwrap_err()
        ),
        PotentialErrorKind::DuplicateLabel(key("test.bowl"))
    );
    assert_eq!(
        kind(
            Sum::builder(Arc::clone(&topology))
                .with_part(key("test.left"), Split::new(&structure))
                .with_part(key("test.right"), Split::new(&structure))
                .build()
                .unwrap_err()
        ),
        PotentialErrorKind::DuplicateComponent {
            key: key("test.a"),
            part: key("test.right"),
        }
    );
    // An undecomposed part's label is its component key.
    assert_eq!(
        kind(
            Sum::builder(Arc::clone(&topology))
                .with_part(key("test.split"), Split::new(&structure))
                .with_part(key("test.b"), Quadratic::new(&structure, 1.0))
                .build()
                .unwrap_err()
        ),
        PotentialErrorKind::DuplicateComponent {
            key: key("test.b"),
            part: key("test.b"),
        }
    );
    // A part repeating a key of its own.
    let mut repeating = Split::new(&structure);
    repeating.keys = vec![key("test.a"), key("test.a")];
    assert_eq!(
        kind(
            Sum::builder(Arc::clone(&topology))
                .with_part(key("test.split"), repeating)
                .build()
                .unwrap_err()
        ),
        PotentialErrorKind::DuplicateComponent {
            key: key("test.a"),
            part: key("test.split"),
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
                .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
                .with_part(key("test.other"), Quadratic::new(&other, 1.0))
                .build()
                .unwrap_err()
        ),
        PotentialErrorKind::PartTopologyMismatch {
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
        error.kind(),
        &PotentialErrorKind::PrefixedKey { part: long.clone() }
    );
    assert_eq!(
        error.to_string(),
        format!("Cannot prefix the components of the {long} part.")
    );
    let source = std::error::Error::source(&error).unwrap();
    assert_eq!(source.to_string(), cause.to_string());
    let source = source.downcast_ref::<PotentialError>().unwrap();
    assert_eq!(source, &cause);
    assert_eq!(
        cause.kind(),
        &PotentialErrorKind::InvalidKey {
            text: prefixed.into()
        }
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
            .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
            .with_part(key("test.bowl"), Quadratic::new(&structure, 2.0))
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
            .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
            .with_part(ComponentKey::SOLVATION, Quadratic::new(&other, 1.0))
            .build()
            .unwrap_err()
            .to_string(),
        "The solvation part has a different topology layout."
    );
    let van_der_waals = || {
        let mut part = Split::new(&structure);
        part.keys = vec![ComponentKey::VAN_DER_WAALS];
        part
    };
    assert_eq!(
        Sum::builder(Arc::clone(&topology))
            .with_part(key("test.vdw"), van_der_waals())
            .with_part(key("alpb.model"), van_der_waals())
            .build()
            .unwrap_err()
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
    let expected =
        |label: &'static str| EvaluationErrorKind::UndeclaredComponents { part: key(label) };
    let kind = |error: EvaluationError| error.kind().clone();
    for (label, potential) in [("test.liar", liar), ("test.hiding", hiding)] {
        let sum = Sum::builder(structure.shared_topology())
            .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
            .with_part(key(label), potential)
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
            .as_kj_per_mol(),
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
        builder = builder.with_part(key(label), Arc::clone(potential));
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
    // Its parts are given the sum's run.
    calls.threads.lock().unwrap().clear();
    let run = Run::new().with_executor(&Claimed(7));
    let again = sum.evaluate_into_with(view, &mut workspace, run).unwrap();
    assert_eq!(again, energy);
    assert_eq!(workspace.gradient(), expected);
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
    let atom = AtomIndex::new(0);
    let singular = EvaluationError::invalid_geometry(
        TermKey::new("test.wall").unwrap(),
        vec![atom],
        SingularGeometry::CoincidentAtoms,
    );
    let failing = |error: &EvaluationError| Failing {
        topology: structure.shared_topology(),
        error: error.clone(),
    };
    let sum = Sum::builder(structure.shared_topology())
        .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
        .with_part(key("test.first"), failing(&singular))
        .with_part(
            key("test.second"),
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
    assert_eq!(result.status, MinimizationStatus::Converged);
    let final_energy = result.final_evaluation.energy();
    assert_eq!(final_energy.components().len(), 4);
    assert!(
        final_energy.total().as_kj_per_mol() < outer.energy(view).unwrap().total().as_kj_per_mol()
    );
    assert_eq!(
        result.initial_energy.component(&key("test.cached")),
        Some(
            Cached(Quadratic::new(&structure, 3.0))
                .energy(view)
                .unwrap()
                .total()
        )
    );
}
