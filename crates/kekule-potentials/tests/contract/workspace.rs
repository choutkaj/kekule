//! Workspaces, `evaluate_into`, capabilities, and pointer forwarding.

use std::error::Error;
use std::sync::atomic::Ordering;
use std::sync::Arc;

use kekule::diagnostics::Cancellation;
use kekule::math::Vector3;
use kekule::parallel::Run;
use kekule::units::{Quantity, CANONICAL_ENERGY_UNIT};
use kekule_potentials::{
    Capabilities, ComponentKey, Energy, EvaluationError, MinimizationError, Potential, Sum,
    Workspace,
};

use crate::support::{
    assert_into_matches, key, moved, start, structure, Cached, Calls, Claimed, Probe, Quadratic,
    Split,
};

#[test]
fn the_default_evaluate_into_matches_evaluate() {
    let structure = start();
    let mut workspace = Workspace::new();
    assert!(workspace.gradient().into_value().is_empty());
    assert_into_matches(
        &Quadratic::new(&structure, 2.0),
        structure.as_structure_view(),
        &mut workspace,
    );
    assert_into_matches(
        &Split::new(&structure),
        structure.as_structure_view(),
        &mut workspace,
    );
}

#[test]
fn overrides_match_evaluate() {
    let structure = start();
    let mut workspace = Workspace::new();
    let cached = Cached(Quadratic::new(&structure, 2.0));
    for _ in 0..2 {
        assert_into_matches(&cached, structure.as_structure_view(), &mut workspace);
    }
    assert_into_matches(
        &cached,
        moved(&structure, 0.2).as_structure_view(),
        &mut workspace,
    );
}

#[test]
fn one_workspace_serves_other_potentials_and_structures() {
    let first = start();
    let second = moved(&first, 0.3);
    let other = structure(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    let sum = Sum::builder(first.shared_topology())
        .with_part(key("test.cached"), Cached(Quadratic::new(&first, 1.5)))
        .with_part(key("test.split"), Split::new(&first))
        .build()
        .unwrap();
    let potentials: [(&dyn Potential, &kekule::structure::Structure); 6] = [
        (&Cached(Quadratic::new(&first, 1.0)), &first),
        (&sum, &second),
        (&Cached(Quadratic::new(&first, 4.0)), &first),
        (&Split::new(&first), &second),
        (&Cached(Quadratic::new(&other, 4.0)), &other),
        (&sum, &first),
    ];
    let mut shared = Workspace::new();
    for (potential, structure) in potentials {
        let view = structure.as_structure_view();
        assert_into_matches(potential, view, &mut shared);
        let mut fresh = Workspace::new();
        let energy = potential.evaluate_into(view, &mut fresh).unwrap();
        assert_eq!(energy, potential.evaluate_into(view, &mut shared).unwrap());
        assert_eq!(fresh.gradient(), shared.gradient());
    }
}

#[test]
fn scratch_and_parts_are_created_on_demand() {
    let mut workspace = Workspace::new();
    assert_eq!(*workspace.scratch::<u32>(), 0);
    *workspace.scratch::<u32>() = 7;
    assert_eq!(*workspace.scratch::<u32>(), 7);
    // Another type replaces the scratch.
    assert!(workspace.scratch::<String>().is_empty());
    workspace.scratch::<String>().push_str("cache");
    assert_eq!(*workspace.scratch::<u32>(), 0);
    let child = workspace.part(3);
    assert!(child.gradient().into_value().is_empty());
    assert_eq!(*child.scratch::<u8>(), 0);
    *workspace.part(1).scratch::<u8>() = 2;
    assert_eq!(*workspace.part(1).scratch::<u8>(), 2);
    assert_eq!(*workspace.part(3).scratch::<u8>(), 0);
    let debug = format!("{workspace:?}");
    assert!(debug.starts_with("Workspace"), "{debug}");
}

#[test]
fn begin_zeroes_and_finish_checks_the_gradient() {
    let structure = start();
    let view = structure.as_structure_view();
    let energy = Energy::new(Quantity::new(1.0, CANONICAL_ENERGY_UNIT)).unwrap();
    let mut workspace = Workspace::new();
    workspace.begin(3).fill(Vector3::new(1.0, 2.0, 3.0));
    assert_eq!(workspace.begin(3), [Vector3::zero(); 3]);
    assert_eq!(workspace.finish(view, energy.clone()), Ok(energy.clone()));
    workspace.begin(2);
    assert!(matches!(
        workspace.finish(view, energy.clone()),
        Err(EvaluationError::GradientCountMismatch(_))
    ));
    workspace.begin(3)[1] = Vector3::new(f64::NAN, 0.0, 0.0);
    assert_eq!(
        workspace.finish(view, energy),
        Err(EvaluationError::NonFiniteGradient {
            atom: structure.topology().atom_ids()[1]
        })
    );
    workspace.begin(3)[2] = Vector3::new(0.0, 3.0, 4.0);
    assert_eq!(workspace.max_gradient_norm().into_value(), 5.0);
}

#[test]
fn capabilities_start_empty_and_backends_declare_theirs() {
    let empty = Capabilities::new();
    assert!(!empty.periodic_cells() && !empty.cheap_energy());
    assert_eq!(Capabilities::default(), empty);
    let both = empty.with_periodic_cells(true).with_cheap_energy(true);
    assert!(both.periodic_cells() && both.cheap_energy());
    assert_eq!(
        both.with_periodic_cells(false).with_cheap_energy(false),
        empty
    );

    let structure = start();
    let bowl = Quadratic::new(&structure, 1.0);
    assert_eq!(bowl.capabilities(), empty);
    assert!(bowl.component_keys().is_empty());
}

#[test]
fn arc_and_box_forward_every_method() {
    let structure = start();
    let view = structure.as_structure_view();
    let calls = Arc::new(Calls::default());
    let probe = || Probe {
        inner: Split::new(&structure),
        calls: Arc::clone(&calls),
    };
    let pointers: [Box<dyn Potential>; 4] = [
        Box::new(Arc::new(probe())),
        Box::new(Box::new(probe())),
        Box::new(Arc::new(probe()) as Arc<dyn Potential>),
        Box::new(probe()) as Box<dyn Potential>,
    ];
    for pointer in &pointers {
        assert_eq!(
            pointer.component_keys(),
            [ComponentKey::new("test.a").unwrap(), key("test.b")]
        );
        assert!(pointer.capabilities().cheap_energy());
        assert!(pointer.topology().shares_layout(structure.topology()));
        pointer.energy(view).unwrap();
        pointer.evaluate_into(view, &mut Workspace::new()).unwrap();
        pointer.evaluate(view).unwrap();
        let run = Run::new().with_executor(&Claimed(5));
        pointer
            .evaluate_into_with(view, &mut Workspace::new(), run)
            .unwrap();
    }
    assert_eq!(calls.energy.load(Ordering::Relaxed), 4);
    // `evaluate_into_with` of the probe calls its `evaluate_into`.
    assert_eq!(calls.evaluate_into.load(Ordering::Relaxed), 8);
    assert_eq!(calls.evaluate.load(Ordering::Relaxed), 4);
    assert_eq!(*calls.threads.lock().unwrap(), [5; 4]);
}

#[test]
fn an_evaluation_under_a_run_matches_and_can_be_cancelled() {
    let structure = start();
    let view = structure.as_structure_view();
    let potential = Cached(Quadratic::new(&structure, 2.0));
    let mut workspace = Workspace::new();
    let evaluation = potential.evaluate(view).unwrap();
    let run = Run::new().with_executor(&Claimed(3));
    let energy = potential
        .evaluate_into_with(view, &mut workspace, run)
        .unwrap();
    assert_eq!(&energy, evaluation.energy());
    assert_eq!(workspace.gradient(), evaluation.gradient());

    let cancellation = Cancellation::new(|| true);
    let run = run.with_cancellation(&cancellation);
    let error = potential
        .evaluate_into_with(view, &mut workspace, run)
        .unwrap_err();
    assert!(matches!(error, EvaluationError::Cancelled(_)));
    assert_eq!(error, error.clone());
    assert_eq!(error.to_string(), "The evaluation stopped.");
    assert!(error.source().is_some());
    assert!(matches!(
        MinimizationError::from(error),
        MinimizationError::Cancelled(_)
    ));
}

#[test]
fn a_split_workspace_lends_scratch_gradient_and_parts_at_once() {
    let mut workspace = Workspace::new();
    *workspace.scratch::<Vec<Vector3>>() = vec![Vector3::new(1.0, 2.0, 3.0); 3];
    workspace.part(0).begin(3)[1] = Vector3::new(0.5, 0.0, 0.0);
    let split = workspace.begin_split::<Vec<Vector3>>(3);
    assert_eq!(split.gradient, [Vector3::zero(); 3]);
    // The potential reads its scratch while writing the gradient...
    split.gradient.copy_from_slice(split.scratch);
    // ...and a child's gradient while adding it in.
    let mut parts = split.parts;
    for (total, g) in split
        .gradient
        .iter_mut()
        .zip(parts.part(0).gradient().into_value())
    {
        *total += *g;
    }
    assert!(parts.part(4).gradient().into_value().is_empty());
    assert_eq!(
        workspace.gradient().into_value(),
        [
            Vector3::new(1.0, 2.0, 3.0),
            Vector3::new(1.5, 2.0, 3.0),
            Vector3::new(1.0, 2.0, 3.0)
        ]
    );
    // The scratch kept its contents; another type replaces it.
    assert_eq!(workspace.scratch::<Vec<Vector3>>().len(), 3);
    assert_eq!(*workspace.begin_split::<u8>(1).scratch, 0);
    assert!(workspace.scratch::<Vec<Vector3>>().is_empty());
}

/// Returns an evaluation of `other`, a structure with more atoms.
struct WrongCount {
    topology: Arc<kekule::topology::Topology>,
    other: kekule::structure::Structure,
}

impl Potential for WrongCount {
    fn topology(&self) -> &kekule::topology::Topology {
        &self.topology
    }

    fn evaluate(
        &self,
        _: kekule::structure::StructureView<'_>,
    ) -> Result<kekule_potentials::Evaluation, EvaluationError> {
        Quadratic::new(&self.other, 1.0).evaluate(self.other.as_structure_view())
    }
}

#[test]
fn the_default_evaluate_into_rejects_a_gradient_of_another_count() {
    let structure = start();
    let other = crate::support::structure_of(
        kekule::smiles::to_topology("CCCO").unwrap(),
        &[[0.0; 3], [0.1, 0.0, 0.0], [0.2, 0.0, 0.0], [0.3, 0.0, 0.0]],
    );
    let potential = WrongCount {
        topology: structure.shared_topology(),
        other,
    };
    let error = potential
        .evaluate_into(structure.as_structure_view(), &mut Workspace::new())
        .unwrap_err();
    match error {
        EvaluationError::GradientCountMismatch(mismatch) => {
            assert_eq!(
                mismatch.to_string(),
                kekule::diagnostics::LengthMismatch::new(
                    kekule::diagnostics::Countable::Gradient,
                    3,
                    4
                )
                .to_string()
            );
        }
        other => panic!("{other:?}"),
    }
}
