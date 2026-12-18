//! Workspaces, `evaluate_into`, capabilities, and pointer forwarding.

use std::sync::atomic::Ordering;
use std::sync::Arc;

use kekule::math::Vector3;
use kekule::units::{Quantity, CANONICAL_ENERGY_UNIT};
use kekule_potentials::{
    Capabilities, ComponentKey, Energy, EvaluationError, Potential, Sum, Workspace,
};

use crate::support::{
    assert_into_matches, key, moved, start, structure, Cached, Calls, Probe, Quadratic, Split,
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
        .with_part(
            key("test.cached"),
            Arc::new(Cached(Quadratic::new(&first, 1.5))) as Arc<dyn Potential>,
        )
        .with_part(
            key("test.split"),
            Arc::new(Split::new(&first)) as Arc<dyn Potential>,
        )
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
    }
    assert_eq!(calls.energy.load(Ordering::Relaxed), 4);
    assert_eq!(calls.evaluate_into.load(Ordering::Relaxed), 4);
    assert_eq!(calls.evaluate.load(Ordering::Relaxed), 4);
}
