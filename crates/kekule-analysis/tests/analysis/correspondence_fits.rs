//! Superposition through explicit atom correspondences between independent
//! layouts.

use kekule_analysis::alignment::{AlignmentOptions, AtomCorrespondence, PeriodicPolicy, Weighting};
use kekule_analysis::diagnostics::AnalysisErrorKind;
use kekule_core::diagnostics::TopologyMismatch;
use kekule_core::math::{Point3, Vector3};
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::AtomSelection;
use kekule_core::topology::TopologyEditor;

use crate::errors::analysis_kind;

fn structure(points: &[Point3]) -> Structure {
    let mut editor = TopologyEditor::new();
    let mut previous = None;
    for _ in points {
        let atom = editor
            .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
            .unwrap();
        if let Some(previous) = previous {
            editor.add_bond(previous, atom, BondOrder::Single).unwrap();
        }
        previous = Some(atom);
    }
    Structure::new(
        editor.finish().unwrap().0,
        Positions::from_nm(points).unwrap(),
    )
    .unwrap()
}

fn points() -> [Point3; 4] {
    [
        Point3::new(0., 0., 0.),
        Point3::new(2., 0., 0.),
        Point3::new(0., 3., 0.),
        Point3::new(0., 0., 4.),
    ]
}

fn transformed(p: Point3) -> Point3 {
    Point3::new(-p.y + 2., p.x - 3., p.z + 1.)
}

fn pairs(
    moving: &Structure,
    reference: &Structure,
    order: &[(usize, usize)],
) -> AtomCorrespondence {
    AtomCorrespondence::from_pairs(
        moving.shared_topology(),
        reference.shared_topology(),
        order.iter().map(|&(a, b)| {
            (
                moving.topology().atom_ids().nth(a).unwrap(),
                reference.topology().atom_ids().nth(b).unwrap(),
            )
        }),
    )
    .unwrap()
}

#[test]
fn independent_layouts_align_without_changing_identity_or_coordinates() {
    let moving = structure(&points());
    let reference = structure(&points().map(transformed));
    let before = (moving.clone(), reference.clone());
    let correspondence =
        AtomCorrespondence::from_same_layout(moving.shared_topology(), reference.shared_topology())
            .unwrap();
    assert_eq!(correspondence.len(), 4);
    assert!(!correspondence.is_empty());
    let selection = AtomSelection::all(moving.shared_topology());
    assert_eq!(
        analysis_kind(kekule_analysis::alignment::fit(
            moving.as_structure_view(),
            reference.as_structure_view(),
            &selection,
            Default::default()
        )),
        AnalysisErrorKind::TopologyMismatch(TopologyMismatch::Reference)
    );
    let fit = kekule_analysis::alignment::fit(
        moving.as_structure_view(),
        reference.as_structure_view(),
        &correspondence,
        Default::default(),
    )
    .unwrap();
    assert!(fit.rmsd.as_angstrom() < 1e-10);
    for p in points() {
        assert!((fit.transform.transform_point(p) - transformed(p)).norm() < 1e-12);
    }
    assert_eq!((moving, reference), before);
}

#[test]
fn correspondence_weights_follow_pairs_and_share_existing_numerical_kernel() {
    let moving = structure(&points());
    let mut target = points().map(transformed);
    target[2].x += 0.4;
    let reference = structure(&target);
    let order = [(3, 3), (0, 0), (2, 2), (1, 1)];
    let correspondence = pairs(&moving, &reference, &order);
    let weights = [8., 1., 4., 2.];
    let options = AlignmentOptions {
        weighting: Weighting::Explicit(&weights),
        ..AlignmentOptions::default()
    };
    let fit = kekule_analysis::alignment::fit(
        moving.as_structure_view(),
        reference.as_structure_view(),
        &correspondence,
        options,
    )
    .unwrap();
    let reference_on_shared_topology =
        Structure::new(moving.shared_topology(), reference.positions().clone()).unwrap();
    let reordered_weights = [1., 2., 4., 8.];
    let expected = kekule_analysis::alignment::fit(
        moving.as_structure_view(),
        reference_on_shared_topology.as_structure_view(),
        &AtomSelection::all(moving.shared_topology()),
        AlignmentOptions {
            weighting: Weighting::Explicit(&reordered_weights),
            ..AlignmentOptions::default()
        },
    )
    .unwrap();
    assert!((fit.rmsd.as_nm() - expected.rmsd.as_nm()).abs() < 1e-12);
    for p in points() {
        assert!(
            (fit.transform.transform_point(p) - expected.transform.transform_point(p)).norm()
                < 1e-12
        );
    }
    assert!(fit.rmsd.as_nm() > 0.01);
    for weights in [&[1., 2.][..], &[1., 0., 1., 1.], &[1., f64::NAN, 1., 1.]] {
        assert!(kekule_analysis::alignment::fit(
            moving.as_structure_view(),
            reference.as_structure_view(),
            &correspondence,
            AlignmentOptions {
                weighting: Weighting::Explicit(weights),
                ..AlignmentOptions::default()
            }
        )
        .is_err());
    }
}

#[test]
fn explicit_pairs_preserve_order_and_fit_reordered_partial_structures_in_mixed_units() {
    let source = points();
    let moving = structure(&source);
    let target = [
        transformed(source[2]),
        transformed(source[0]),
        Point3::new(100., 100., 100.),
        transformed(source[3]),
        transformed(source[1]),
    ];
    let mut reference = structure(&target);
    // Keep the same physical positions while exercising a different input unit.
    reference = Structure::new(
        reference.shared_topology(),
        Positions::from_angstrom(target.map(|p| Point3::new(p.x * 10., p.y * 10., p.z * 10.)))
            .unwrap(),
    )
    .unwrap();
    assert!(matches!(
        analysis_kind(AtomCorrespondence::from_same_layout(
            moving.shared_topology(),
            reference.shared_topology()
        )),
        AnalysisErrorKind::LayoutMismatch
    ));
    let order = [(3, 3), (0, 1), (2, 0), (1, 4)];
    let correspondence = pairs(&moving, &reference, &order);
    assert_eq!(
        correspondence.index_pairs(),
        order.map(|(a, b)| (
            moving.topology().atom_ids().nth(a).unwrap(),
            reference.topology().atom_ids().nth(b).unwrap()
        ))
    );
    let fit = kekule_analysis::alignment::fit(
        moving.as_structure_view(),
        reference.as_structure_view(),
        &correspondence,
        Default::default(),
    )
    .unwrap();
    assert_eq!(fit.selected_atom_count, 4);
    for p in source {
        assert!((fit.transform.transform_point(p) - transformed(p)).norm() < 1e-12);
    }
}

#[test]
fn correspondence_retains_alignment_geometry_and_periodic_rejections() {
    let mut moving = structure(&points());
    let reference = structure(&[Point3::new(0., 0., 0.); 4]);
    let correspondence = pairs(&moving, &reference, &[(0, 0), (1, 1), (2, 2), (3, 3)]);
    assert!(matches!(
        analysis_kind(kekule_analysis::alignment::fit(
            moving.as_structure_view(),
            reference.as_structure_view(),
            &correspondence,
            Default::default()
        )),
        AnalysisErrorKind::DegenerateGeometry { .. }
    ));
    let short = pairs(&moving, &reference, &[(0, 0), (1, 1)]);
    assert!(matches!(
        analysis_kind(kekule_analysis::alignment::fit(
            moving.as_structure_view(),
            reference.as_structure_view(),
            &short,
            Default::default()
        )),
        AnalysisErrorKind::InsufficientSelectedAtoms { selected: 2, .. }
    ));
    let empty = pairs(&moving, &reference, &[]);
    assert!(empty.is_empty());
    assert!(matches!(
        analysis_kind(kekule_analysis::alignment::fit(
            moving.as_structure_view(),
            reference.as_structure_view(),
            &empty,
            Default::default()
        )),
        AnalysisErrorKind::InsufficientSelectedAtoms { selected: 0, .. }
    ));
    moving.geometry_mut().set_cell(Some(
        kekule_core::math::PeriodicCell::new(
            [
                Vector3::new(10., 0., 0.),
                Vector3::new(0., 10., 0.),
                Vector3::new(0., 0., 10.),
            ],
            [true; 3],
        )
        .unwrap(),
    ));
    assert!(matches!(
        analysis_kind(kekule_analysis::alignment::fit(
            moving.as_structure_view(),
            reference.as_structure_view(),
            &correspondence,
            AlignmentOptions {
                periodic_policy: PeriodicPolicy::RejectPeriodic,
                ..AlignmentOptions::default()
            }
        )),
        AnalysisErrorKind::PeriodicCoordinates { moving: true, .. }
    ));
}
