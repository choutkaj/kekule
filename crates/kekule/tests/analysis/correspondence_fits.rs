//! Superposition through explicit atom correspondences between independent
//! layouts.

use kekule::alignment::{AlignmentError, AlignmentOptions, AtomCorrespondence, Weighting};
use kekule::diagnostics::TopologyMismatch;
use kekule::math::Point3;
use kekule::molecule::{Atom, BondOrder, Element, MoleculeEditor};
use kekule::structure::{Positions, Structure};
use kekule::topology::{AtomSelection, Topology};
use kekule::units::{Quantity, NANOMETER};

fn structure(points: &[Point3]) -> Structure {
    let mut editor = MoleculeEditor::new();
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
        Topology::from_molecule(editor.finish().unwrap().clone()).unwrap(),
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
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
                moving.topology().atom_ids()[a],
                reference.topology().atom_ids()[b],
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
        kekule::alignment::fit(
            moving.as_structure_view(),
            reference.as_structure_view(),
            &selection,
            Default::default()
        ),
        Err(AlignmentError::TopologyMismatch(
            TopologyMismatch::Reference
        ))
    );
    let fit = kekule::alignment::fit(
        moving.as_structure_view(),
        reference.as_structure_view(),
        &correspondence,
        Default::default(),
    )
    .unwrap();
    assert!(fit.rmsd().as_angstrom() < 1e-10);
    for p in points() {
        assert!((fit.transform().transform_point(p) - transformed(p)).norm() < 1e-12);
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
    let options = AlignmentOptions::default().with_weighting(Weighting::Explicit(&weights));
    let fit = kekule::alignment::fit(
        moving.as_structure_view(),
        reference.as_structure_view(),
        &correspondence,
        options,
    )
    .unwrap();
    let reference_on_shared_topology =
        Structure::new(moving.shared_topology(), reference.positions().clone()).unwrap();
    let reordered_weights = [1., 2., 4., 8.];
    let expected = kekule::alignment::fit(
        moving.as_structure_view(),
        reference_on_shared_topology.as_structure_view(),
        &AtomSelection::all(moving.shared_topology()),
        AlignmentOptions::default().with_weighting(Weighting::Explicit(&reordered_weights)),
    )
    .unwrap();
    assert!((fit.rmsd().as_nm() - expected.rmsd().as_nm()).abs() < 1e-12);
    for p in points() {
        assert!(
            (fit.transform().transform_point(p) - expected.transform().transform_point(p)).norm()
                < 1e-12
        );
    }
    assert!(fit.rmsd().as_nm() > 0.01);
    for weights in [&[1., 2.][..], &[1., 0., 1., 1.], &[1., f64::NAN, 1., 1.]] {
        assert!(kekule::alignment::fit(
            moving.as_structure_view(),
            reference.as_structure_view(),
            &correspondence,
            AlignmentOptions::default().with_weighting(Weighting::Explicit(weights))
        )
        .is_err());
    }
}
