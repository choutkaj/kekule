//! Building explicit and same-layout atom correspondences.

use kekule::alignment::*;
use kekule::diagnostics::TopologyMismatch;
use kekule::math::Point3;
use kekule::molecule::{Atom, BondOrder, Element};
use kekule::structure::{Positions, Structure};
use kekule::topology::{AtomIndex, TopologyEditor};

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

#[test]
fn correspondence_rejects_invalid_and_duplicate_atoms_on_each_side() {
    let moving = structure(&points());
    let reference = structure(&points());
    let a = AtomIndex::new(0);
    let b = AtomIndex::new(0);
    let invalid = AtomIndex::new(99);
    for (side, input) in [
        (CorrespondenceSide::Moving, [(invalid, b)]),
        (CorrespondenceSide::Reference, [(a, invalid)]),
    ] {
        assert_eq!(
            AtomCorrespondence::from_pairs(
                moving.shared_topology(),
                reference.shared_topology(),
                input
            )
            .unwrap_err(),
            AlignmentError::InvalidAtom {
                side,
                pair_index: 0,
                atom: invalid
            }
        );
    }
    for (side, repeated) in [
        (CorrespondenceSide::Moving, (a, AtomIndex::new(1))),
        (CorrespondenceSide::Reference, (AtomIndex::new(1), b)),
    ] {
        assert!(
            matches!(AtomCorrespondence::from_pairs(moving.shared_topology(), reference.shared_topology(), [(a,b), repeated]), Err(AlignmentError::DuplicateAtom { side: actual, pair_index: 1, .. }) if actual == side)
        );
    }
}

#[test]
fn correspondence_accepts_perceived_snapshots_but_rejects_independent_layouts() {
    let mut moving = structure(&points());
    let mut reference = structure(&points());
    let correspondence =
        AtomCorrespondence::from_same_layout(moving.shared_topology(), reference.shared_topology())
            .unwrap();
    // Perception installs new snapshots that keep each layout.
    moving.perceive().unwrap();
    reference.perceive().unwrap();
    assert!(moving
        .topology()
        .shares_layout(correspondence.moving_topology()));
    assert!(kekule::alignment::fit(
        moving.as_structure_view(),
        reference.as_structure_view(),
        &correspondence,
        Default::default()
    )
    .is_ok());

    // An independently published equal topology is a different layout.
    let rebuilt = structure(&points());
    assert_eq!(rebuilt.topology(), correspondence.moving_topology());
    assert!(!rebuilt
        .topology()
        .shares_layout(correspondence.moving_topology()));
    assert!(matches!(
        kekule::alignment::fit(
            rebuilt.as_structure_view(),
            reference.as_structure_view(),
            &correspondence,
            Default::default()
        ),
        Err(AlignmentError::TopologyMismatch(TopologyMismatch::Moving))
    ));
    assert!(matches!(
        kekule::alignment::fit(
            moving.as_structure_view(),
            rebuilt.as_structure_view(),
            &correspondence,
            Default::default()
        ),
        Err(AlignmentError::TopologyMismatch(
            TopologyMismatch::Reference
        ))
    ));
}
