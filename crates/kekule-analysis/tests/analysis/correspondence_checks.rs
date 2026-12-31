//! Building explicit and same-layout atom correspondences.

use kekule_analysis::alignment::*;
use kekule_analysis::diagnostics::AnalysisErrorKind;
use kekule_core::diagnostics::TopologyMismatch;
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, TopologyEditor};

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
            analysis_kind(AtomCorrespondence::from_pairs(
                moving.shared_topology(),
                reference.shared_topology(),
                input
            )),
            AnalysisErrorKind::InvalidAtom {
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
            matches!(analysis_kind(AtomCorrespondence::from_pairs(moving.shared_topology(), reference.shared_topology(), [(a,b), repeated])), AnalysisErrorKind::DuplicateAtom { side: actual, pair_index: 1, .. } if actual == side)
        );
    }
}

#[test]
fn correspondence_accepts_its_layouts_but_rejects_independent_layouts() {
    let moving = structure(&points());
    let reference = structure(&points());
    let correspondence =
        AtomCorrespondence::from_same_layout(moving.shared_topology(), reference.shared_topology())
            .unwrap();
    assert!(moving
        .topology()
        .shares_layout(correspondence.moving_topology()));
    assert!(kekule_analysis::alignment::fit(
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
        analysis_kind(kekule_analysis::alignment::fit(
            rebuilt.as_structure_view(),
            reference.as_structure_view(),
            &correspondence,
            Default::default()
        )),
        AnalysisErrorKind::TopologyMismatch(TopologyMismatch::Moving)
    ));
    assert!(matches!(
        analysis_kind(kekule_analysis::alignment::fit(
            moving.as_structure_view(),
            rebuilt.as_structure_view(),
            &correspondence,
            Default::default()
        )),
        AnalysisErrorKind::TopologyMismatch(TopologyMismatch::Reference)
    ));
}
