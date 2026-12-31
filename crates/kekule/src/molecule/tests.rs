//! Stereo validation that needs drafts holding stereo the checked edits
//! reject: crate-internal unchecked insertion and the represented-stereo
//! validator. Tests over the public API live in `tests/molecule_model.rs`.
use crate::diagnostics::{EditError, EditErrorKind};
use crate::test_fixtures::{carbon, coordinate_axis_graph, element_atom, read_smiles};
use crate::topology::{AtomIndex, PrunedStereo, TopologyEditor};
use crate::{
    molecule::BondOrder,
    stereo::{
        AxisOrientation, AxisStereo, DoubleBondOrientation, DoubleBondStereo, StereoCarrier,
        StereoElement, StereoElementKind, StereoGroup, StereoGroupKind, StereoViolation,
    },
};

/// The error publishing `editor` fails with.
fn finish_error(editor: TopologyEditor) -> EditError {
    editor
        .finish()
        .map(|_| ())
        .expect_err("the draft should not publish")
        .into_parts()
        .0
}

#[test]
fn checked_stereo_rejects_duplicate_tetrahedral_carriers_transactionally() {
    let molecule = read_smiles("F[C@](Cl)(Br)I").unwrap();
    let (id, element) = molecule.stereo_elements().next().unwrap();
    let element = element.clone();
    let mut editor = molecule.edit();
    {
        let mut invalid = element.clone();
        let StereoElementKind::Tetrahedral(stereo) = &mut invalid.kind else {
            unreachable!();
        };
        stereo.carriers[3] = stereo.carriers[0];
        let before = editor.clone();
        assert!(matches!(
            editor
                .add_stereo_element(invalid.clone())
                .as_ref()
                .map_err(EditError::kind),
            Err(EditErrorKind::InvalidStereo(_))
        ));
        assert!(matches!(
            editor
                .replace_stereo_element(id, invalid.clone())
                .as_ref()
                .map_err(EditError::kind),
            Err(EditErrorKind::InvalidStereo(_))
        ));
        assert_eq!(editor, before);

        let mut unchecked = before.clone();
        *unchecked.graph_mut().stereo_element_mut(id).unwrap() = invalid;
        assert!(matches!(
            finish_error(unchecked).kind(),
            EditErrorKind::InvalidStereo(_)
        ));
    }
}

#[test]
fn axis_stereo_rejects_duplicate_and_same_endpoint_references() {
    let (molecule, _, axis) = coordinate_axis_graph(true);
    for carriers in [
        [StereoCarrier::Atom(AtomIndex::new(2)); 2],
        [
            StereoCarrier::Atom(AtomIndex::new(2)),
            StereoCarrier::Atom(AtomIndex::new(3)),
        ],
        [
            StereoCarrier::ImplicitHydrogen,
            StereoCarrier::Atom(AtomIndex::new(4)),
        ],
    ] {
        let mut editor = molecule.edit();
        let invalid = StereoElement::new(StereoElementKind::Axis(AxisStereo {
            axis,
            carriers,
            orientation: Some(AxisOrientation::Clockwise),
        }));
        let before = editor.clone();
        assert!(matches!(
            editor
                .add_stereo_element(invalid.clone())
                .as_ref()
                .map_err(EditError::kind),
            Err(EditErrorKind::InvalidStereo(_))
        ));
        assert_eq!(editor, before);
        editor.graph_mut().push_stereo_element(invalid);
        assert!(crate::topology::validate_represented_stereo_in(editor.graph()).is_err());
        assert!(matches!(
            finish_error(editor).kind(),
            EditErrorKind::InvalidStereo(_)
        ));
    }
}

#[test]
fn stereo_focus_is_unique_and_rejection_preserves_groups() {
    let molecule = read_smiles("F[C@H](Cl)[C@H](F)Cl").unwrap();
    let mut editor = molecule.into_editor();
    let ids = editor
        .stereo_elements()
        .map(|(id, _)| id)
        .collect::<Vec<_>>();
    let group = editor
        .add_stereo_group(StereoGroup {
            kind: StereoGroupKind::Relative,
            members: ids.clone(),
        })
        .unwrap();
    let first = editor.stereo_element(ids[0]).unwrap().clone();
    for unknown in [false, true] {
        let mut duplicate = first.clone();
        duplicate.group = None;
        if unknown {
            let StereoElementKind::Tetrahedral(stereo) = &mut duplicate.kind else {
                unreachable!()
            };
            stereo.orientation = None;
        }
        let before = editor.clone();
        assert!(matches!(
            editor
                .add_stereo_element(duplicate.clone())
                .as_ref()
                .map_err(EditError::kind),
            Err(EditErrorKind::InvalidStereo(_))
        ));
        duplicate.group = Some(group);
        assert!(matches!(
            editor
                .replace_stereo_element(ids[1], duplicate.clone())
                .as_ref()
                .map_err(EditError::kind),
            Err(EditErrorKind::InvalidStereo(_))
        ));
        assert_eq!(editor, before);
        assert_eq!(editor.stereo_group(group).unwrap().members, ids);

        let mut unchecked = editor.clone();
        *unchecked.graph_mut().stereo_element_mut(ids[1]).unwrap() = duplicate;
        let issue = StereoViolation::DuplicateStereoFocus {
            element: ids[1],
            previous: ids[0],
        };
        assert!(
            crate::topology::validate_represented_stereo_in(unchecked.graph())
                .map_err(violations)
                .unwrap_err()
                .contains(&issue)
        );
        assert_eq!(finish_error(unchecked), EditError::invalid_stereo(issue));
    }
    // Replacing the existing focus is the supported way to update an assertion.
    let mut replacement = first;
    let StereoElementKind::Tetrahedral(stereo) = &mut replacement.kind else {
        unreachable!()
    };
    stereo.orientation = None;
    editor.replace_stereo_element(ids[0], replacement).unwrap();
    assert_eq!(editor.stereo_group(group).unwrap().members, ids);
    assert!(editor
        .stereo_element(ids[0])
        .unwrap()
        .is_explicitly_unknown());
}

#[test]
fn tetrahedral_stereo_requires_complete_explicit_neighbor_coverage() {
    let molecule = read_smiles("F[C@](Cl)(Br)I").unwrap();
    let mut editor = molecule.into_editor();
    let (id, element) = editor.stereo_elements().next().unwrap();
    let element = element.clone();
    let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
        unreachable!()
    };
    let center = stereo.center;
    let extra = editor.add_atom(carbon()).unwrap();
    // The public edit prunes the assertion the new neighbor invalidates.
    let mut pruning = editor.clone();
    pruning.add_bond(center, extra, BondOrder::Single).unwrap();
    assert_eq!(
        pruning.pruned_stereo(),
        [PrunedStereo::Tetrahedral { center }]
    );
    assert_eq!(pruning.stereo_elements().count(), 0);
    assert!(matches!(
        pruning
            .add_stereo_element(element.clone())
            .as_ref()
            .map_err(EditError::kind),
        Err(EditErrorKind::InvalidStereo(_))
    ));
    // Crate-internal insertion keeps the assertion for transforms that
    // rewrite carriers themselves; validation and publication catch it.
    editor
        .add_bond_unpruned(center, extra, BondOrder::Single)
        .unwrap();
    let before = editor.clone();
    assert!(matches!(
        editor
            .replace_stereo_element(id, element.clone())
            .as_ref()
            .map_err(EditError::kind),
        Err(EditErrorKind::InvalidStereo(_))
    ));
    assert_eq!(editor, before);
    assert!(
        crate::topology::validate_represented_stereo_in(editor.graph())
            .map_err(violations)
            .unwrap_err()
            .contains(&StereoViolation::UnrepresentedTetrahedralNeighbor {
                element: id,
                center,
                neighbor: extra
            })
    );
    assert!(matches!(
        finish_error(editor.clone()).kind(),
        EditErrorKind::InvalidStereo(_)
    ));
    editor.remove_stereo_element(id).unwrap();
    assert!(matches!(
        editor
            .add_stereo_element(element)
            .as_ref()
            .map_err(EditError::kind),
        Err(EditErrorKind::InvalidStereo(_))
    ));

    // The multiple bond is one spatial ligand; a sulfoxide's fourth carrier
    // is its lone pair, and all three explicit neighbors remain represented.
    let sulfoxide = read_smiles("C[S@](=O)CC").unwrap();
    crate::topology::validate_represented_stereo_in(sulfoxide.graph()).unwrap();
    sulfoxide.into_editor().finish().unwrap();
}

#[test]
fn stereo_bond_endpoints_reject_more_than_two_explicit_substituents() {
    for order in [BondOrder::Single, BondOrder::Double] {
        let mut editor = TopologyEditor::new();
        let atoms = ["C", "C", "F", "Cl", "Br", "I"]
            .map(|symbol| editor.add_atom(element_atom(symbol)).unwrap());
        let focus = editor.add_bond(atoms[0], atoms[1], order).unwrap();
        for neighbor in &atoms[2..5] {
            editor
                .add_bond(atoms[0], *neighbor, BondOrder::Single)
                .unwrap();
        }
        editor
            .add_bond(atoms[1], atoms[5], BondOrder::Single)
            .unwrap();
        let kind = if order == BondOrder::Double {
            StereoElementKind::DoubleBond(DoubleBondStereo {
                bond: focus,
                left: atoms[0],
                right: atoms[1],
                left_carrier: StereoCarrier::Atom(atoms[2]),
                right_carrier: StereoCarrier::Atom(atoms[5]),
                orientation: Some(DoubleBondOrientation::Together),
            })
        } else {
            StereoElementKind::Axis(AxisStereo {
                axis: focus,
                carriers: [StereoCarrier::Atom(atoms[2]), StereoCarrier::Atom(atoms[5])],
                orientation: Some(AxisOrientation::Clockwise),
            })
        };
        let element = StereoElement::new(kind);
        let before = editor.clone();
        assert!(matches!(
            editor
                .add_stereo_element(element.clone())
                .as_ref()
                .map_err(EditError::kind),
            Err(EditErrorKind::InvalidStereo(_))
        ));
        assert_eq!(editor, before);
        editor.graph_mut().push_stereo_element(element);
        let issues = crate::topology::validate_represented_stereo_in(editor.graph())
            .map_err(violations)
            .unwrap_err();
        assert!(issues.iter().any(|issue| matches!(issue,
            StereoViolation::DoubleBondEndpointOvercoordinated { endpoint, substituent_count: 3, .. }
                | StereoViolation::AxisEndpointOvercoordinated { endpoint, substituent_count: 3, .. }
                if *endpoint == atoms[0]
        )));
        assert!(matches!(
            finish_error(editor).kind(),
            EditErrorKind::InvalidStereo(_)
        ));
    }
}

/// The stereo violations an invalid-stereo error holds.
fn violations(error: EditError) -> Vec<StereoViolation> {
    match error.kind() {
        EditErrorKind::InvalidStereo(violations) => violations.clone(),
        kind => panic!("expected invalid stereo, got {kind:?}"),
    }
}
