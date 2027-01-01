//! Validation, candidate detection and installation of represented stereo.

use crate::test_fixtures::{carbon, element_atom, insert_unchecked_stereo, oxygen};
use kekule_core::diagnostics::EditError;
use kekule_core::stereo::StereoViolation;
use kekule_core::{
    molecule::{BondOrder, ImplicitHydrogens},
    stereo::{
        AxisOrientation, AxisStereo, DoubleBondOrientation, DoubleBondStereo, StereoCarrier,
        StereoElement, StereoElementId, StereoElementKind, TetrahedralOrientation,
        TetrahedralStereo,
    },
};

#[test]
fn stereo_validation_reports_invalid_local_elements_without_mutating() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let a = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let b = mol
        .add_atom(element_atom("N"))
        .expect("atom identifier capacity");
    mol.add_bond(center, a, BondOrder::Single).expect("bond");
    let element = insert_unchecked_stereo(
        &mut mol,
        StereoElement::new(StereoElementKind::Tetrahedral(TetrahedralStereo {
            center,
            carriers: [StereoCarrier::Atom(a); 4],
            orientation: None,
        })),
    );
    // Inject nonadjacency through internal storage to test the diagnostic;
    // checked editing now rejects this malformed reference.
    let mut stored = mol
        .stereo_element(element)
        .expect("stored stereo element")
        .clone();
    let StereoElementKind::Tetrahedral(stereo) = &mut stored.kind else {
        unreachable!("test element is tetrahedral");
    };
    stereo.carriers[2] = StereoCarrier::Atom(b);
    mol.set_stereo_element_unchecked(element, stored);
    let mol = mol.into_unchecked();

    let error = kekule_core::topology::validate_represented_stereo(&mol)
        .expect_err("invalid stored stereo");

    assert!(mol.stereo_elements().next().is_some());
    // The one validator reports each element's first issue.
    assert_eq!(
        violations(&error),
        [StereoViolation::DuplicateTetrahedralCarrier {
            element,
            center,
            carrier: StereoCarrier::Atom(a),
        }]
    );
    assert!(mol
        .stereo_element(element)
        .expect("element")
        .is_explicitly_unknown());
}

#[test]
fn stereo_validation_checks_implicit_carrier_form_without_perception_state() {
    let mut tetrahedral = kekule_core::topology::TopologyEditor::new();
    let center = tetrahedral
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let mut atom_carriers = Vec::new();
    for symbol in ["F", "Cl", "Br"] {
        let carrier = tetrahedral
            .add_atom(element_atom(symbol))
            .expect("atom identifier capacity");
        tetrahedral
            .add_bond(center, carrier, BondOrder::Single)
            .expect("carrier bond");
        atom_carriers.push(StereoCarrier::Atom(carrier));
    }
    let mut carriers = atom_carriers.clone();
    carriers.push(StereoCarrier::ImplicitHydrogen);
    let hydrogen_element = tetrahedral
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: carriers.try_into().unwrap(),
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("tetrahedral stereo element");

    kekule_core::topology::validate_represented_stereo(tetrahedral.as_topology().unwrap())
        .expect("implicit hydrogen availability is chemically interpretive");

    tetrahedral
        .remove_stereo_element(hydrogen_element)
        .expect("remove hydrogen-carrier element");
    // A lone-pair carrier stands where the center has no implicit hydrogen.
    tetrahedral
        .atom_mut(center)
        .unwrap()
        .set_hydrogens(ImplicitHydrogens::Fixed(0));
    atom_carriers.push(StereoCarrier::ImplicitLonePair);
    tetrahedral
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: atom_carriers.try_into().unwrap(),
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("tetrahedral stereo element");
    tetrahedral
        .validate_stereo()
        .expect("implicit lone-pair availability is chemically interpretive");

    let mut double_bond = kekule_core::topology::TopologyEditor::new();
    let left = double_bond
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let right = double_bond
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let bond = double_bond
        .add_bond(left, right, BondOrder::Double)
        .expect("double bond");
    let double_element = insert_unchecked_stereo(
        &mut double_bond,
        StereoElement::new(StereoElementKind::DoubleBond(DoubleBondStereo {
            bond,
            left,
            right,
            left_carrier: StereoCarrier::ImplicitHydrogen,
            right_carrier: StereoCarrier::ImplicitLonePair,
            orientation: Some(DoubleBondOrientation::Together),
        })),
    );

    let error =
        kekule_core::topology::validate_represented_stereo(double_bond.as_topology().unwrap())
            .expect_err("unavailable double-bond carriers should be reported");
    assert_eq!(
        violations(&error),
        vec![StereoViolation::UnsupportedDoubleBondCarrier {
            element: double_element,
            endpoint: right,
            carrier: StereoCarrier::ImplicitLonePair,
        }]
    );

    let mut axis = kekule_core::topology::TopologyEditor::new();
    let axis_left = axis.add_atom(carbon()).expect("atom identifier capacity");
    let axis_right = axis.add_atom(carbon()).expect("atom identifier capacity");
    let axis_bond = axis
        .add_bond(axis_left, axis_right, BondOrder::Single)
        .expect("axis bond");
    let axis_element = insert_unchecked_stereo(
        &mut axis,
        StereoElement::new(StereoElementKind::Axis(AxisStereo {
            axis: axis_bond,
            carriers: [
                StereoCarrier::ImplicitHydrogen,
                StereoCarrier::ImplicitLonePair,
            ],
            orientation: Some(AxisOrientation::Clockwise),
        })),
    );

    let error = kekule_core::topology::validate_represented_stereo(axis.as_topology().unwrap())
        .expect_err("implicit axis carriers should be unsupported");
    assert_eq!(
        violations(&error),
        vec![StereoViolation::UnsupportedAxisCarrier {
            element: axis_element,
            axis: axis_bond,
            carrier: StereoCarrier::ImplicitHydrogen,
        },]
    );
}

#[test]
fn stereo_validation_accepts_structural_axis_elements() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let left_carrier = mol
        .add_atom(element_atom("I"))
        .expect("atom identifier capacity");
    let right_carrier = mol
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    let axis = mol.add_bond(left, right, BondOrder::Single).expect("axis");
    mol.add_bond(left, left_carrier, BondOrder::Single)
        .expect("left carrier");
    mol.add_bond(right, right_carrier, BondOrder::Single)
        .expect("right carrier");
    let valid_axis = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Axis(AxisStereo {
            axis,
            carriers: [
                StereoCarrier::Atom(left_carrier),
                StereoCarrier::Atom(right_carrier),
            ],
            orientation: Some(AxisOrientation::CounterClockwise),
        })))
        .expect("axis element");

    kekule_core::topology::validate_represented_stereo(mol.as_topology().unwrap())
        .expect("axis should be structurally valid");

    mol.remove_stereo_element(valid_axis)
        .expect("remove valid axis");
    let invalid_axis = insert_unchecked_stereo(
        &mut mol,
        StereoElement::new(StereoElementKind::Axis(AxisStereo {
            axis,
            carriers: [
                StereoCarrier::Atom(left),
                StereoCarrier::Atom(right_carrier),
            ],
            orientation: Some(AxisOrientation::CounterClockwise),
        })),
    );

    let error = mol.validate_stereo().expect_err("axis should be invalid");

    assert_eq!(
        violations(&error),
        vec![StereoViolation::AxisCarrierNotAdjacent {
            element: invalid_axis,
            axis,
            carrier: StereoCarrier::Atom(left),
        },]
    );
}

#[test]
fn implicit_hydrogen_carriers_must_match_hydrogen_counts() {
    let mut editor = kekule_core::topology::TopologyEditor::new();
    let center = editor
        .add_atom(carbon().with_hydrogens(ImplicitHydrogens::Fixed(1)))
        .expect("atom identifier capacity");
    let mut carriers = [StereoCarrier::ImplicitHydrogen; 4];
    for (slot, symbol) in ["F", "Cl", "Br"].into_iter().enumerate() {
        let atom = editor
            .add_atom(element_atom(symbol))
            .expect("atom identifier capacity");
        editor
            .add_bond(center, atom, BondOrder::Single)
            .expect("bond");
        carriers[slot + 1] = StereoCarrier::Atom(atom);
    }
    let element = StereoElement::new(StereoElementKind::Tetrahedral(TetrahedralStereo {
        center,
        carriers,
        orientation: Some(TetrahedralOrientation::Clockwise),
    }));
    let id = editor
        .add_stereo_element(element.clone())
        .expect("one implicit hydrogen carrier matches Fixed(1)");
    editor.validate().expect("consistent declaration");

    // A fixed count the carriers disagree with is a typed issue of the
    // represented graph. The edit left the center without its hydrogen, so
    // the draft's check puts a lone pair in its place, where a carbon with
    // three bonds is in no valence state it allows: the check prunes it.
    editor
        .atom_mut(center)
        .unwrap()
        .set_hydrogens(ImplicitHydrogens::Fixed(0));
    let mismatch = StereoViolation::ImplicitHydrogenCarrierMismatch {
        element: id,
        atom: center,
        implicit_hydrogens: 0,
    };
    assert_eq!(
        violations(
            &kekule_core::topology::validate_represented_stereo(editor.as_topology().unwrap())
                .unwrap_err()
        ),
        [mismatch]
    );
    crate::stereo::cleanup::prune_ineligible_stereo(&mut editor);
    editor.validate().expect("the check prunes the element");
    assert_eq!(
        editor.take_pruned_stereo(),
        [kekule_core::topology::PrunedStereo::Tetrahedral { center }]
    );

    // Explicit edits apply the same check; the draft names the element by
    // the ID it would receive after the removed slot.
    assert_eq!(
        editor.add_stereo_element(element.clone()),
        Err(EditError::invalid_stereo(
            StereoViolation::ImplicitHydrogenCarrierMismatch {
                element: StereoElementId::new(1),
                atom: center,
                implicit_hydrogens: 0,
            }
        ))
    );

    // An inferred count is checked as well: the valence model gives the
    // center its one hydrogen.
    editor
        .atom_mut(center)
        .unwrap()
        .set_hydrogens(ImplicitHydrogens::Inferred);
    editor
        .add_stereo_element(element)
        .expect("one implicit hydrogen carrier matches the inferred hydrogen");
    editor.validate().expect("consistent inferred count");
}

/// The stereo violations an edit error reports, or none.
fn violations(error: &EditError) -> &[StereoViolation] {
    match error.kind() {
        kekule_core::diagnostics::EditErrorKind::InvalidStereo(violations) => violations,
        _ => &[],
    }
}
