//! Validation, candidate detection and installation of represented stereo.

use crate::stereo::cleanup::StereoCandidate;
use crate::test_fixtures::{
    carbon, element_atom, insert_unchecked_stereo, oxygen, perceive, read_smiles,
};
use kekule_core::diagnostics::EditError;
use kekule_core::stereo::StereoViolation;
use kekule_core::topology::AtomIndex;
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
fn stereo_candidates_use_normalized_and_perceived_hydrogen_state_without_cip_assignment() {
    let molecule = read_smiles("CC(F)(Cl)Br").expect("smiles should parse");

    kekule_core::topology::validate_represented_stereo(&molecule)
        .expect("stored stereo should be valid");
    let candidates =
        crate::stereo::cleanup::detect_stereo_candidates(&molecule, Default::default()).unwrap();

    assert!(candidates.iter().any(|candidate| matches!(
        candidate,
        StereoCandidate::Tetrahedral { center, carriers }
            if *center == AtomIndex::new(1)
                && carriers.len() == 4
                && !carriers.contains(&StereoCarrier::ImplicitHydrogen)
    )));
    assert!(molecule.stereo_elements().next().is_none());
}

#[test]
fn stereo_candidates_exclude_repeated_hydrogen_ligands_but_preserve_isotopes() {
    for (input, expected) in [
        ("C(F)Cl", 0),
        ("[H]C([H])(F)Cl", 0),
        ("[H]C(F)Cl", 0),
        ("[2H]C([2H])(F)Cl", 0),
        ("[H]C([2H])(F)Cl", 1),
        ("[2H]C([3H])(F)Cl", 1),
        ("C=CF", 0),
        ("[H]C([H])=CF", 0),
        ("[H]C([2H])=CF", 1),
    ] {
        let molecule = read_smiles(input).unwrap();
        assert_eq!(
            crate::stereo::cleanup::detect_stereo_candidates(&molecule, Default::default())
                .unwrap()
                .len(),
            expected,
            "{input}"
        );
    }
}

#[test]
fn stereo_candidates_include_pyramidal_pnictogens_and_tetracoordinate_multiple_bonds() {
    for (input, expected, virtual_h, lone_pair) in [
        ("P(C)(CC)CCC", true, false, true),
        ("[PH](C)CC", true, true, true),
        ("[As](C)(CC)CCC", true, false, true),
        ("[AsH](C)CC", true, true, true),
        ("P(=O)(C)(CC)CCC", true, false, false),
        ("S(=O)(C)CC", true, false, true),
        ("[S+](C)(CC)CCC", true, false, true),
        ("[S](C)(CC)CCC", false, false, false),
        ("[Se](C)(CC)CCC", false, false, false),
        ("S(=O)(=O)(C)CC", false, false, false),
    ] {
        let molecule = read_smiles(input).unwrap();
        let candidates =
            crate::stereo::cleanup::detect_stereo_candidates(&molecule, Default::default())
                .unwrap();
        let carriers = candidates.iter().find_map(|candidate| match candidate {
            StereoCandidate::Tetrahedral { center, carriers } if *center == AtomIndex::new(0) => {
                Some(carriers)
            }
            _ => None,
        });
        assert_eq!(carriers.is_some(), expected, "{input}");
        if let Some(carriers) = carriers {
            assert_eq!(carriers.len(), 4);
            assert_eq!(
                carriers.contains(&StereoCarrier::ImplicitHydrogen),
                virtual_h,
                "{input}"
            );
            assert_eq!(
                carriers.contains(&StereoCarrier::ImplicitLonePair),
                lone_pair,
                "{input}"
            );
        }
    }
}

#[test]
fn terminal_ligand_equivalence_is_hydrogen_representation_invariant() {
    for (input, expected) in [
        ("C(C)(C)(F)Cl", 0),
        ("C(F)(F)(Cl)Br", 0),
        ("C(C)([13CH3])(F)Cl", 1),
        ("C(C)(C[2H])(F)Cl", 1),
        ("C([C@]([H])([2H])[3H])([C@@]([H])([2H])[3H])(F)Cl", 3),
        ("C([CH3:1])([CH3:2])(F)Cl", 0),
        ("CC(C)=C(F)Cl", 0),
        ("CC([13CH3])=C(F)Cl", 1),
        ("CC=N", 1),
        ("CC=[NH]", 1),
        ("CC=O", 0),
        ("CP(=O)(C)CC", 0),
    ] {
        let mut molecule = read_smiles(input).unwrap();
        let before = molecule.clone();
        assert_eq!(
            crate::stereo::cleanup::detect_stereo_candidates(&molecule, Default::default())
                .unwrap()
                .len(),
            expected,
            "{input}"
        );
        assert_eq!(molecule, before, "candidate detection must be read-only");
        let perception = perceive(&molecule).unwrap();
        crate::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default()).unwrap();
        assert_eq!(
            crate::stereo::cleanup::detect_stereo_candidates(&molecule, Default::default())
                .unwrap()
                .len(),
            expected,
            "expanded {input}"
        );
    }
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
