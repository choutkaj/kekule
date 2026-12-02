//! Validation, candidate detection and installation of represented stereo.

use crate::molecule::{
    AtomId, AxisOrientation, AxisStereo, BondOrder, DoubleBondOrientation, DoubleBondStereo,
    ImplicitHydrogens, MoleculeError, Perception, PerceptionInstallError, StereoCarrier,
    StereoDescriptor, StereoElement, StereoElementId, StereoElementKind, TetrahedralOrientation,
    TetrahedralStereo,
};
use crate::test_fixtures::{
    carbon, coordinate_axis_graph, element_atom, insert_unchecked_stereo, mark_all_fresh, oxygen,
    perceive, read_smiles,
};
use crate::{
    stereo as stereo_api,
    stereo::{cleanup::StereoCandidate, coordinates::CoordinateStereoOptions, StereoViolation},
};

#[test]
fn stereo_validation_reports_invalid_local_elements_without_mutating() {
    let mut mol = crate::molecule::MoleculeEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let a = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let b = mol
        .add_atom(element_atom("N"))
        .expect("atom identifier capacity");
    mol.add_bond(center, a, BondOrder::Single).expect("bond");
    let element = insert_unchecked_stereo(
        &mut mol,
        StereoElement {
            kind: StereoElementKind::Tetrahedral(TetrahedralStereo {
                center,
                carriers: [StereoCarrier::Atom(a); 4],
                orientation: None,
            }),
            group: None,
        },
    );
    // Inject nonadjacency through internal storage to test the diagnostic;
    // checked editing now rejects this malformed reference.
    let stored = mol
        .graph_mut()
        .stereo_element_mut(element)
        .expect("stored stereo element");
    let StereoElementKind::Tetrahedral(stereo) = &mut stored.kind else {
        unreachable!("test element is tetrahedral");
    };
    stereo.carriers[2] = StereoCarrier::Atom(b);
    let mut mol = mol.into_unchecked();
    mark_all_fresh(&mut mol);

    let error = crate::molecule::validate_represented_stereo(mol.graph())
        .expect_err("invalid stored stereo");

    assert!(mol.stereo_elements().next().is_some());
    // The one validator reports each element's first issue.
    assert_eq!(
        error.violations,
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
    let mut tetrahedral = crate::molecule::MoleculeEditor::new();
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

    crate::molecule::validate_represented_stereo(tetrahedral.graph())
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
    crate::molecule::validate_represented_stereo(tetrahedral.graph())
        .expect("implicit lone-pair availability is chemically interpretive");

    let mut double_bond = crate::molecule::MoleculeEditor::new();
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

    let error = crate::molecule::validate_represented_stereo(double_bond.graph())
        .expect_err("unavailable double-bond carriers should be reported");
    assert_eq!(
        error.violations,
        vec![StereoViolation::UnsupportedDoubleBondCarrier {
            element: double_element,
            endpoint: right,
            carrier: StereoCarrier::ImplicitLonePair,
        }]
    );

    let mut axis = crate::molecule::MoleculeEditor::new();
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

    let error = crate::molecule::validate_represented_stereo(axis.graph())
        .expect_err("implicit axis carriers should be unsupported");
    assert_eq!(
        error.violations,
        vec![StereoViolation::UnsupportedAxisCarrier {
            element: axis_element,
            axis: axis_bond,
            carrier: StereoCarrier::ImplicitHydrogen,
        },]
    );
}

#[test]
fn stereo_search_reperceives_installed_perception_of_another_model_or_revision() {
    use crate::molecule::{AromaticityModel, PerceptionSection};
    use std::borrow::Cow;

    let prepared = super::super::prepared;
    let mut current = read_smiles("C[C@H](N)c1ccccc1").unwrap();
    perceive(&mut current).unwrap();
    assert!(matches!(prepared(&current), Ok(Cow::Borrowed(_))));

    for section in [
        PerceptionSection::Valence,
        PerceptionSection::Rings,
        PerceptionSection::Aromaticity,
    ] {
        let mut stored = current.clone();
        stored.perception.set_revision(section, 0);
        let Ok(Cow::Owned(perceived)) = prepared(&stored) else {
            panic!("{section:?} of another revision is reused");
        };
        assert_eq!(perceived.perception(), current.perception());
    }

    let mut mdl = read_smiles("C[C@H](N)c1ccccc1").unwrap();
    crate::perception::valence::perceive_valence(
        &mut mdl,
        crate::molecule::ValenceModel::RdkitLike,
        Default::default(),
    )
    .unwrap();
    crate::perception::aromaticity::perceive_aromaticity(
        &mut mdl,
        AromaticityModel::Mdl,
        Default::default(),
    )
    .unwrap();
    assert!(mdl.perception().valence().is_some());
    let Ok(Cow::Owned(perceived)) = prepared(&mdl) else {
        panic!("MDL aromaticity is reused");
    };
    assert_eq!(perceived.perception(), current.perception());
}

#[test]
fn stereo_candidates_use_normalized_and_perceived_hydrogen_state_without_cip_assignment() {
    let mut molecule = read_smiles("CC(F)(Cl)Br").expect("smiles should parse");
    perceive(&mut molecule).expect("molecule should perceive");

    crate::molecule::validate_represented_stereo(&molecule).expect("stored stereo should be valid");
    let candidates =
        stereo_api::cleanup::detect_stereo_candidates(&molecule, Default::default()).unwrap();

    assert!(candidates.iter().any(|candidate| matches!(
        candidate,
        StereoCandidate::Tetrahedral { center, carriers }
            if *center == AtomId::new(1)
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
        let mut molecule = read_smiles(input).unwrap();
        perceive(&mut molecule).unwrap();
        assert_eq!(
            stereo_api::cleanup::detect_stereo_candidates(&molecule, Default::default())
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
        let mut molecule = read_smiles(input).unwrap();
        perceive(&mut molecule).unwrap();
        let candidates =
            stereo_api::cleanup::detect_stereo_candidates(&molecule, Default::default()).unwrap();
        let carriers = candidates.iter().find_map(|candidate| match candidate {
            StereoCandidate::Tetrahedral { center, carriers } if *center == AtomId::new(0) => {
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
        perceive(&mut molecule).unwrap();
        let before = molecule.clone();
        assert_eq!(
            stereo_api::cleanup::detect_stereo_candidates(&molecule, Default::default())
                .unwrap()
                .len(),
            expected,
            "{input}"
        );
        assert_eq!(molecule, before, "candidate detection must be read-only");
        molecule.add_hydrogens(Default::default()).unwrap();
        perceive(&mut molecule).unwrap();
        assert_eq!(
            stereo_api::cleanup::detect_stereo_candidates(&molecule, Default::default())
                .unwrap()
                .len(),
            expected,
            "expanded {input}"
        );
    }
}

#[test]
fn perception_installation_rejects_a_descriptor_for_the_wrong_stereo_geometry() {
    let (axis, positions, _) = coordinate_axis_graph(true);
    let mut editor = axis.into_editor();
    stereo_api::coordinates::materialize_coordinate_stereo(
        &mut editor,
        &positions,
        CoordinateStereoOptions::default().with_infer_axes(true),
    )
    .unwrap();
    let axis = editor.finish().unwrap();
    for (mut molecule, accepted, rejected) in [
        (
            read_smiles("F[C@](Cl)(Br)I").unwrap(),
            StereoDescriptor::R,
            StereoDescriptor::E,
        ),
        (
            read_smiles("F/C=C/Cl").unwrap(),
            StereoDescriptor::E,
            StereoDescriptor::R,
        ),
        (axis, StereoDescriptor::M, StereoDescriptor::LowerR),
    ] {
        let element = molecule.stereo_element_ids().next().unwrap();
        let previous = Perception::builder()
            .with_cip_descriptors(vec![(element, accepted)])
            .unwrap()
            .build();
        molecule.install_perception(previous.clone()).unwrap();
        let before = molecule.clone();
        let incompatible = Perception::builder()
            .with_cip_descriptors(vec![(element, rejected)])
            .unwrap()
            .build();
        let error = molecule.install_perception(incompatible).unwrap_err();
        assert_eq!(
            error,
            PerceptionInstallError::IncompatibleStereoDescriptor {
                element,
                descriptor: rejected
            }
        );
        assert!(error.to_string().contains("does not apply to"));
        assert_eq!(molecule, before);
        assert_eq!(molecule.perception(), &previous);
    }
}

#[test]
fn stereo_validation_accepts_structural_axis_elements() {
    let mut mol = crate::molecule::MoleculeEditor::new();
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

    crate::molecule::validate_represented_stereo(mol.graph())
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

    let error = crate::molecule::validate_represented_stereo(mol.graph())
        .expect_err("axis should be invalid");

    assert_eq!(
        error.violations,
        vec![StereoViolation::AxisCarrierNotAdjacent {
            element: invalid_axis,
            axis,
            carrier: StereoCarrier::Atom(left),
        },]
    );
}

#[test]
fn implicit_hydrogen_carriers_must_match_hydrogen_counts() {
    let mut editor = crate::molecule::MoleculeEditor::new();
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
    // the draft's checks put a lone pair in its place.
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
        crate::molecule::validate_represented_stereo(editor.graph())
            .unwrap_err()
            .violations,
        [mismatch]
    );
    editor.validate().expect("the check trades the carrier");
    assert_eq!(editor.take_pruned_stereo_elements(), []);
    let StereoElementKind::Tetrahedral(traded) = &editor.stereo_element(id).unwrap().kind else {
        panic!("a tetrahedral element");
    };
    assert!(traded.carriers.contains(&StereoCarrier::ImplicitLonePair));
    assert!(!traded.carriers.contains(&StereoCarrier::ImplicitHydrogen));
    editor.remove_stereo_element(id).unwrap();

    // Explicit edits apply the same check; the draft names the element by
    // the ID it would receive after the removed slot.
    assert_eq!(
        editor.add_stereo_element(element.clone()),
        Err(MoleculeError::InvalidStereoReference(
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
