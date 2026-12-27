use crate::molecule::{
    AromaticityModel, AtomId, AtomRadical, AxisOrientation, AxisStereo, Bond, BondOrder,
    DoubleBondOrientation, DoubleBondStereo, Element, ImplicitHydrogens, MoleculeEditor,
    MoleculeError, MoleculePublicationError, Perception, StereoCarrier, StereoDescriptor,
    StereoElement, StereoElementId, StereoElementKind, StereoGroup, StereoGroupKind,
    TetrahedralOrientation, TetrahedralStereo, ValenceModel,
};
use crate::perception::{aromaticity as aromaticity_api, valence as valence_api};
use crate::properties::{PropertyKey, PropertyValue};
use crate::test_fixtures::{
    assert_draft_stale, carbon, coordinate_axis_graph, element_atom, mark_all_fresh, oxygen,
    perceive, read_smiles, ring_molecule,
};
use crate::units::{Quantity, ANGSTROM};
use crate::{stereo as stereo_api, stereo::StereoViolation};
use std::num::NonZeroU32;

#[test]
fn element_from_atomic_number_accepts_periodic_table_bounds() {
    assert_eq!(
        Element::from_atomic_number(1)
            .expect("hydrogen exists")
            .symbol(),
        "H"
    );
    assert_eq!(
        Element::from_atomic_number(118)
            .expect("oganesson exists")
            .symbol(),
        "Og"
    );
}

#[test]
fn element_from_atomic_number_rejects_out_of_range_values() {
    assert_eq!(Element::from_atomic_number(0), None);
    assert_eq!(Element::from_atomic_number(119), None);
}

#[test]
fn element_from_symbol_is_canonical_and_case_sensitive() {
    assert_eq!(
        Element::from_symbol("C")
            .expect("carbon exists")
            .atomic_number(),
        6
    );
    assert_eq!(
        Element::from_symbol("Cl")
            .expect("chlorine exists")
            .atomic_number(),
        17
    );
    assert_eq!(
        Element::from_symbol("Og")
            .expect("oganesson exists")
            .atomic_number(),
        118
    );
    assert_eq!(Element::from_symbol("CL"), None);
    assert_eq!(Element::from_symbol("Xx"), None);
    assert_eq!(Element::from_symbol("?"), None);
}

#[test]
fn element_symbol_and_display_are_canonical() {
    let iron = Element::from_atomic_number(26).expect("iron exists");

    assert_eq!(iron.symbol(), "Fe");
    assert_eq!(iron.to_string(), "Fe");
}

#[test]
fn element_exposes_foundational_covalent_radii() {
    let hydrogen = Element::from_symbol("H").expect("hydrogen");
    let carbon = Element::from_symbol("C").expect("carbon");
    let curium = Element::from_symbol("Cm").expect("curium");
    let oganesson = Element::from_symbol("Og").expect("oganesson");

    assert_eq!(
        hydrogen.covalent_radius(),
        Some(Quantity::new(0.31, ANGSTROM))
    );
    assert_eq!(
        carbon.covalent_radius(),
        Some(Quantity::new(0.76, ANGSTROM))
    );
    assert_eq!(
        curium.covalent_radius(),
        Some(Quantity::new(1.69, ANGSTROM))
    );
    assert_eq!(oganesson.covalent_radius(), None);
}

#[test]
fn atom_new_sets_chemically_general_defaults() {
    let atom = carbon();

    assert_eq!(atom.element.symbol(), "C");
    assert_eq!(atom.isotope, None);
    assert_eq!(atom.formal_charge, 0);
    assert_eq!(atom.radical, None);
    assert_eq!(atom.hydrogens, ImplicitHydrogens::Inferred);
    assert_eq!(atom.atom_map, None);
}

#[test]
fn implicit_hydrogens_are_either_wholly_fixed_or_wholly_inferred() {
    for (hydrogens, fixed, represented, resolved_unperceived, resolved_perceived) in [
        (ImplicitHydrogens::Inferred, None, 0, None, Some(5)),
        (ImplicitHydrogens::Fixed(0), Some(0), 0, Some(0), Some(0)),
        (ImplicitHydrogens::Fixed(3), Some(3), 3, Some(3), Some(3)),
    ] {
        assert_eq!(hydrogens.fixed_count(), fixed);
        assert_eq!(hydrogens.represented_count(), represented);
        assert_eq!(hydrogens.is_inferred(), fixed.is_none());
        assert_eq!(hydrogens.resolve(None), resolved_unperceived);
        // A fixed count ignores whatever inference would have supplied.
        assert_eq!(hydrogens.resolve(Some(5)), resolved_perceived);
    }
    assert_eq!(ImplicitHydrogens::default(), ImplicitHydrogens::Inferred);
}

#[test]
fn radical_electron_count_preserves_explicit_or_unspecified_spin() {
    for (electrons, multiplicity) in [(2, 1), (2, 3), (3, 4), (4, 5), (4, 1), (4, 3)] {
        let specified = AtomRadical::new(electrons, Some(multiplicity)).unwrap();
        let unspecified = AtomRadical::new(electrons, None).unwrap();
        assert_eq!(specified.electron_count(), electrons);
        assert_eq!(unspecified.electron_count(), electrons);
        assert_eq!(specified.spin_multiplicity(), Some(multiplicity));
        assert_eq!(unspecified.spin_multiplicity(), None);
        assert_ne!(specified, unspecified);
    }
    assert_ne!(AtomRadical::new(2, Some(1)), AtomRadical::new(2, Some(3)));
}

#[test]
fn single_electron_radicals_are_always_doublets() {
    let unspecified = AtomRadical::new(1, None).unwrap();
    assert_eq!(unspecified, AtomRadical::new(1, Some(2)).unwrap());
    assert_eq!(unspecified.electron_count(), 1);
    assert_eq!(unspecified.spin_multiplicity(), Some(2));
}

#[test]
fn radical_construction_rejects_zero_counts_and_incompatible_spin() {
    for (electrons, multiplicity) in [
        (0, None),
        (0, Some(1)),
        (1, Some(0)),
        (1, Some(1)),
        (1, Some(3)),
        (2, Some(2)),
        (2, Some(5)),
    ] {
        assert_eq!(AtomRadical::new(electrons, multiplicity), None);
    }
    assert_eq!(
        AtomRadical::new(u8::MAX, None).unwrap().electron_count(),
        u8::MAX
    );
    assert!(AtomRadical::new(u8::MAX, Some(254)).is_some());
    assert!(AtomRadical::new(u8::MAX, Some(255)).is_none());
}

#[test]
fn bond_new_sets_endpoints_and_order() {
    let a = AtomId::new(3);
    let b = AtomId::new(4);
    let single = Bond::new(a, b, BondOrder::Single);
    let double = Bond::new(a, b, BondOrder::Double);

    assert_eq!(single.a(), a);
    assert_eq!(single.b(), b);
    assert_eq!(single.endpoints(), (a, b));
    assert_eq!(single.order, BondOrder::Single);
    assert_eq!(double.order, BondOrder::Double);
}

#[test]
fn stereo_elements_and_groups_live_on_molecule() {
    let mut mol = crate::molecule::MoleculeEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let a = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    mol.add_bond(center, a, BondOrder::Single).expect("bond");
    mol.add_bond(center, b, BondOrder::Single).expect("bond");
    mol.add_bond(center, c, BondOrder::Single).expect("bond");
    crate::test_fixtures::on_draft(&mut mol, mark_all_fresh);

    let element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: [
                    StereoCarrier::Atom(a),
                    StereoCarrier::Atom(b),
                    StereoCarrier::Atom(c),
                    StereoCarrier::ImplicitHydrogen,
                ],
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("stereo element should be stored");
    assert!(mol.perception().cip().is_none());

    let stored = mol.stereo_element(element).expect("stored element");
    assert!(stored.is_specified());

    let group = mol
        .add_stereo_group(StereoGroup {
            kind: StereoGroupKind::Absolute,
            members: vec![element],
        })
        .expect("group should be stored");
    assert_eq!(
        mol.stereo_element(element).expect("element").group,
        Some(group)
    );
    assert_eq!(
        mol.stereo_group(group).expect("group").members,
        vec![element]
    );
}

#[test]
fn stereo_replacement_and_group_creation_preserve_graph_references() {
    let mut mol = crate::molecule::MoleculeEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let a = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    for carrier in [a, b, c] {
        mol.add_bond(center, carrier, BondOrder::Single)
            .expect("carrier bond");
    }
    let element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: [
                    StereoCarrier::Atom(a),
                    StereoCarrier::Atom(b),
                    StereoCarrier::Atom(c),
                    StereoCarrier::ImplicitHydrogen,
                ],
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("valid stereo element");
    let before = mol.stereo_element(element).expect("element").clone();
    let mut invalid = before.clone();
    let StereoElementKind::Tetrahedral(stereo) = &mut invalid.kind else {
        unreachable!("test element is tetrahedral");
    };
    stereo.center = AtomId::new(999);

    assert!(matches!(
        mol.replace_stereo_element(element, invalid),
        Err(MoleculeError::InvalidAtomId(id)) if id == AtomId::new(999)
    ));
    assert_eq!(mol.stereo_element(element).expect("element"), &before);

    assert!(matches!(
        mol.add_stereo_group(StereoGroup {
            kind: StereoGroupKind::Absolute,
            members: Vec::new(),
        }),
        Err(MoleculeError::InvalidStereoReference(_))
    ));
    assert!(matches!(
        mol.add_stereo_group(StereoGroup {
            kind: StereoGroupKind::Absolute,
            members: vec![element, element],
        }),
        Err(MoleculeError::InvalidStereoReference(_))
    ));
    assert!(mol.stereo_groups().next().is_none());
    assert_eq!(mol.stereo_element(element).expect("element").group, None);
}

#[test]
fn tetrahedral_stereo_storage_canonicalizes_carrier_permutations() {
    let mut mol = crate::molecule::MoleculeEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let carriers = ["F", "Cl", "Br", "I"]
        .into_iter()
        .map(element_atom)
        .map(|atom| mol.add_atom(atom).expect("atom identifier capacity"))
        .collect::<Vec<_>>();
    for carrier in &carriers {
        mol.add_bond(center, *carrier, BondOrder::Single)
            .expect("tetrahedral carrier bond");
    }
    let canonical_carriers = carriers
        .iter()
        .copied()
        .map(StereoCarrier::Atom)
        .collect::<Vec<_>>();

    let canonical = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: canonical_carriers.clone().try_into().unwrap(),
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("canonical tetrahedral element");
    let canonical = mol.remove_stereo_element(canonical).unwrap();
    let permuted = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: [
                    canonical_carriers[1],
                    canonical_carriers[0],
                    canonical_carriers[2],
                    canonical_carriers[3],
                ],
                orientation: Some(TetrahedralOrientation::CounterClockwise),
            },
        )))
        .expect("equivalent permuted tetrahedral element");
    assert_eq!(&canonical, mol.stereo_element(permuted).unwrap());

    let mut unknown_mol = mol.clone();
    unknown_mol.remove_stereo_element(permuted).unwrap();
    let unknown = unknown_mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: canonical_carriers.clone().try_into().unwrap(),
                orientation: None,
            },
        )))
        .expect("canonical unknown tetrahedral element");
    let unknown = unknown_mol.remove_stereo_element(unknown).unwrap();
    let unknown_permuted = unknown_mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: [
                    canonical_carriers[3],
                    canonical_carriers[1],
                    canonical_carriers[0],
                    canonical_carriers[2],
                ],
                orientation: None,
            },
        )))
        .expect("permuted unknown tetrahedral element");
    assert_eq!(
        &unknown,
        unknown_mol.stereo_element(unknown_permuted).unwrap()
    );

    let replacement = StereoElement::new(StereoElementKind::Tetrahedral(TetrahedralStereo {
        center,
        carriers: [
            canonical_carriers[2],
            canonical_carriers[1],
            canonical_carriers[0],
            canonical_carriers[3],
        ],
        orientation: Some(TetrahedralOrientation::CounterClockwise),
    }));
    mol.replace_stereo_element(permuted, replacement)
        .expect("replacement should use the same canonical storage boundary");
    assert_eq!(&canonical, mol.stereo_element(permuted).unwrap());
}

#[test]
fn double_bond_stereo_storage_canonicalizes_endpoints_and_references() {
    let mut mol = crate::molecule::MoleculeEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let left_reference = mol
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    let left_alternative = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let right_reference = mol
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    let right_alternative = mol
        .add_atom(element_atom("I"))
        .expect("atom identifier capacity");
    let double_bond = mol
        .add_bond(left, right, BondOrder::Double)
        .expect("double bond");
    for (endpoint, carrier) in [
        (left, left_reference),
        (left, left_alternative),
        (right, right_reference),
        (right, right_alternative),
    ] {
        mol.add_bond(endpoint, carrier, BondOrder::Single)
            .expect("substituent bond");
    }

    let add = |mol: &mut MoleculeEditor,
               left_endpoint,
               right_endpoint,
               left_carrier,
               right_carrier,
               orientation| {
        let mut variant = mol.clone();
        let id = variant
            .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
                DoubleBondStereo {
                    bond: double_bond,
                    left: left_endpoint,
                    right: right_endpoint,
                    left_carrier: StereoCarrier::Atom(left_carrier),
                    right_carrier: StereoCarrier::Atom(right_carrier),
                    orientation,
                },
            )))
            .expect("double-bond stereo element");
        variant.stereo_element(id).unwrap().clone()
    };
    let canonical = add(
        &mut mol,
        left,
        right,
        left_reference,
        right_reference,
        Some(DoubleBondOrientation::Together),
    );
    let alternate_left = add(
        &mut mol,
        left,
        right,
        left_alternative,
        right_reference,
        Some(DoubleBondOrientation::Opposite),
    );
    let reversed_and_alternate = add(
        &mut mol,
        right,
        left,
        right_alternative,
        left_alternative,
        Some(DoubleBondOrientation::Together),
    );
    for equivalent in [alternate_left, reversed_and_alternate] {
        assert_eq!(canonical, equivalent);
    }

    let unknown = add(&mut mol, left, right, left_reference, right_reference, None);
    let unknown_alternatives = add(
        &mut mol,
        right,
        left,
        right_alternative,
        left_alternative,
        None,
    );
    assert_eq!(unknown, unknown_alternatives);
}

#[test]
fn axis_stereo_storage_canonicalizes_reference_carriers() {
    let mut mol = crate::molecule::MoleculeEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let left_reference = mol
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    let left_alternative = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let right_reference = mol
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    let right_alternative = mol
        .add_atom(element_atom("I"))
        .expect("atom identifier capacity");
    let axis = mol
        .add_bond(left, right, BondOrder::Single)
        .expect("axis bond");
    for (endpoint, carrier) in [
        (left, left_reference),
        (left, left_alternative),
        (right, right_reference),
        (right, right_alternative),
    ] {
        mol.add_bond(endpoint, carrier, BondOrder::Single)
            .expect("axis substituent bond");
    }

    let add = |mol: &mut MoleculeEditor, carriers, orientation| {
        let mut variant = mol.clone();
        let id = variant
            .add_stereo_element(StereoElement::new(StereoElementKind::Axis(AxisStereo {
                axis,
                carriers,
                orientation,
            })))
            .expect("axis stereo element");
        variant.stereo_element(id).unwrap().clone()
    };
    let canonical = add(
        &mut mol,
        [
            StereoCarrier::Atom(left_reference),
            StereoCarrier::Atom(right_reference),
        ],
        Some(AxisOrientation::Clockwise),
    );
    let reversed = add(
        &mut mol,
        [
            StereoCarrier::Atom(right_reference),
            StereoCarrier::Atom(left_reference),
        ],
        Some(AxisOrientation::Clockwise),
    );
    let alternate_left = add(
        &mut mol,
        [
            StereoCarrier::Atom(left_alternative),
            StereoCarrier::Atom(right_reference),
        ],
        Some(AxisOrientation::CounterClockwise),
    );
    let both_alternatives = add(
        &mut mol,
        [
            StereoCarrier::Atom(right_alternative),
            StereoCarrier::Atom(left_alternative),
        ],
        Some(AxisOrientation::Clockwise),
    );
    for equivalent in [reversed, alternate_left, both_alternatives] {
        assert_eq!(canonical, equivalent);
    }

    let unknown = add(
        &mut mol,
        [
            StereoCarrier::Atom(left_reference),
            StereoCarrier::Atom(right_reference),
        ],
        None,
    );
    let unknown_alternatives = add(
        &mut mol,
        [
            StereoCarrier::Atom(right_alternative),
            StereoCarrier::Atom(left_alternative),
        ],
        None,
    );
    assert_eq!(unknown, unknown_alternatives);
}

#[test]
fn stereo_element_group_membership_is_transactional_and_relation_owned() {
    let mut mol = crate::molecule::MoleculeEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let a = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    for carrier in [a, b, c] {
        mol.add_bond(center, carrier, BondOrder::Single)
            .expect("carrier bond");
    }
    let element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: [
                    StereoCarrier::Atom(a),
                    StereoCarrier::Atom(b),
                    StereoCarrier::Atom(c),
                    StereoCarrier::ImplicitHydrogen,
                ],
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("stereo element");
    let group = mol
        .add_stereo_group(StereoGroup {
            kind: StereoGroupKind::Absolute,
            members: vec![element],
        })
        .expect("stereo group");
    let perception = Perception::builder()
        .with_cip_descriptors(vec![(element, StereoDescriptor::R)])
        .expect("unique CIP assignment")
        .build();
    crate::test_fixtures::on_draft(&mut mol, |molecule| {
        molecule.install_perception(perception.clone())
    })
    .expect("valid perception");

    let mut pre_grouped = mol.stereo_element(element).expect("element").clone();
    let StereoElementKind::Tetrahedral(stereo) = &mut pre_grouped.kind else {
        unreachable!("test element is tetrahedral");
    };
    stereo.center = AtomId::new(999);
    let elements = |mol: &MoleculeEditor| {
        mol.stereo_elements()
            .map(|(id, element)| (id, element.clone()))
            .collect::<Vec<_>>()
    };
    let elements_before = elements(&mol);
    let next_before = mol.graph().next_stereo_element_id();
    assert_eq!(
        mol.add_stereo_element(pre_grouped),
        Err(MoleculeError::InvalidStereoReference(
            StereoViolation::GroupMembershipOutsideGroupEdit {
                element: next_before,
            }
        ))
    );
    assert_eq!(mol.graph().next_stereo_element_id(), next_before);
    assert_eq!(elements(&mol), elements_before);
    assert_eq!(mol.perception(), &perception);

    let removed = mol
        .remove_stereo_element(element)
        .expect("grouped element removal");
    assert_eq!(removed.group, None);
    assert!(mol.stereo_group(group).is_none());

    let readded = mol
        .add_stereo_element(removed)
        .expect("detached element can be re-added");
    assert_eq!(readded, StereoElementId::new(1));
    let regrouped = mol
        .add_stereo_group(StereoGroup {
            kind: StereoGroupKind::Relative,
            members: vec![readded],
        })
        .expect("re-added element can be grouped");
    assert_eq!(
        mol.stereo_element(readded).expect("re-added element").group,
        Some(regrouped)
    );
}

#[test]
fn topology_deletions_prune_referencing_stereo_state() {
    let mut mol = crate::molecule::MoleculeEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let ab = mol.add_bond(a, b, BondOrder::Double).expect("double bond");
    let ac = mol.add_bond(a, c, BondOrder::Single).expect("single bond");
    let bc = mol.add_bond(b, c, BondOrder::Single).expect("single bond");

    let element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond: ab,
                left: a,
                right: b,
                left_carrier: StereoCarrier::Atom(c),
                right_carrier: StereoCarrier::Atom(c),
                orientation: Some(DoubleBondOrientation::Opposite),
            },
        )))
        .expect("double-bond element");
    mol.add_stereo_group(StereoGroup {
        kind: StereoGroupKind::Relative,
        members: vec![element],
    })
    .expect("group");
    mol.delete_bond(ab).expect("delete double bond");
    assert!(mol.stereo_element(element).is_none());
    assert!(mol
        .stereo_groups()
        .all(|(_, group)| group.members.is_empty()));

    mol.delete_bond(ac).expect("delete bond");

    let fluorine = mol.add_atom(element_atom("F")).unwrap();
    let chlorine = mol.add_atom(element_atom("Cl")).unwrap();
    mol.add_bond(c, fluorine, BondOrder::Single).unwrap();
    mol.add_bond(c, chlorine, BondOrder::Single).unwrap();
    let atom_element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center: c,
                carriers: [
                    StereoCarrier::Atom(b),
                    StereoCarrier::Atom(fluorine),
                    StereoCarrier::Atom(chlorine),
                    StereoCarrier::ImplicitHydrogen,
                ],
                orientation: Some(TetrahedralOrientation::CounterClockwise),
            },
        )))
        .expect("atom element");
    mol.delete_atom(c).expect("delete atom");
    assert!(mol.stereo_element(atom_element).is_none());
    assert!(mol.bond(bc).is_none());
}

#[test]
fn checked_stereo_rejects_duplicate_tetrahedral_carriers_transactionally() {
    let mut molecule = read_smiles("F[C@](Cl)(Br)I").unwrap();
    perceive(&mut molecule).unwrap();
    stereo_api::cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
    let (id, element) = molecule.stereo_elements().next().unwrap();
    let element = element.clone();
    let mut editor = molecule.to_editor();
    {
        let mut invalid = element.clone();
        let StereoElementKind::Tetrahedral(stereo) = &mut invalid.kind else {
            unreachable!();
        };
        stereo.carriers[3] = stereo.carriers[0];
        let before = editor.clone();
        assert!(matches!(
            editor.add_stereo_element(invalid.clone()),
            Err(MoleculeError::InvalidStereoReference(_))
        ));
        assert!(matches!(
            editor.replace_stereo_element(id, invalid.clone()),
            Err(MoleculeError::InvalidStereoReference(_))
        ));
        assert_eq!(editor, before);
        assert_eq!(editor.perception(), before.perception());

        let mut unchecked = before.clone();
        *unchecked.graph_mut().stereo_element_mut(id).unwrap() = invalid;
        assert!(matches!(
            unchecked.finish(),
            Err(MoleculePublicationError::InvalidStereo(_))
        ));
    }
}

#[test]
fn axis_stereo_rejects_duplicate_and_same_endpoint_references() {
    let (molecule, _, axis) = coordinate_axis_graph(true);
    for carriers in [
        [StereoCarrier::Atom(AtomId::new(2)); 2],
        [
            StereoCarrier::Atom(AtomId::new(2)),
            StereoCarrier::Atom(AtomId::new(3)),
        ],
        [
            StereoCarrier::ImplicitHydrogen,
            StereoCarrier::Atom(AtomId::new(4)),
        ],
    ] {
        let mut editor = molecule.to_editor();
        let invalid = StereoElement::new(StereoElementKind::Axis(AxisStereo {
            axis,
            carriers,
            orientation: Some(AxisOrientation::Clockwise),
        }));
        let before = editor.clone();
        assert!(matches!(
            editor.add_stereo_element(invalid.clone()),
            Err(MoleculeError::InvalidStereoReference(_))
        ));
        assert_eq!(editor, before);
        editor.graph_mut().push_stereo_element(invalid);
        assert!(crate::molecule::validate_represented_stereo(editor.graph()).is_err());
        assert!(matches!(
            editor.finish(),
            Err(MoleculePublicationError::InvalidStereo(_))
        ));
    }
}

#[test]
fn stereo_focus_is_unique_and_rejection_preserves_groups_and_perception() {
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
    crate::test_fixtures::on_draft(&mut editor, |molecule| {
        perceive(molecule).unwrap();
        stereo_api::cip::assign_cip_descriptors(molecule, Default::default()).unwrap();
    });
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
            editor.add_stereo_element(duplicate.clone()),
            Err(MoleculeError::InvalidStereoReference(_))
        ));
        duplicate.group = Some(group);
        assert!(matches!(
            editor.replace_stereo_element(ids[1], duplicate.clone()),
            Err(MoleculeError::InvalidStereoReference(_))
        ));
        assert_eq!(editor, before);
        assert_eq!(editor.perception(), before.perception());
        assert_eq!(editor.stereo_group(group).unwrap().members, ids);

        let mut unchecked = editor.clone();
        *unchecked.graph_mut().stereo_element_mut(ids[1]).unwrap() = duplicate;
        let issue = StereoViolation::DuplicateStereoFocus {
            element: ids[1],
            previous: ids[0],
        };
        assert!(
            crate::molecule::validate_represented_stereo(unchecked.graph())
                .unwrap_err()
                .violations
                .contains(&issue)
        );
        assert_eq!(
            unchecked.finish().unwrap_err(),
            MoleculePublicationError::InvalidStereo(issue)
        );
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
    assert!(editor.perception().cip().is_none());
}

#[test]
fn bond_stereo_focus_rejects_duplicate_or_conflicting_axis_assertions() {
    let molecule = read_smiles("F/C=C/Cl").unwrap();
    let mut editor = molecule.into_editor();
    let element = editor.stereo_elements().next().unwrap().1.clone();
    assert!(matches!(
        editor.add_stereo_element(element.clone()),
        Err(MoleculeError::InvalidStereoReference(_))
    ));
    let StereoElementKind::DoubleBond(stereo) = element.kind else {
        unreachable!()
    };
    let axis = StereoElement::new(StereoElementKind::Axis(AxisStereo {
        axis: stereo.bond,
        carriers: [stereo.left_carrier, stereo.right_carrier],
        orientation: Some(AxisOrientation::Clockwise),
    }));
    assert!(matches!(
        editor.add_stereo_element(axis),
        Err(MoleculeError::InvalidStereoReference(_))
    ));
    assert_eq!(editor.stereo_elements().count(), 1);
}

#[test]
fn axis_reference_canonicalization_preserves_exclusive_endpoint_adjacency() {
    let mut editor = MoleculeEditor::new();
    let atoms = (0..5)
        .map(|_| editor.add_atom(carbon()).unwrap())
        .collect::<Vec<_>>();
    let axis = editor
        .add_bond(atoms[0], atoms[1], BondOrder::Single)
        .unwrap();
    for (left, right) in [(0, 2), (1, 2), (0, 3), (1, 4)] {
        editor
            .add_bond(atoms[left], atoms[right], BondOrder::Single)
            .unwrap();
    }
    let element = StereoElement::new(StereoElementKind::Axis(AxisStereo {
        axis,
        carriers: [StereoCarrier::Atom(atoms[3]), StereoCarrier::Atom(atoms[4])],
        orientation: Some(AxisOrientation::Clockwise),
    }));
    let id = editor.add_stereo_element(element.clone()).unwrap();
    assert_eq!(editor.stereo_element(id).unwrap(), &element);
    crate::molecule::validate_represented_stereo(editor.graph()).unwrap();
    editor.finish().unwrap();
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
    assert_eq!(pruning.pruned_stereo_elements(), [id]);
    assert_eq!(pruning.stereo_elements().count(), 0);
    assert!(matches!(
        pruning.add_stereo_element(element.clone()),
        Err(MoleculeError::InvalidStereoReference(_))
    ));
    // Crate-internal insertion keeps the assertion for transforms that
    // rewrite carriers themselves; validation and publication catch it.
    editor
        .add_bond_unpruned(center, extra, BondOrder::Single)
        .unwrap();
    let before = editor.clone();
    assert!(matches!(
        editor.replace_stereo_element(id, element.clone()),
        Err(MoleculeError::InvalidStereoReference(_))
    ));
    assert_eq!(editor, before);
    assert!(crate::molecule::validate_represented_stereo(editor.graph())
        .unwrap_err()
        .violations
        .contains(&StereoViolation::UnrepresentedTetrahedralNeighbor {
            element: id,
            center,
            neighbor: extra
        }));
    assert!(matches!(
        editor.clone().finish(),
        Err(MoleculePublicationError::InvalidStereo(_))
    ));
    editor.remove_stereo_element(id).unwrap();
    assert!(matches!(
        editor.add_stereo_element(element),
        Err(MoleculeError::InvalidStereoReference(_))
    ));

    // The multiple bond is one spatial ligand; a sulfoxide's fourth carrier
    // is its lone pair, and all three explicit neighbors remain represented.
    let sulfoxide = read_smiles("C[S@](=O)CC").unwrap();
    crate::molecule::validate_represented_stereo(sulfoxide.graph()).unwrap();
    sulfoxide.into_editor().finish().unwrap();
}

#[test]
fn stereo_bond_endpoints_reject_more_than_two_explicit_substituents() {
    for order in [BondOrder::Single, BondOrder::Double] {
        let mut editor = MoleculeEditor::new();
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
            editor.add_stereo_element(element.clone()),
            Err(MoleculeError::InvalidStereoReference(_))
        ));
        assert_eq!(editor, before);
        editor.graph_mut().push_stereo_element(element);
        let issues = crate::molecule::validate_represented_stereo(editor.graph())
            .unwrap_err()
            .violations;
        assert!(issues.iter().any(|issue| matches!(issue,
            StereoViolation::DoubleBondEndpointOvercoordinated { endpoint, substituent_count: 3, .. }
                | StereoViolation::AxisEndpointOvercoordinated { endpoint, substituent_count: 3, .. }
                if *endpoint == atoms[0]
        )));
        assert!(matches!(
            editor.finish(),
            Err(MoleculePublicationError::InvalidStereo(_))
        ));
    }
}

#[test]
fn mutable_payload_access_invalidates_fresh_perception() {
    let mut mol = crate::molecule::MoleculeEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let bond = mol
        .add_bond(a, b, BondOrder::Single)
        .expect("bond should be valid");

    crate::test_fixtures::on_draft(&mut mol, mark_all_fresh);
    mol.atom_mut(a).expect("atom exists").formal_charge = 1;
    assert_draft_stale(&mol);

    crate::test_fixtures::on_draft(&mut mol, mark_all_fresh);
    mol.bond_mut(bond)
        .expect("bond exists")
        .set_order(BondOrder::Double);
    assert_draft_stale(&mol);
}

#[test]
fn atom_map_only_mutation_invalidates_perception_and_owner_properties() {
    let mut molecule = crate::molecule::MoleculeEditor::new();
    let atom = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let owner_key = PropertyKey::new("calculation_label").unwrap();
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            owner_key.clone(),
            PropertyValue::String("before mutation".to_owned()),
        )
        .unwrap();
    crate::test_fixtures::on_draft(&mut molecule, mark_all_fresh);

    molecule.atom_mut(atom).unwrap().atom_map = NonZeroU32::new(7);

    assert_draft_stale(&molecule);
    assert_eq!(molecule.properties().owner().get(&owner_key), None);
}

#[test]
fn perception_owned_chemistry_edits_invalidate_dependent_state() {
    let mut methane = crate::molecule::MoleculeEditor::new();
    methane
        .add_atom(carbon())
        .expect("atom identifier capacity");
    crate::test_fixtures::on_draft(&mut methane, mark_all_fresh);

    let report = crate::test_fixtures::on_draft(&mut methane, |molecule| {
        valence_api::perceive_valence(molecule, ValenceModel::RdkitLike, Default::default())
    });

    assert!(report.is_ok());
    assert!(methane.perception().valence().is_some());
    assert!(methane.perception().rings().is_some());
    assert!(methane.perception().aromaticity().is_none());
    assert!(methane.perception().cip().is_none());

    let (mut benzene, _, _) = ring_molecule(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    mark_all_fresh(&mut benzene);

    aromaticity_api::perceive_aromaticity(
        &mut benzene,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("benzene should be supported");

    assert!(benzene.perception().valence().is_some());
    assert!(benzene.perception().rings().is_some());
    assert!(benzene.perception().aromaticity().is_some());
    assert!(benzene.perception().cip().is_none());
}
