use crate::perception::valence as valence_api;
use crate::perception::Perception;
use crate::stereo::cip::{
    CipAssignment, CipAssignmentFailure, CipAssignmentOptions, CipAssignmentReport, CipSkipped,
    CipSkippedReason,
};
use crate::test_fixtures::{
    carbon, element_atom, oxygen, perceive, read_smiles, read_smiles_asserting,
};
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Topology;
use kekule_core::{
    diagnostics::UnknownHydrogenCount,
    molecule::BondOrder,
    stereo::{
        StereoCarrier, StereoDescriptor, StereoElement, StereoElementId, StereoElementKind,
        TetrahedralOrientation, TetrahedralStereo,
    },
};
use std::num::NonZeroU16;

fn assign_cip(mol: &Topology, perception: &mut Perception) -> CipAssignmentReport {
    crate::stereo::cip::assign_cip_descriptors(mol, perception)
        .expect("CIP assignment should succeed")
}

/// Perceives inferred hydrogen counts, which CIP ranking requires to be known.
fn perceive_hydrogens(mol: &Topology) -> Perception {
    let mut perception = Perception::empty(mol);
    valence_api::perceive_valence(mol, &mut perception, &Default::default())
        .expect("valence perceives");
    perception
}

fn installed_cip_descriptors(perception: &Perception) -> Vec<(StereoElementId, StereoDescriptor)> {
    perception
        .cip()
        .into_iter()
        .flat_map(|cip| cip.cip_descriptors())
        .collect()
}

fn assert_cip_not_stereogenic(
    mol: &Topology,
    perception: &mut Perception,
    element: StereoElementId,
) {
    let report = assign_cip(mol, perception);
    assert!(report.assigned.is_empty());
    assert_eq!(
        report.skipped,
        vec![CipSkipped {
            element,
            reason: CipSkippedReason::NotStereogenic,
        }]
    );
    assert_eq!(
        perception.cip().and_then(|cip| cip.cip_descriptor(element)),
        None
    );
}

#[test]
fn cip_assigns_pseudoasymmetric_lowercase_descriptor_from_enantiomorphic_ligands() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let chlorine = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let fluorine = mol
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");

    let child_r = mol.add_atom(carbon()).expect("atom identifier capacity");
    let child_r_oxygen = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let child_r_nitrogen = mol
        .add_atom(element_atom("N"))
        .expect("atom identifier capacity");

    let child_s = mol.add_atom(carbon()).expect("atom identifier capacity");
    let child_s_oxygen = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let child_s_nitrogen = mol
        .add_atom(element_atom("N"))
        .expect("atom identifier capacity");

    for carrier in [chlorine, fluorine, child_r, child_s] {
        mol.add_bond(center, carrier, BondOrder::Single)
            .expect("parent carrier bond");
    }
    for (child, oxygen, nitrogen) in [
        (child_r, child_r_oxygen, child_r_nitrogen),
        (child_s, child_s_oxygen, child_s_nitrogen),
    ] {
        mol.add_bond(child, oxygen, BondOrder::Single)
            .expect("child oxygen bond");
        mol.add_bond(child, nitrogen, BondOrder::Single)
            .expect("child nitrogen bond");
    }

    let child_r_element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center: child_r,
                carriers: [
                    StereoCarrier::Atom(center),
                    StereoCarrier::Atom(child_r_oxygen),
                    StereoCarrier::Atom(child_r_nitrogen),
                    StereoCarrier::ImplicitHydrogen,
                ],
                orientation: Some(TetrahedralOrientation::CounterClockwise),
            },
        )))
        .expect("R child stereo element");
    let child_s_element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center: child_s,
                carriers: [
                    StereoCarrier::Atom(center),
                    StereoCarrier::Atom(child_s_oxygen),
                    StereoCarrier::Atom(child_s_nitrogen),
                    StereoCarrier::ImplicitHydrogen,
                ],
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("S child stereo element");
    let parent_element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: [
                    StereoCarrier::Atom(chlorine),
                    StereoCarrier::Atom(fluorine),
                    StereoCarrier::Atom(child_r),
                    StereoCarrier::Atom(child_s),
                ],
                orientation: Some(TetrahedralOrientation::CounterClockwise),
            },
        )))
        .expect("parent pseudoasymmetric stereo element");

    let mol = mol.into_unchecked();
    let mut perception = perceive_hydrogens(&mol);
    perception.set_inferred_hydrogens(center, 0);
    perception.set_inferred_hydrogens(child_r, 1);
    perception.set_inferred_hydrogens(child_s, 1);

    assign_cip(&mol, &mut perception);

    assert_eq!(
        perception
            .cip()
            .and_then(|cip| cip.cip_descriptor(child_r_element)),
        Some(StereoDescriptor::R)
    );
    assert_eq!(
        perception
            .cip()
            .and_then(|cip| cip.cip_descriptor(child_s_element)),
        Some(StereoDescriptor::S)
    );
    assert_eq!(
        perception
            .cip()
            .and_then(|cip| cip.cip_descriptor(parent_element)),
        Some(StereoDescriptor::LowerR)
    );
}

#[test]
fn cip_applies_recursive_rule1a_before_isotope_priority() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let bromine = mol
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    let mut carbon_13 = carbon();
    carbon_13 = carbon_13.with_isotope(NonZeroU16::new(13));
    let isotope_carbon = mol.add_atom(carbon_13).expect("atom identifier capacity");
    let substituted_carbon = mol.add_atom(carbon()).expect("atom identifier capacity");
    let iodine = mol
        .add_atom(element_atom("I"))
        .expect("atom identifier capacity");

    for carrier in [bromine, isotope_carbon, substituted_carbon] {
        mol.add_bond(center, carrier, BondOrder::Single)
            .expect("carrier bond");
    }
    mol.add_bond(substituted_carbon, iodine, BondOrder::Single)
        .expect("substituent bond");

    let stereo = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: [
                    StereoCarrier::Atom(bromine),
                    StereoCarrier::Atom(isotope_carbon),
                    StereoCarrier::Atom(substituted_carbon),
                    StereoCarrier::ImplicitHydrogen,
                ],
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("stereo element");

    let mol = mol.into_unchecked();
    let mut perception = perceive_hydrogens(&mol);
    perception.set_inferred_hydrogens(center, 1);

    let report = assign_cip(&mol, &mut perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: stereo,
            descriptor: StereoDescriptor::R,
        }]
    );
}

#[test]
fn cip_requires_known_implicit_hydrogen_counts() {
    // Both rows are 2-propanol, whose methyl ligands make the centre
    // nonstereogenic. Fixed counts need no perception; inferred counts do,
    // and ranking them as zero hydrogens would label the centre R.
    // Interpretation would drop the `@@`, so the tests assert it.
    for (source, unknown) in [
        ("C[C@@H](O)[CH3]", vec![0, 2]),
        ("[CH3][C@@H]([OH])[CH3]", vec![]),
    ] {
        let molecule = read_smiles_asserting(
            &source.replace("@@", ""),
            1,
            [
                StereoCarrier::Atom(AtomIndex::new(0)),
                StereoCarrier::ImplicitHydrogen,
                StereoCarrier::Atom(AtomIndex::new(2)),
                StereoCarrier::Atom(AtomIndex::new(3)),
            ],
            TetrahedralOrientation::Clockwise,
        );
        let element = StereoElementId::new(0);
        let mut perception = Perception::empty(&molecule);
        if !unknown.is_empty() {
            assert_eq!(
                crate::stereo::cip::assign_cip_descriptors(&molecule, &mut perception),
                Err(crate::stereo::cleanup::error::cip_assignment(
                    unknown
                        .iter()
                        .map(|&atom| CipAssignmentFailure::UnknownHydrogenCount(
                            UnknownHydrogenCount::new(AtomIndex::new(atom)),
                        ))
                        .collect()
                )),
                "{source}"
            );
            assert!(perception.cip().is_none(), "{source}");
            perception = perceive_hydrogens(&molecule);
        }
        assert_cip_not_stereogenic(&molecule, &mut perception, element);
    }
}

#[test]
fn failed_cip_resource_limit_restores_previous_stereo_section() {
    let molecule = read_smiles("C[C@@H](C(=O)O)N").expect("alanine parses");
    let mut perception = perceive(&molecule).expect("alanine perceives");
    let report = assign_cip(&molecule, &mut perception);
    assert_eq!(report.assigned.len(), 1);
    let before = installed_cip_descriptors(&perception);
    let before_state = perception.cip().cloned();

    let error = crate::stereo::cip::assign_cip_descriptors_with(
        &molecule,
        &mut perception,
        &CipAssignmentOptions {
            max_nodes: 1,
            ..CipAssignmentOptions::default()
        },
    )
    .expect_err("the constrained reassignment should fail");

    assert!(matches!(
        cip_failures(&error),
        [CipAssignmentFailure::LimitExceeded { element, limit }]
            if *element == StereoElementId::new(0)
                && limit.resource() == kekule_core::diagnostics::Resource::DigraphNodes
                && limit.limit() == 1
    ));
    assert_eq!(installed_cip_descriptors(&perception), before);
    assert_eq!(perception.cip(), before_state.as_ref());
    assert_eq!(
        perception
            .cip()
            .and_then(|cip| cip.cip_descriptor(StereoElementId::new(0))),
        Some(StereoDescriptor::S)
    );

    let present_empty = Perception {
        cip: Some(crate::perception::CipPerception::default()),
        ..Perception::empty(&molecule)
    };
    let mut perception = present_empty.clone();
    crate::stereo::cip::assign_cip_descriptors_with(
        &molecule,
        &mut perception,
        &CipAssignmentOptions {
            max_nodes: 1,
            ..CipAssignmentOptions::default()
        },
    )
    .expect_err("the constrained reassignment should still fail");
    assert_eq!(perception, present_empty);
}

#[test]
fn failed_cip_validation_preserves_previous_stereo_section() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let adjacent = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let nonadjacent = mol.add_atom(carbon()).expect("atom identifier capacity");
    mol.add_bond(center, adjacent, BondOrder::Single)
        .expect("center bond");
    mol.add_bond(adjacent, nonadjacent, BondOrder::Single)
        .expect("connecting bond");
    let element = StereoElementId::new(0);
    let mut stored = StereoElement::new(StereoElementKind::Tetrahedral(TetrahedralStereo {
        center,
        carriers: [StereoCarrier::Atom(adjacent); 4],
        orientation: None,
    }));
    mol.push_stereo_element_unchecked(stored.clone());
    // Inject nonadjacency through internal storage to test defensive CIP
    // validation; checked editing now rejects this malformed reference.
    let StereoElementKind::Tetrahedral(stereo) = &mut stored.kind else {
        unreachable!("test element is tetrahedral");
    };
    stereo.carriers[2] = StereoCarrier::Atom(nonadjacent);
    mol.set_stereo_element_unchecked(element, stored);
    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    perception.install_cip_descriptor(element, StereoDescriptor::R);
    let before = installed_cip_descriptors(&perception);

    let error = crate::stereo::cip::assign_cip_descriptors(&mol, &mut perception)
        .expect_err("invalid stored stereo should reject CIP assignment");

    assert!(cip_failures(&error)
        .iter()
        .all(|issue| matches!(issue, CipAssignmentFailure::InvalidStereo { .. })));
    assert_eq!(installed_cip_descriptors(&perception), before);
    assert_eq!(
        perception.cip().and_then(|cip| cip.cip_descriptor(element)),
        Some(StereoDescriptor::R)
    );

    let present_empty = Perception {
        cip: Some(crate::perception::CipPerception::default()),
        ..Perception::empty(&mol)
    };
    let mut perception = present_empty.clone();
    crate::stereo::cip::assign_cip_descriptors(&mol, &mut perception)
        .expect_err("invalid stored stereo should still reject CIP assignment");
    assert_eq!(perception, present_empty);
    assert!(perception.cip().is_some());
}

#[test]
fn successful_cip_reassignment_replaces_the_complete_descriptor_set() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let carriers = ["F", "Cl", "Br", "I"]
        .into_iter()
        .map(element_atom)
        .map(|atom| mol.add_atom(atom).expect("atom identifier capacity"))
        .collect::<Vec<_>>();
    for carrier in &carriers {
        mol.add_bond(center, *carrier, BondOrder::Single)
            .expect("carrier bond");
    }
    let kind = || {
        StereoElementKind::Tetrahedral(TetrahedralStereo {
            center,
            carriers: carriers
                .iter()
                .copied()
                .map(StereoCarrier::Atom)
                .collect::<Vec<_>>()
                .try_into()
                .unwrap(),
            orientation: Some(TetrahedralOrientation::Clockwise),
        })
    };
    let specified = mol
        .add_stereo_element(StereoElement::new(kind()))
        .expect("specified stereo element");
    let mut unknown_kind = kind();
    let StereoElementKind::Tetrahedral(stereo) = &mut unknown_kind else {
        unreachable!("test fixture is tetrahedral");
    };
    // Keep the unknown assertion on a separate center: each graph focus has
    // exactly one represented configuration, including an unknown one.
    let second_center = mol.add_atom(carbon()).unwrap();
    let mut second_carriers = Vec::new();
    for symbol in ["F", "Cl", "Br", "I"] {
        let carrier = mol.add_atom(element_atom(symbol)).unwrap();
        mol.add_bond(second_center, carrier, BondOrder::Single)
            .unwrap();
        second_carriers.push(StereoCarrier::Atom(carrier));
    }
    stereo.center = second_center;
    stereo.carriers = second_carriers.try_into().unwrap();
    stereo.orientation = None;
    let unknown = mol
        .add_stereo_element(StereoElement::new(unknown_kind))
        .expect("unknown stereo element");
    let mol = mol.into_unchecked();
    let mut perception = perceive_hydrogens(&mol);
    perception.install_cip_descriptor(specified, StereoDescriptor::S);
    perception.install_cip_descriptor(unknown, StereoDescriptor::R);

    let report = assign_cip(&mol, &mut perception);

    assert_eq!(report.assigned.len(), 1);
    assert_eq!(report.assigned[0].element, specified);
    assert_eq!(
        report.skipped,
        vec![CipSkipped {
            element: unknown,
            reason: CipSkippedReason::UnknownConfiguration,
        }]
    );
    assert_eq!(
        installed_cip_descriptors(&perception),
        vec![(specified, report.assigned[0].descriptor)]
    );
    assert_eq!(
        perception.cip().and_then(|cip| cip.cip_descriptor(unknown)),
        None
    );
}

/// The per-element failures a CIP assignment error reports, or none.
fn cip_failures(error: &crate::diagnostics::ChemistryError) -> &[CipAssignmentFailure] {
    match error.kind() {
        crate::diagnostics::ChemistryErrorKind::CipAssignment(failures) => failures,
        _ => &[],
    }
}
