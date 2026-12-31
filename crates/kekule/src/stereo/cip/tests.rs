use crate::perception::valence as valence_api;
use crate::test_fixtures::{
    carbon, coordinate_axis_graph, element_atom, implicit_h_wedge_geometry_molblock, oxygen,
    perceive, rdkit_bms986142_atrop4_molblock, rdkit_bms986142_atrop5_molblock,
    rdkit_jdq443_atrop1_molblock, rdkit_macrocycle8_ortho_hash_molblock,
    rdkit_macrocycle8_ortho_wedge_molblock, rdkit_rp6306_atrop3_molblock,
    rdkit_rp6306_atrop4_molblock, rdkit_rp6306_atrop_molblock, rdkit_zm374979_atrop1_molblock,
    rdkit_zm374979_atrop2_molblock, read_molfile, read_smiles, read_smiles_asserting,
    read_smiles_component,
};
use crate::topology::AtomIndex;
use crate::topology::Topology;
use crate::topology::TopologyEditor;
use crate::{
    diagnostics::UnknownHydrogenCount,
    molecule::BondOrder,
    perception::Perception,
    stereo::{
        AxisOrientation, AxisStereo, DoubleBondOrientation, DoubleBondStereo, StereoCarrier,
        StereoDescriptor, StereoElement, StereoElementId, StereoElementKind,
        TetrahedralOrientation, TetrahedralStereo,
    },
};
use crate::{
    stereo as stereo_api,
    stereo::{
        cip::{
            CipAssignment, CipAssignmentFailure, CipAssignmentOptions, CipAssignmentReport,
            CipSkipped, CipSkippedReason,
        },
        coordinates::CoordinateStereoOptions,
    },
};
use std::num::NonZeroU16;

fn assign_cip(mol: &Topology, perception: &mut Perception) -> CipAssignmentReport {
    stereo_api::cip::assign_cip_descriptors(mol, perception, Default::default())
        .expect("CIP assignment should succeed")
}

/// Perceives inferred hydrogen counts, which CIP ranking requires to be known.
fn perceive_hydrogens(mol: &Topology) -> Perception {
    let mut perception = Perception::empty(mol);
    valence_api::perceive_valence(mol, &mut perception, Default::default())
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

fn assigned_descriptors(report: &CipAssignmentReport) -> Vec<StereoDescriptor> {
    report
        .assigned
        .iter()
        .map(|assignment| assignment.descriptor)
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
fn successful_cip_with_no_assignments_installs_empty_stereo_section() {
    let mut mol = crate::topology::TopologyEditor::new();
    mol.add_atom(carbon()).expect("single carbon");
    let mol = mol.into_unchecked();
    let mut perception = perceive_hydrogens(&mol);
    assert!(perception.cip().is_none());

    let report = assign_cip(&mol, &mut perception);

    assert!(report.assigned.is_empty());
    assert!(report.skipped.is_empty());
    assert!(perception.cip().is_some());
    assert!(perception
        .cip()
        .expect("installed stereo section")
        .cip_descriptors()
        .next()
        .is_none());
}

#[test]
fn cip_assigns_tetrahedral_descriptors_from_stored_local_stereo() {
    let s_alanine = read_smiles("C[C@@H](C(=O)O)N").expect("alanine parses");
    let mut s_alanine_perception = perceive(&s_alanine).expect("alanine perceives");

    let report = assign_cip(&s_alanine, &mut s_alanine_perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::S,
        }]
    );
    assert_eq!(
        s_alanine_perception
            .cip()
            .and_then(|cip| cip.cip_descriptor(StereoElementId::new(0))),
        Some(StereoDescriptor::S)
    );

    let r_alanine = read_smiles("C[C@H](C(=O)O)N").expect("alanine parses");
    let mut r_alanine_perception = perceive(&r_alanine).expect("alanine perceives");

    let report = assign_cip(&r_alanine, &mut r_alanine_perception);

    assert_eq!(report.assigned[0].descriptor, StereoDescriptor::R);
}

#[test]
fn cip_matches_rdkit_for_molfile_wedge_up_and_down() {
    for (stereo_code, expected) in [(1, StereoDescriptor::S), (6, StereoDescriptor::R)] {
        let input = format!(
            "wedge {stereo_code}
kekule

  5  4  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0000    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.0000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -1.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  {stereo_code}  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
  1  5  1  0  0  0  0
M  END
"
        );
        let molecule = read_molfile(&input).expect("wedge molfile parses");
        let mut perception = perceive(&molecule).expect("wedge molfile perceives");

        let report = assign_cip(&molecule, &mut perception);

        assert_eq!(
            report.assigned,
            vec![CipAssignment {
                element: StereoElementId::new(0),
                descriptor: expected,
            }]
        );
    }
}

#[test]
fn cip_matches_rdkit_for_molfile_implicit_h_wedge_geometry() {
    let molecule = read_molfile(implicit_h_wedge_geometry_molblock())
        .expect("implicit-H wedge molfile parses");
    let mut perception = perceive(&molecule).expect("implicit-H wedge molfile perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::S,
        }]
    );
}

#[test]
fn cip_assigns_axis_descriptors_from_ranked_anchors() {
    for (left_reference, right_reference, orientation, expected) in [
        (
            AxisReference::Low,
            AxisReference::Low,
            AxisOrientation::CounterClockwise,
            StereoDescriptor::M,
        ),
        (
            AxisReference::High,
            AxisReference::Low,
            AxisOrientation::CounterClockwise,
            StereoDescriptor::P,
        ),
        (
            AxisReference::High,
            AxisReference::High,
            AxisOrientation::Clockwise,
            StereoDescriptor::P,
        ),
    ] {
        let (mol, mut perception, stereo) =
            axis_stereo_graph(left_reference, right_reference, orientation);

        let report = assign_cip(&mol, &mut perception);

        assert_eq!(
            report.assigned,
            vec![CipAssignment {
                element: stereo,
                descriptor: expected,
            }]
        );
        assert_eq!(
            perception.cip().and_then(|cip| cip.cip_descriptor(stereo)),
            Some(expected)
        );
    }
}

#[test]
fn cip_skips_axis_with_equivalent_endpoint_ligands_as_nonstereogenic() {
    let mut mol = crate::topology::TopologyEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let left_high = mol
        .add_atom(element_atom("I"))
        .expect("atom identifier capacity");
    let left_low = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right_a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right_b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let axis = mol.add_bond(left, right, BondOrder::Single).expect("axis");
    for carrier in [left_high, left_low] {
        mol.add_bond(left, carrier, BondOrder::Single)
            .expect("left carrier bond");
    }
    for carrier in [right_a, right_b] {
        mol.add_bond(right, carrier, BondOrder::Single)
            .expect("right carrier bond");
    }
    let stereo = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Axis(AxisStereo {
            axis,
            carriers: [StereoCarrier::Atom(left_high), StereoCarrier::Atom(right_a)],
            orientation: Some(AxisOrientation::CounterClockwise),
        })))
        .expect("axis stereo element");

    let mol = mol.into_unchecked();
    let mut perception = perceive_hydrogens(&mol);
    assert_cip_not_stereogenic(&mol, &mut perception, stereo);
}

#[test]
fn cip_assigns_axis_descriptor_after_coordinate_stereo_materialization() {
    let (molecule, positions, _axis) = coordinate_axis_graph(true);
    let (mol, _, materialization_report) = stereo_api::coordinates::materialize_coordinate_stereo(
        &molecule,
        &positions,
        CoordinateStereoOptions { infer_axes: true },
    )
    .expect("coordinate axis materialization");
    assert_eq!(materialization_report.created_elements.len(), 1);

    let mut perception = perceive_hydrogens(&mol);

    let report = assign_cip(&mol, &mut perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::P,
        }]
    );
    assert_eq!(
        perception
            .cip()
            .and_then(|cip| cip.cip_descriptor(StereoElementId::new(0))),
        Some(StereoDescriptor::P)
    );
}

#[test]
fn cip_assigns_pseudo_axis_descriptors_for_pseudoasymmetric_endpoint_ordering() {
    for (orientation, expected) in [
        (AxisOrientation::CounterClockwise, StereoDescriptor::LowerM),
        (AxisOrientation::Clockwise, StereoDescriptor::LowerP),
    ] {
        let (mol, mut perception, axis_element) = pseudoasymmetric_axis_graph(orientation);

        assign_cip(&mol, &mut perception);

        assert_eq!(
            perception
                .cip()
                .and_then(|cip| cip.cip_descriptor(axis_element)),
            Some(expected)
        );
    }
}

#[test]
fn cip_axis_with_two_enantiomorphic_endpoint_pairs_is_absolute() {
    for (orientation, expected) in [
        (AxisOrientation::CounterClockwise, StereoDescriptor::M),
        (AxisOrientation::Clockwise, StereoDescriptor::P),
    ] {
        let mut editor = TopologyEditor::new();
        let left = editor.add_atom(carbon()).expect("left endpoint");
        let right = editor.add_atom(carbon()).expect("right endpoint");
        let axis = editor
            .add_bond(left, right, BondOrder::Single)
            .expect("axis bond");
        let (left_r, _) = add_enantiomorphic_tetrahedral_carriers(&mut editor, left);
        let (right_r, _) = add_enantiomorphic_tetrahedral_carriers(&mut editor, right);
        let element = editor
            .add_stereo_element(StereoElement::new(StereoElementKind::Axis(AxisStereo {
                axis,
                carriers: [StereoCarrier::Atom(left_r), StereoCarrier::Atom(right_r)],
                orientation: Some(orientation),
            })))
            .expect("axis assertion");
        let molecule = editor.finish().expect("molecule").0;
        let mut perception = perceive_hydrogens(&molecule);
        assign_cip(&molecule, &mut perception);
        assert_eq!(
            perception.cip().and_then(|cip| cip.cip_descriptor(element)),
            Some(expected)
        );
    }
}

#[test]
fn cip_default_depth_resolves_a_remote_constitutional_difference() {
    let smiles = format!("F[C@](Cl)({}O){}", "C".repeat(40), "C".repeat(41));
    let molecule = read_smiles(&smiles).expect("long acyclic ligands");
    let mut perception = perceive(&molecule).expect("perceive");
    let previous = perception.clone();
    let error = stereo_api::cip::assign_cip_descriptors(
        &molecule,
        &mut perception,
        CipAssignmentOptions {
            max_depth: 32,
            ..CipAssignmentOptions::default()
        },
    )
    .expect_err("the distinguishing atom is beyond depth 32");
    assert!(matches!(
        cip_failures(&error),
        [CipAssignmentFailure::LimitExceeded { element, limit }]
            if *element == StereoElementId::new(0)
                && limit.resource() == crate::diagnostics::Resource::DigraphDepth
                && limit.limit() == 32
    ));
    assert_eq!(perception, previous);
    // Cl > F > oxygen-terminated carbon chain > hydrocarbon chain. The
    // represented orientation gives R, independently checked with RDKit.
    assert_eq!(
        assign_cip(&molecule, &mut perception).assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::R,
        }]
    );
}

#[test]
fn cip_stops_at_the_first_distinguishing_shell_within_the_node_budget() {
    for smiles in ["F[C@](Cl)(CCCO)CCCC", "CCCC[C@@](Cl)(F)CCCO"] {
        let molecule = read_smiles(smiles).expect("shell regression");
        let mut perception = perceive(&molecule).expect("perceive");
        let expected = assign_cip(&molecule, &mut perception);
        assert_eq!(expected.assigned.len(), 1);
        let actual = stereo_api::cip::assign_cip_descriptors(
            &molecule,
            &mut perception,
            CipAssignmentOptions {
                max_depth: 32,
                max_nodes: 10,
            },
        )
        .expect("ten ligand nodes suffice to reach the distinguishing oxygen");
        assert_eq!(actual, expected);
        let previous = perception.clone();
        let error = stereo_api::cip::assign_cip_descriptors(
            &molecule,
            &mut perception,
            CipAssignmentOptions {
                max_depth: 32,
                max_nodes: 9,
            },
        )
        .expect_err("the first distinguishing shell must fit in its entirety");
        assert!(matches!(
            cip_failures(&error),
            [CipAssignmentFailure::LimitExceeded { element, limit }]
                if *element == StereoElementId::new(0)
                    && limit.resource() == crate::diagnostics::Resource::DigraphNodes
                    && limit.limit() == 9
        ));
        assert_eq!(perception, previous);
    }
}

#[test]
fn cip_depth_limit_cannot_promote_isotope_rule_or_claim_nonstereogenicity() {
    // The second center, `F[C@](Cl)(CCCC)CCCC`, has two butyls, so
    // interpretation would drop its `@`.
    let butyls = read_smiles_asserting(
        "FC(Cl)(CCCC)CCCC",
        1,
        [0, 2, 3, 7].map(|atom| StereoCarrier::Atom(AtomIndex::new(atom))),
        TetrahedralOrientation::CounterClockwise,
    );
    let isotopes = read_smiles("N[C@@H]([13CH2]CCC)CCCCO").expect("depth regression");
    for molecule in [isotopes, butyls] {
        let mut perception = perceive(&molecule).expect("perceive");
        assign_cip(&molecule, &mut perception);
        let previous = perception.clone();
        let error = stereo_api::cip::assign_cip_descriptors(
            &molecule,
            &mut perception,
            CipAssignmentOptions {
                max_depth: 0,
                ..CipAssignmentOptions::default()
            },
        )
        .expect_err("a truncated constitutional tie cannot be resolved");
        assert!(matches!(
            cip_failures(&error),
            [CipAssignmentFailure::LimitExceeded { element, limit }]
                if *element == StereoElementId::new(0)
                    && limit.resource() == crate::diagnostics::Resource::DigraphDepth
                    && limit.limit() == 0
        ));
        assert_eq!(perception, previous);
    }
}

#[test]
fn cip_matches_rdkit_for_molfile_atropisomeric_axis() {
    let molecule =
        read_molfile(rdkit_rp6306_atrop_molblock()).expect("RDKit atropisomer fixture parses");
    let mut perception = perceive(&molecule).expect("atropisomer fixture perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::P,
        }]
    );
    assert_eq!(
        perception
            .cip()
            .and_then(|cip| cip.cip_descriptor(StereoElementId::new(0))),
        Some(StereoDescriptor::P)
    );
}

#[test]
fn cip_matches_rdkit_for_alternate_molfile_atropisomeric_wedge() {
    let molecule = read_molfile(rdkit_rp6306_atrop3_molblock())
        .expect("RDKit alternate atropisomer fixture parses");
    let mut perception = perceive(&molecule).expect("atropisomer fixture perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::P,
        }]
    );
}

#[test]
fn cip_axis_ranking_is_stable_across_all_carbon_aromatic_source_kekule_variants() {
    let molecule = read_molfile(rdkit_rp6306_atrop4_molblock())
        .expect("fully declared RDKit atropisomer fixture interprets");
    let mut perception = perceive(&molecule).expect("atropisomer fixture perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(assigned_descriptors(&report), vec![StereoDescriptor::P]);

    let molecule = read_molfile(rdkit_bms986142_atrop4_molblock())
        .expect("omitted tetrahedral hydrogen interprets");
    let mut perception = perceive(&molecule).expect("BMS atropisomer perceives");
    assert_eq!(
        assigned_descriptors(&assign_cip(&molecule, &mut perception)),
        vec![StereoDescriptor::S, StereoDescriptor::P]
    );
}

#[test]
fn cip_axis_ranking_preserves_heteromancude_source_kekule_guardrail() {
    let molecule = read_molfile(rdkit_jdq443_atrop1_molblock())
        .expect("RDKit JDQ443 atropisomer fixture parses");
    let mut perception = perceive(&molecule).expect("JDQ443 atropisomer fixture perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::M,
        }]
    );
}

#[test]
fn molfile_interpretation_preserves_atrop_fixtures_with_omitted_hydrogens() {
    for (fixture, expected) in [
        (
            rdkit_bms986142_atrop5_molblock(),
            [StereoDescriptor::S, StereoDescriptor::P],
        ),
        (
            rdkit_zm374979_atrop1_molblock(),
            [StereoDescriptor::R, StereoDescriptor::M],
        ),
        (
            rdkit_zm374979_atrop2_molblock(),
            [StereoDescriptor::R, StereoDescriptor::M],
        ),
    ] {
        let molecule = read_molfile(fixture).expect("source hydrogen interprets");
        let mut perception = perceive(&molecule).expect("atropisomer perceives");
        assert_eq!(
            assigned_descriptors(&assign_cip(&molecule, &mut perception)),
            expected
        );
    }
}

#[test]
fn cip_matches_rdkit_for_ring_internal_molfile_atropisomeric_axis() {
    for (fixture, expected) in [
        (
            rdkit_macrocycle8_ortho_wedge_molblock(),
            StereoDescriptor::M,
        ),
        (rdkit_macrocycle8_ortho_hash_molblock(), StereoDescriptor::P),
    ] {
        let molecule = read_molfile(fixture).expect("RDKit macrocycle atropisomer fixture parses");
        let mut perception = perceive(&molecule).expect("macrocycle atropisomer fixture perceives");

        let report = assign_cip(&molecule, &mut perception);

        assert_eq!(report.assigned.len(), 1);
        assert_eq!(report.assigned[0].descriptor, expected);
    }
}

#[test]
fn cip_matches_rdkit_for_pubchem_start_atom_bracket_h_tetrahedral_centers() {
    let molecule = read_smiles("[C@@H]([C@H](C(=O)O)O)(C(=O)O)O").expect("tartrate parses");
    let mut perception = perceive(&molecule).expect("tartrate perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        assigned_descriptors(&report),
        vec![StereoDescriptor::R, StereoDescriptor::R]
    );
}

#[derive(Debug, Clone, Copy)]
enum AxisReference {
    High,
    Low,
}

fn axis_stereo_graph(
    left_reference: AxisReference,
    right_reference: AxisReference,
    orientation: AxisOrientation,
) -> (Topology, Perception, StereoElementId) {
    let mut mol = crate::topology::TopologyEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let left_high = mol
        .add_atom(element_atom("I"))
        .expect("atom identifier capacity");
    let left_low = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right_high = mol
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    let right_low = mol.add_atom(carbon()).expect("atom identifier capacity");
    let axis = mol.add_bond(left, right, BondOrder::Single).expect("axis");
    mol.add_bond(left, left_high, BondOrder::Single)
        .expect("left high");
    mol.add_bond(left, left_low, BondOrder::Single)
        .expect("left low");
    mol.add_bond(right, right_high, BondOrder::Single)
        .expect("right high");
    mol.add_bond(right, right_low, BondOrder::Single)
        .expect("right low");

    let left_carrier = match left_reference {
        AxisReference::High => left_high,
        AxisReference::Low => left_low,
    };
    let right_carrier = match right_reference {
        AxisReference::High => right_high,
        AxisReference::Low => right_low,
    };
    let stereo = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Axis(AxisStereo {
            axis,
            carriers: [
                StereoCarrier::Atom(left_carrier),
                StereoCarrier::Atom(right_carrier),
            ],
            orientation: Some(orientation),
        })))
        .expect("axis stereo element");
    let mol = mol.finish().expect("connected axis fixture").0;
    let perception = perceive_hydrogens(&mol);
    (mol, perception, stereo)
}

#[test]
fn cip_matches_rdkit_for_smiles_ring_digit_tetrahedral_order() {
    let molecule = read_smiles("CC(C)C[C@@H]1CN2CCC3=CC(=C(C=C3C2CC1=O)OC)O[11CH3]")
        .expect("ring chiral molecule parses");
    let mut perception = perceive(&molecule).expect("ring chiral molecule perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::R,
        }]
    );
}

#[test]
fn cip_matches_rdkit_for_branch_preserving_sugar_ligand_ranking() {
    let molecule = read_smiles("C1=C2C(=NC=N1)N(C=N2)[C@H]3[C@@H]([C@@H]([C@H](O3)COP(=O)(O)O)O)O")
        .expect("nucleotide sugar parses");
    let mut perception = perceive(&molecule).expect("nucleotide sugar perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        assigned_descriptors(&report),
        vec![
            StereoDescriptor::R,
            StereoDescriptor::R,
            StereoDescriptor::S,
            StereoDescriptor::R,
        ]
    );
}

#[test]
fn cip_matches_rdkit_for_fused_ring_paired_breadth_first_ranking() {
    let molecule =
        read_smiles("CC(=O)OC[C@]1([C@@H](CC[C@@]2(C1C[C@@H]([C@]34[C@H]2CC[C@@H](C3)C(=C)C4)OC(=O)C5=CC=C(C=C5)OC)C)OC(=O)C6=CC=C(C=C6)OC)C")
            .expect("polycycle parses");
    let mut perception = perceive(&molecule).expect("polycycle perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        assigned_descriptors(&report),
        vec![
            StereoDescriptor::S,
            StereoDescriptor::R,
            StereoDescriptor::S,
            StereoDescriptor::S,
            StereoDescriptor::R,
            StereoDescriptor::S,
            StereoDescriptor::S,
        ]
    );
}

#[test]
fn cip_matches_rdkit_for_polyene_directional_double_bonds() {
    let molecule =
        read_smiles("CC1=C(C(CCC1)(C)C)/C=C/C(=C/C=C/C(C)C=C)/C").expect("polyene parses");
    let mut perception = perceive(&molecule).expect("polyene perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        assigned_descriptors(&report),
        vec![
            StereoDescriptor::E,
            StereoDescriptor::E,
            StereoDescriptor::E
        ]
    );
}

#[test]
fn cip_skips_small_ring_double_bond_stereo_but_assigns_cyclooctene() {
    let cyclohexene = read_smiles("C1C=CCCC1").expect("cyclohexene parses");
    let mut cyclohexene_perception = perceive(&cyclohexene).expect("cyclohexene perceives");
    assert!(cyclohexene
        .stereo_elements()
        .all(|(_, element)| !matches!(element.kind, StereoElementKind::DoubleBond(_))));

    let cip_report = assign_cip(&cyclohexene, &mut cyclohexene_perception);
    assert!(cip_report.assigned.is_empty());

    let cyclooctene = read_smiles(r"C1/C=C\CCCCC1").expect("marked cyclooctene parses");
    let mut cyclooctene_perception = perceive(&cyclooctene).expect("marked cyclooctene perceives");
    let cip_report = assign_cip(&cyclooctene, &mut cyclooctene_perception);

    assert_eq!(assigned_descriptors(&cip_report), vec![StereoDescriptor::Z]);
}

#[test]
fn cip_labels_explicitly_asserted_small_ring_double_bond() {
    let mut mol = crate::topology::TopologyEditor::new();
    let atoms = (0..6)
        .map(|_| mol.add_atom(carbon()).expect("atom identifier capacity"))
        .collect::<Vec<_>>();
    let double_bond = mol
        .add_bond(atoms[0], atoms[1], BondOrder::Double)
        .expect("double bond");
    for (left, right) in [
        (atoms[1], atoms[2]),
        (atoms[2], atoms[3]),
        (atoms[3], atoms[4]),
        (atoms[4], atoms[5]),
        (atoms[5], atoms[0]),
    ] {
        mol.add_bond(left, right, BondOrder::Single)
            .expect("ring bond");
    }
    let stereo = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond: double_bond,
                left: atoms[0],
                right: atoms[1],
                left_carrier: StereoCarrier::Atom(atoms[5]),
                right_carrier: StereoCarrier::Atom(atoms[2]),
                orientation: Some(DoubleBondOrientation::Together),
            },
        )))
        .expect("double-bond stereo element");

    let mol = mol.into_unchecked();
    let mut perception = perceive_hydrogens(&mol);
    let report = assign_cip(&mol, &mut perception);
    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: stereo,
            descriptor: StereoDescriptor::Z
        }]
    );
}

#[test]
fn cip_labels_asserted_ring_bonds_independently_of_candidate_perception() {
    // RDKit 2026.03.5 AssignCIPLabels ranks explicit CIS/TRANS assertions on
    // small rings, aromatic Kekule bonds, and endocyclic imines alike.
    for smiles in [
        "C1=CCCCC1",
        "C1=CCCCCC1",
        "C1=CCCCCCC1",
        "C1=NCCCCCCC1",
        "C1=CC=CC=C1",
    ] {
        for (orientation, expected) in [
            (DoubleBondOrientation::Together, StereoDescriptor::Z),
            (DoubleBondOrientation::Opposite, StereoDescriptor::E),
        ] {
            let mut molecule = read_smiles(smiles).expect("ring molecule parses");
            let (bond, left, right) = molecule
                .bonds()
                .find_map(|(id, bond)| {
                    (bond.order == BondOrder::Double).then_some((id, bond.a(), bond.b()))
                })
                .expect("localized double bond");
            let left_carrier = molecule
                .neighbors(left)
                .unwrap()
                .find(|atom| *atom != right)
                .unwrap();
            let right_carrier = molecule
                .neighbors(right)
                .unwrap()
                .find(|atom| *atom != left)
                .unwrap();
            let element = crate::test_fixtures::edit(&mut molecule, |editor| {
                editor
                    .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
                        DoubleBondStereo {
                            bond,
                            left,
                            right,
                            left_carrier: StereoCarrier::Atom(left_carrier),
                            right_carrier: StereoCarrier::Atom(right_carrier),
                            orientation: Some(orientation),
                        },
                    )))
                    .expect("explicit bond assertion")
            });
            let mut perception = perceive(&molecule).expect("ring molecule perceives");
            let report = assign_cip(&molecule, &mut perception);
            assert_eq!(
                report.assigned,
                vec![CipAssignment {
                    element,
                    descriptor: expected
                }],
                "{smiles}"
            );
        }
    }
}

#[test]
fn cip_skips_double_bond_with_equivalent_endpoint_ligands_as_nonstereogenic() {
    let mut mol = crate::topology::TopologyEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let double_bond = mol
        .add_bond(left, right, BondOrder::Double)
        .expect("double bond");
    let fluorine = mol
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    let chlorine = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let methyl_a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let methyl_b = mol.add_atom(carbon()).expect("atom identifier capacity");
    for carrier in [fluorine, chlorine] {
        mol.add_bond(left, carrier, BondOrder::Single)
            .expect("left carrier bond");
    }
    for carrier in [methyl_a, methyl_b] {
        mol.add_bond(right, carrier, BondOrder::Single)
            .expect("right carrier bond");
    }
    let stereo = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond: double_bond,
                left,
                right,
                left_carrier: StereoCarrier::Atom(fluorine),
                right_carrier: StereoCarrier::Atom(methyl_a),
                orientation: Some(DoubleBondOrientation::Together),
            },
        )))
        .expect("double-bond stereo element");

    let mol = mol.into_unchecked();
    let mut perception = perceive_hydrogens(&mol);
    assert_cip_not_stereogenic(&mol, &mut perception, stereo);
}

#[test]
fn cip_skips_endocyclic_kekule_bond_stereo_after_ring_perception() {
    let molecule =
        read_smiles("CC\\1=C(/C/2=C/C3=C(C(=C(N3)/C=C\\4/[C@@](C(=C(N4)/C=C\\5/[C@@](C(=C(N5)/C=C1\\N2)O)(C)CC(=O)O)O)(C)CC(=O)O)C)CCC(=O)O)CCC(=O)O")
            .expect("CID 445170 parses");
    let mut perception = perceive(&molecule).expect("CID 445170 perceives");

    assign_cip(&molecule, &mut perception);

    let bond_descriptors = double_bond_descriptor_map(&molecule, &perception);
    assert_eq!(
        bond_descriptors,
        vec![
            (3, 4, StereoDescriptor::Z),
            (10, 11, StereoDescriptor::Z),
            (16, 17, StereoDescriptor::Z),
            (22, 23, StereoDescriptor::Z),
        ]
    );
}

#[test]
fn cip_matches_rdkit_for_large_fused_ring_with_many_centers() {
    let molecule =
        read_smiles("CN1CC[C@@]23[C@H]4[C@H]1CC5=C2C(=C(C=C5)OC)O[C@@H]3[C@]6(C4)C(=O)C7=C8N6CCC9=C8C(=C(C=C9)OC)OC1=C7C=CC(=C1O)OC")
            .expect("fused ring parses");
    let mut perception = perceive(&molecule).expect("fused ring perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        assigned_descriptors(&report),
        vec![
            StereoDescriptor::R,
            StereoDescriptor::S,
            StereoDescriptor::R,
            StereoDescriptor::S,
            StereoDescriptor::R
        ]
    );
}

#[test]
fn cip_assigns_double_bond_descriptors_from_ranked_carriers() {
    let together = read_smiles("C(=C\\F)\\F").expect("alkene parses");
    let mut together_perception = perceive(&together).expect("alkene perceives");

    let report = assign_cip(&together, &mut together_perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::Z,
        }]
    );

    let opposite = read_smiles("C(=C/F)\\F").expect("alkene parses");
    let mut opposite_perception = perceive(&opposite).expect("alkene perceives");

    let report = assign_cip(&opposite, &mut opposite_perception);

    assert_eq!(report.assigned[0].descriptor, StereoDescriptor::E);
}

#[test]
fn cip_assigns_sequence_descriptors_for_pseudoasymmetric_double_bond_endpoints() {
    for (orientation, expected) in [
        (DoubleBondOrientation::Together, StereoDescriptor::SeqCis),
        (DoubleBondOrientation::Opposite, StereoDescriptor::SeqTrans),
    ] {
        let (mol, mut perception, double_bond_element) =
            pseudoasymmetric_double_bond_graph(orientation);

        assign_cip(&mol, &mut perception);

        assert_eq!(
            perception
                .cip()
                .and_then(|cip| cip.cip_descriptor(double_bond_element)),
            Some(expected)
        );
    }
}

#[test]
fn cip_uses_rule3_embedded_e_z_descriptors_to_order_ligands() {
    let molecule = read_smiles("Br[C@H](/C=C/F)/C=C\\F").expect("Rule 3 alkene pair parses");
    let mut perception = perceive(&molecule).expect("Rule 3 alkene pair perceives");

    assign_cip(&molecule, &mut perception);

    let atom_descriptors = tetrahedral_descriptor_map(&molecule, &perception);
    let bond_descriptors = double_bond_descriptor_map(&molecule, &perception);

    assert_eq!(atom_descriptors, vec![(1, StereoDescriptor::R)]);
    assert_eq!(
        bond_descriptors,
        vec![(2, 3, StereoDescriptor::E), (5, 6, StereoDescriptor::Z)]
    );
}

fn pseudoasymmetric_double_bond_graph(
    orientation: DoubleBondOrientation,
) -> (Topology, Perception, StereoElementId) {
    let mut mol = crate::topology::TopologyEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let double_bond = mol
        .add_bond(left, right, BondOrder::Double)
        .expect("double bond");
    let (child_r, _) = add_enantiomorphic_tetrahedral_carriers(&mut mol, left);

    let chlorine = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let fluorine = mol
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");

    for carrier in [chlorine, fluorine] {
        mol.add_bond(right, carrier, BondOrder::Single)
            .expect("right carrier bond");
    }
    let double_bond_element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond: double_bond,
                left,
                right,
                left_carrier: StereoCarrier::Atom(child_r),
                right_carrier: StereoCarrier::Atom(chlorine),
                orientation: Some(orientation),
            },
        )))
        .expect("double-bond stereo element");

    let mol = mol.finish().expect("connected double-bond fixture").0;
    let perception = perceive_hydrogens(&mol);
    (mol, perception, double_bond_element)
}

fn pseudoasymmetric_axis_graph(
    orientation: AxisOrientation,
) -> (Topology, Perception, StereoElementId) {
    let mut mol = crate::topology::TopologyEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let axis = mol.add_bond(left, right, BondOrder::Single).expect("axis");
    let (child_r, _child_s) = add_enantiomorphic_tetrahedral_carriers(&mut mol, left);

    let chlorine = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let fluorine = mol
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    for carrier in [chlorine, fluorine] {
        mol.add_bond(right, carrier, BondOrder::Single)
            .expect("right carrier bond");
    }

    let axis_element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Axis(AxisStereo {
            axis,
            carriers: [StereoCarrier::Atom(child_r), StereoCarrier::Atom(chlorine)],
            orientation: Some(orientation),
        })))
        .expect("axis stereo element");

    let mol = mol.finish().expect("connected axis fixture").0;
    let perception = perceive_hydrogens(&mol);
    (mol, perception, axis_element)
}

fn add_enantiomorphic_tetrahedral_carriers(
    mol: &mut TopologyEditor,
    parent: AtomIndex,
) -> (AtomIndex, AtomIndex) {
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

    for carrier in [child_r, child_s] {
        mol.add_bond_unpruned(parent, carrier, BondOrder::Single)
            .expect("parent carrier bond");
    }
    for (child, oxygen, nitrogen) in [
        (child_r, child_r_oxygen, child_r_nitrogen),
        (child_s, child_s_oxygen, child_s_nitrogen),
    ] {
        mol.add_bond_unpruned(child, oxygen, BondOrder::Single)
            .expect("child oxygen bond");
        mol.add_bond_unpruned(child, nitrogen, BondOrder::Single)
            .expect("child nitrogen bond");
    }

    mol.add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
        TetrahedralStereo {
            center: child_r,
            carriers: [
                StereoCarrier::Atom(parent),
                StereoCarrier::Atom(child_r_oxygen),
                StereoCarrier::Atom(child_r_nitrogen),
                StereoCarrier::ImplicitHydrogen,
            ],
            orientation: Some(TetrahedralOrientation::CounterClockwise),
        },
    )))
    .expect("R child stereo element");
    mol.add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
        TetrahedralStereo {
            center: child_s,
            carriers: [
                StereoCarrier::Atom(parent),
                StereoCarrier::Atom(child_s_oxygen),
                StereoCarrier::Atom(child_s_nitrogen),
                StereoCarrier::ImplicitHydrogen,
            ],
            orientation: Some(TetrahedralOrientation::Clockwise),
        },
    )))
    .expect("S child stereo element");

    (child_r, child_s)
}

#[test]
fn cip_assigns_pseudoasymmetric_lowercase_descriptor_from_enantiomorphic_ligands() {
    let mut mol = crate::topology::TopologyEditor::new();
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
fn cip_bootstraps_coupled_pseudoasymmetric_tetrahedral_centers() {
    let molecule = read_smiles("CC1=NC(=NN1)[C@@H]2CC[C@H](CC2)NC3CCC3CC(C)C")
        .expect("para-stereo scaffold parses");
    let mut perception = perceive(&molecule).expect("para-stereo scaffold perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(report.assigned.len(), 2);
    let descriptors = tetrahedral_descriptor_map(&molecule, &perception);
    assert_eq!(
        descriptors,
        vec![(6, StereoDescriptor::LowerR), (9, StereoDescriptor::LowerR)]
    );
}

#[test]
fn cip_matches_rdkit_for_para_stereochemistry_with_directional_double_bonds() {
    for (smiles, expected) in [
        (
            r"C\C=C/[C@@H](\C=C\O)[C@H](C)[C@H](\C=C/C)\C=C\O",
            vec![
                (3, StereoDescriptor::R),
                (7, StereoDescriptor::LowerR),
                (9, StereoDescriptor::S),
            ],
        ),
        (
            r"C\C=C/[C@@H](\C=C\C)[C@H](C)[C@H](\C=C/C)\C=C\C",
            vec![
                (3, StereoDescriptor::R),
                (7, StereoDescriptor::LowerR),
                (9, StereoDescriptor::S),
            ],
        ),
    ] {
        let molecule = read_smiles(smiles).expect("RDKit para-stereochemistry scaffold parses");
        let mut perception =
            perceive(&molecule).expect("RDKit para-stereochemistry scaffold perceives");

        assign_cip(&molecule, &mut perception);

        assert_eq!(tetrahedral_descriptor_map(&molecule, &perception), expected);
    }
}

#[test]
fn cip_matches_rdkit_for_auxiliary_stereochemistry_beyond_initial_expansion() {
    let molecule = read_smiles("CC[C@H](C)CCCCC[C@H]1CC[C@@H](C)CC1")
        .expect("RDKit auxiliary para-stereochemistry scaffold parses");
    let mut perception =
        perceive(&molecule).expect("RDKit auxiliary para-stereochemistry scaffold perceives");

    assign_cip(&molecule, &mut perception);

    assert_eq!(
        tetrahedral_descriptor_map(&molecule, &perception),
        vec![
            (2, StereoDescriptor::S),
            (9, StereoDescriptor::LowerS),
            (12, StereoDescriptor::S)
        ]
    );
}

#[test]
fn cip_matches_rdkit_for_cyclohexane_pseudo_symmetry_examples() {
    for (smiles, expected) in [
        (
            "OC(=O)[C@H]1CC[C@@H](CC1)O[C@@H](F)Cl",
            vec![
                (3, StereoDescriptor::S),
                (6, StereoDescriptor::LowerR),
                (10, StereoDescriptor::S),
            ],
        ),
        (
            "OC(=O)[C@H]1CC[C@@H](CC1)O[CH](Cl)Cl",
            vec![(3, StereoDescriptor::LowerR), (6, StereoDescriptor::LowerR)],
        ),
    ] {
        let molecule = read_smiles(smiles).expect("RDKit pseudo-symmetry scaffold parses");
        let mut perception = perceive(&molecule).expect("RDKit pseudo-symmetry scaffold perceives");

        assign_cip(&molecule, &mut perception);

        assert_eq!(tetrahedral_descriptor_map(&molecule, &perception), expected);
    }
}

#[test]
fn cip_preserves_absolute_centers_next_to_pseudoasymmetric_ring_center() {
    let molecule = read_smiles("CCOC=1C=CC(=CC1OCC)C(C)N[C@H]2CC[C@]3(C[C@H]3C#N)CC2")
        .expect("mixed absolute and pseudoasymmetric scaffold parses");
    let mut perception = perceive(&molecule).expect("mixed scaffold perceives");

    assign_cip(&molecule, &mut perception);

    let descriptors = tetrahedral_descriptor_map(&molecule, &perception);
    assert_eq!(
        descriptors,
        vec![
            (15, StereoDescriptor::S),
            (18, StereoDescriptor::LowerS),
            (20, StereoDescriptor::R)
        ]
    );
}

#[test]
fn cip_bootstraps_coupled_pseudoasymmetric_fused_ring_centers() {
    let molecule = read_smiles("O=S(=O)(N[C@H]1C[C@H](C1)C2=NN=C3CCCCCN23)C4CC54CCC5")
        .expect("fused para-stereo scaffold parses");
    let mut perception = perceive(&molecule).expect("fused para-stereo scaffold perceives");

    assign_cip(&molecule, &mut perception);

    let descriptors = tetrahedral_descriptor_map(&molecule, &perception);
    assert_eq!(
        descriptors,
        vec![(4, StereoDescriptor::LowerS), (6, StereoDescriptor::LowerS)]
    );
}

#[test]
fn cip_bootstraps_coupled_pseudoasymmetric_cyclopentane_centers() {
    let molecule = read_smiles("CC=1N=CC(=CN1)C(=O)N[C@@H]2C[C@H](CNC(=O)C=3C=NC(=NC3)C(F)(F)F)C2")
        .expect("cyclopentane para-stereo scaffold parses");
    let mut perception = perceive(&molecule).expect("cyclopentane para-stereo scaffold perceives");

    assign_cip(&molecule, &mut perception);

    let descriptors = tetrahedral_descriptor_map(&molecule, &perception);
    assert_eq!(
        descriptors,
        vec![
            (10, StereoDescriptor::LowerS),
            (12, StereoDescriptor::LowerS)
        ]
    );
}

#[test]
fn cip_marks_middle_center_pseudoasymmetric_in_fused_three_center_system() {
    let molecule = read_smiles("CCC1(CCOCC1)C(=O)N2C[C@H]3[C@H](NC(=O)C4=CN(C)C(=O)C=N4)[C@H]3C2")
        .expect("three-center fused scaffold parses");
    let mut perception = perceive(&molecule).expect("three-center fused scaffold perceives");

    assign_cip(&molecule, &mut perception);

    let descriptors = tetrahedral_descriptor_map(&molecule, &perception);
    assert_eq!(
        descriptors,
        vec![
            (12, StereoDescriptor::S),
            (13, StereoDescriptor::LowerS),
            (25, StereoDescriptor::R)
        ]
    );
}

#[test]
fn cip_bootstraps_enamine_coupled_cyclobutane_pseudoasymmetric_centers() {
    let molecule =
        read_smiles("O=C(CCC(=O)N1CCC(=N1)C=2C=CC=CC2)N[C@@H]3C[C@H](C3)C4=CC=CC(=C4)C=5N=NNN5")
            .expect("Enamine coupled pseudoasymmetric scaffold parses");
    let mut perception = perceive(&molecule).expect("Enamine coupled scaffold perceives");

    assign_cip(&molecule, &mut perception);

    let descriptors = tetrahedral_descriptor_map(&molecule, &perception);
    assert_eq!(
        descriptors,
        vec![
            (18, StereoDescriptor::LowerR),
            (20, StereoDescriptor::LowerR)
        ]
    );
}

#[test]
fn cip_matches_rdkit_for_enamine_quaternary_ring_center() {
    let molecule = read_smiles("C[C@]1(O)C[C@H](C1)C(=O)N2CC[C@H](CCNC(=O)C[C@@H]3CCCC[C@H]3O)C2")
        .expect("Enamine quaternary ring-center scaffold parses");
    let mut perception = perceive(&molecule).expect("Enamine quaternary scaffold perceives");

    assign_cip(&molecule, &mut perception);

    let descriptors = tetrahedral_descriptor_map(&molecule, &perception);
    assert_eq!(
        descriptors,
        vec![
            (1, StereoDescriptor::S),
            (4, StereoDescriptor::LowerS),
            (11, StereoDescriptor::S),
            (18, StereoDescriptor::S),
            (23, StereoDescriptor::R)
        ]
    );
}

#[test]
fn cip_matches_rdkit_for_enamine_fused_three_center_pseudoasymmetry() {
    let molecule = read_smiles("CC1=CSC=C1C(=O)N2C[C@H]3[C@H](CNC(=O)CN4CCC(C)CC4)[C@H]3C2")
        .expect("Enamine fused three-center scaffold parses");
    let mut perception =
        perceive(&molecule).expect("Enamine fused three-center scaffold perceives");

    assign_cip(&molecule, &mut perception);

    let descriptors = tetrahedral_descriptor_map(&molecule, &perception);
    assert_eq!(
        descriptors,
        vec![
            (10, StereoDescriptor::S),
            (11, StereoDescriptor::LowerR),
            (24, StereoDescriptor::R)
        ]
    );
}

#[test]
fn cip_matches_rdkit_for_enamine_fused_ring_dual_pseudoasymmetry() {
    let molecule =
        read_smiles("CC(C)(C)C(=O)N[C@H]1C[C@H]2C[C@H](C[C@H]2C1)NC(=O)C=3C=CC=CC3N4C=NC=N4")
            .expect("Enamine fused-ring dual pseudoasymmetric scaffold parses");
    let mut perception =
        perceive(&molecule).expect("Enamine fused-ring dual pseudoasymmetric scaffold perceives");

    assign_cip(&molecule, &mut perception);

    let descriptors = tetrahedral_descriptor_map(&molecule, &perception);
    assert_eq!(
        descriptors,
        vec![
            (7, StereoDescriptor::LowerR),
            (9, StereoDescriptor::S),
            (11, StereoDescriptor::LowerR),
            (13, StereoDescriptor::R)
        ]
    );
}

#[test]
fn cip_matches_rdkit_for_enamine_spiro_fused_pseudoasymmetry() {
    let molecule = read_smiles("O=C(NS(=O)(=O)C=1C=NN(C1)C=2C=CC=CC2F)[C@@]34CCC[C@H]4CCC3")
        .expect("Enamine spiro-fused pseudoasymmetric scaffold parses");
    let mut perception =
        perceive(&molecule).expect("Enamine spiro-fused pseudoasymmetric scaffold perceives");

    assign_cip(&molecule, &mut perception);

    let descriptors = tetrahedral_descriptor_map(&molecule, &perception);
    assert_eq!(
        descriptors,
        vec![
            (18, StereoDescriptor::LowerR),
            (22, StereoDescriptor::LowerR)
        ]
    );
}

#[test]
fn cip_matches_rdkit_for_enamine_absolute_center_in_coupled_bicycle() {
    let molecule = read_smiles("CN1N=CN=C1C=2C=CC(=CC2)C(=O)N3[C@H](C(=O)O)[C@@H]4CC[C@H]3CC4")
        .expect("Enamine coupled bicyclic scaffold parses");
    let mut perception = perceive(&molecule).expect("Enamine coupled bicyclic scaffold perceives");

    assign_cip(&molecule, &mut perception);

    // RDKit also labels the bridgeheads 19 R and 22 R. The center fixes
    // them, so they are no stereocenters and interpretation drops their marks.
    let descriptors = tetrahedral_descriptor_map(&molecule, &perception);
    assert_eq!(descriptors, vec![(15, StereoDescriptor::S)]);
}

#[test]
fn cip_applies_recursive_rule1a_before_isotope_priority() {
    let mut mol = crate::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let bromine = mol
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    let mut carbon_13 = carbon();
    carbon_13.isotope = NonZeroU16::new(13);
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
fn cip_matches_rdkit_for_pubchem_73056_recursive_rule_ordering() {
    let molecule =
        read_smiles("CC1=C(C(=O)O[C@@H](C1)[C@@H](C)[C@H]2CC[C@@H]3[C@@]2(CC[C@H]4[C@H]3C[C@@H]5[C@]6([C@@]4(C(=O)C=C[C@@H]6OC(=O)C)C)O5)C)COC(=O)C")
            .expect("CID 73056 parses");
    let mut perception = perceive(&molecule).expect("CID 73056 perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        assigned_descriptors(&report),
        vec![
            StereoDescriptor::S,
            StereoDescriptor::S,
            StereoDescriptor::R,
            StereoDescriptor::S,
            StereoDescriptor::S,
            StereoDescriptor::S,
            StereoDescriptor::S,
            StereoDescriptor::R,
            StereoDescriptor::S,
            StereoDescriptor::R,
            StereoDescriptor::S,
        ]
    );
}

#[test]
fn cip_matches_rdkit_for_pubchem_134556_recursive_rule_ordering() {
    let molecule = read_smiles("CC1=CN(C(=O)NC1=O)[C@H]2C[C@@H]([C@H](O2)[14CH2]O)O")
        .expect("CID 134556 parses");
    let mut perception = perceive(&molecule).expect("CID 134556 perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        assigned_descriptors(&report),
        vec![
            StereoDescriptor::R,
            StereoDescriptor::S,
            StereoDescriptor::R,
        ]
    );
}

#[test]
fn cip_matches_rdkit_for_pubchem_246236_phosphorus_centers() {
    let molecule = read_smiles("C1COCCN1[P@]2(=NP(=N[P@@](=NP(=N2)(Cl)Cl)(N3CCOCC3)Cl)(Cl)Cl)Cl")
        .expect("CID 246236 parses");
    let mut perception = perceive(&molecule).expect("CID 246236 perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        assigned_descriptors(&report),
        vec![StereoDescriptor::R, StereoDescriptor::S]
    );
}

#[test]
fn cip_matches_rdkit_for_pubchem_359164_sulfur_lone_pair() {
    let molecule =
        read_smiles("C1=CC=C(C=C1)N=NC2=CC3=C(C=C2)S[S@@](=O)N3").expect("CID 359164 parses");
    let mut perception = perceive(&molecule).expect("CID 359164 perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(assigned_descriptors(&report), vec![StereoDescriptor::R]);
}

#[test]
fn cip_matches_rdkit_for_pubchem_444295_with_spectators_interpreted_separately() {
    let molecule =
        read_smiles_component("C1=NC(=C2C(=N1)N(C=N2)[C@H]3[C@@H]([C@@H]([C@H](O3)COP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)O)O)O)N.[NH2-].[NH2-].[NH2-].[NH2-].[NH2-].[OH3+].[OH3+].O.[Ac].[Ac].[Ac].[Ac].[Ac].[Ac].[Ac].[Ac].[Ac].[Ac]", 0)
            .expect("CID 444295 parses");
    let mut perception = perceive(&molecule).expect("CID 444295 perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        assigned_descriptors(&report),
        vec![
            StereoDescriptor::R,
            StereoDescriptor::R,
            StereoDescriptor::S,
            StereoDescriptor::R,
        ]
    );
}

#[test]
fn cip_matches_rdkit_for_pubchem_446291_with_unsupported_spectator_interpreted_separately() {
    let molecule =
        read_smiles_component("CCCCCCCCCCCCC(=O)CSCCNC(=O)CCNC(=O)[C@H](C(C)(C)COP(=O)(O)OP(=O)(O)OC[C@@H]1[C@H]([C@H]([C@@H](O1)N2C=NC3=C(N=CN=C32)N)O)OP(=O)(O)O)O.[Cf]", 0)
            .expect("CID 446291 parses");
    let mut perception = perceive(&molecule).expect("CID 446291 perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        assigned_descriptors(&report),
        vec![
            StereoDescriptor::S,
            StereoDescriptor::R,
            StereoDescriptor::S,
            StereoDescriptor::R,
            StereoDescriptor::R,
        ]
    );
}

#[test]
fn cip_skips_endocyclic_hetero_double_bond_stereo() {
    let molecule =
        read_smiles("C/C/1=C/2\\[C@@]([C@@H](/C(=C/C3=N/C(=C(\\C4=N[C@H]([C@@H]([C@@]4(C)CCC(=O)O)CC(=O)O)[C@]5([C@@]([C@@H](C1=N5)CCC(=O)O)(C)CC(=O)O)C)/C)/[C@@H](C3(C)C)CCC(=O)O)/N2)CCC(=O)O)(C)CC(=O)O")
            .expect("CID 446180 parses");
    let mut perception = perceive(&molecule).expect("CID 446180 perceives");

    assign_cip(&molecule, &mut perception);

    let bond_descriptors = double_bond_descriptor_map(&molecule, &perception);
    assert_eq!(
        bond_descriptors,
        vec![
            (1, 2, StereoDescriptor::Z),
            (5, 6, StereoDescriptor::Z),
            (9, 10, StereoDescriptor::Z),
        ]
    );
}

#[test]
fn cip_skips_equivalent_ligands_as_nonstereogenic() {
    let mut mol = crate::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let fluorine = mol
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    let chlorine = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let methyl_a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let methyl_b = mol.add_atom(carbon()).expect("atom identifier capacity");
    for carrier in [fluorine, chlorine, methyl_a, methyl_b] {
        mol.add_bond(center, carrier, BondOrder::Single)
            .expect("carrier bond");
    }
    let stereo = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: [
                    StereoCarrier::Atom(fluorine),
                    StereoCarrier::Atom(chlorine),
                    StereoCarrier::Atom(methyl_a),
                    StereoCarrier::Atom(methyl_b),
                ],
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("stereo element");

    let mol = mol.into_unchecked();
    let mut perception = perceive_hydrogens(&mol);
    assert_cip_not_stereogenic(&mol, &mut perception, stereo);
}

#[test]
fn cip_skips_large_complete_equivalent_ligands_as_nonstereogenic() {
    let chain_length = CipAssignmentOptions::default().max_depth / 2 + 2;
    let mut mol = crate::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let fluorine = mol
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    let chlorine = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let chain_a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let chain_b = mol.add_atom(carbon()).expect("atom identifier capacity");
    for carrier in [fluorine, chlorine, chain_a, chain_b] {
        mol.add_bond(center, carrier, BondOrder::Single)
            .expect("carrier bond");
    }
    for chain in [chain_a, chain_b] {
        let mut previous = chain;
        for _ in 1..chain_length {
            let next = mol.add_atom(carbon()).expect("atom identifier capacity");
            mol.add_bond(previous, next, BondOrder::Single)
                .expect("chain bond");
            previous = next;
        }
    }
    assert!(mol.atom_count() > CipAssignmentOptions::default().max_depth);

    let stereo = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: [
                    StereoCarrier::Atom(fluorine),
                    StereoCarrier::Atom(chlorine),
                    StereoCarrier::Atom(chain_a),
                    StereoCarrier::Atom(chain_b),
                ],
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("stereo element");

    let mol = mol.into_unchecked();
    let mut perception = perceive_hydrogens(&mol);
    assert_cip_not_stereogenic(&mol, &mut perception, stereo);
}

#[test]
fn cip_skips_large_complete_equivalent_double_bond_endpoint_as_nonstereogenic() {
    let chain_length = CipAssignmentOptions::default().max_depth / 2 + 2;
    let mut mol = crate::topology::TopologyEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let double_bond = mol
        .add_bond(left, right, BondOrder::Double)
        .expect("double bond");
    let fluorine = mol
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    let chlorine = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let chain_a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let chain_b = mol.add_atom(carbon()).expect("atom identifier capacity");
    for carrier in [fluorine, chlorine] {
        mol.add_bond(left, carrier, BondOrder::Single)
            .expect("left carrier bond");
    }
    for carrier in [chain_a, chain_b] {
        mol.add_bond(right, carrier, BondOrder::Single)
            .expect("right carrier bond");
    }
    for chain in [chain_a, chain_b] {
        add_carbon_chain(&mut mol, chain, chain_length);
    }
    assert!(mol.atom_count() > CipAssignmentOptions::default().max_depth);

    let stereo = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond: double_bond,
                left,
                right,
                left_carrier: StereoCarrier::Atom(fluorine),
                right_carrier: StereoCarrier::Atom(chain_a),
                orientation: Some(DoubleBondOrientation::Together),
            },
        )))
        .expect("double-bond stereo element");

    let mol = mol.into_unchecked();
    let mut perception = perceive_hydrogens(&mol);
    assert_cip_not_stereogenic(&mol, &mut perception, stereo);
}

#[test]
fn cip_skips_large_complete_equivalent_axis_endpoint_as_nonstereogenic() {
    let chain_length = CipAssignmentOptions::default().max_depth / 2 + 2;
    let mut mol = crate::topology::TopologyEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let axis = mol.add_bond(left, right, BondOrder::Single).expect("axis");
    let iodine = mol
        .add_atom(element_atom("I"))
        .expect("atom identifier capacity");
    let bromine = mol
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    let chain_a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let chain_b = mol.add_atom(carbon()).expect("atom identifier capacity");
    for carrier in [iodine, bromine] {
        mol.add_bond(left, carrier, BondOrder::Single)
            .expect("left carrier bond");
    }
    for carrier in [chain_a, chain_b] {
        mol.add_bond(right, carrier, BondOrder::Single)
            .expect("right carrier bond");
    }
    for chain in [chain_a, chain_b] {
        add_carbon_chain(&mut mol, chain, chain_length);
    }
    assert!(mol.atom_count() > CipAssignmentOptions::default().max_depth);

    let stereo = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Axis(AxisStereo {
            axis,
            carriers: [StereoCarrier::Atom(iodine), StereoCarrier::Atom(chain_a)],
            orientation: Some(AxisOrientation::CounterClockwise),
        })))
        .expect("axis stereo element");

    let mol = mol.into_unchecked();
    let mut perception = perceive_hydrogens(&mol);
    assert_cip_not_stereogenic(&mol, &mut perception, stereo);
}

fn add_carbon_chain(mol: &mut TopologyEditor, start: AtomIndex, length: usize) {
    let mut previous = start;
    for _ in 1..length {
        let next = mol.add_atom(carbon()).expect("atom identifier capacity");
        mol.add_bond_unpruned(previous, next, BondOrder::Single)
            .expect("chain bond");
        previous = next;
    }
}

#[test]
fn cip_skips_equivalent_ring_ligands_as_nonstereogenic() {
    let mut mol = crate::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let nitrogen = mol
        .add_atom(element_atom("N"))
        .expect("atom identifier capacity");
    let hydrogen = mol
        .add_atom(element_atom("H"))
        .expect("atom identifier capacity");
    let ring_a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let ring_b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let ring_c = mol.add_atom(carbon()).expect("atom identifier capacity");
    let ring_d = mol.add_atom(carbon()).expect("atom identifier capacity");

    for carrier in [nitrogen, hydrogen, ring_a, ring_b] {
        mol.add_bond(center, carrier, BondOrder::Single)
            .expect("carrier bond");
    }
    mol.add_bond(ring_a, ring_c, BondOrder::Single)
        .expect("ring bond");
    mol.add_bond(ring_c, ring_d, BondOrder::Single)
        .expect("ring bond");
    mol.add_bond(ring_d, ring_b, BondOrder::Single)
        .expect("ring bond");

    let stereo = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: [
                    StereoCarrier::Atom(hydrogen),
                    StereoCarrier::Atom(nitrogen),
                    StereoCarrier::Atom(ring_a),
                    StereoCarrier::Atom(ring_b),
                ],
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("stereo element");

    let mol = mol.into_unchecked();
    let mut perception = perceive_hydrogens(&mol);
    assert_cip_not_stereogenic(&mol, &mut perception, stereo);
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
                stereo_api::cip::assign_cip_descriptors(
                    &molecule,
                    &mut perception,
                    Default::default()
                ),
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

    let error = stereo_api::cip::assign_cip_descriptors(
        &molecule,
        &mut perception,
        CipAssignmentOptions {
            max_nodes: 1,
            ..CipAssignmentOptions::default()
        },
    )
    .expect_err("the constrained reassignment should fail");

    assert!(matches!(
        cip_failures(&error),
        [CipAssignmentFailure::LimitExceeded { element, limit }]
            if *element == StereoElementId::new(0)
                && limit.resource() == crate::diagnostics::Resource::DigraphNodes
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
    stereo_api::cip::assign_cip_descriptors(
        &molecule,
        &mut perception,
        CipAssignmentOptions {
            max_nodes: 1,
            ..CipAssignmentOptions::default()
        },
    )
    .expect_err("the constrained reassignment should still fail");
    assert_eq!(perception, present_empty);
}

#[test]
fn failed_mixed_cip_attempt_publishes_no_partial_assignments() {
    const FIXTURE: &str = "F[C@](Cl)(Br)C[C@@H](N)C(=O)O";
    let options = CipAssignmentOptions {
        max_nodes: 1,
        ..CipAssignmentOptions::default()
    };

    let mut first_only = read_smiles(FIXTURE).expect("fixture parses");
    crate::test_fixtures::edit(&mut first_only, |editor| {
        editor
            .remove_stereo_element(StereoElementId::new(1))
            .expect("second stereo element exists");
    });
    let mut first_only_perception = perceive(&first_only).expect("fixture perceives");
    let report =
        stereo_api::cip::assign_cip_descriptors(&first_only, &mut first_only_perception, options)
            .expect("the first center is assignable within the resource limit");
    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::R,
        }]
    );

    let molecule = read_smiles(FIXTURE).expect("fixture parses");
    let mut perception = perceive(&molecule).expect("fixture perceives");
    let error = stereo_api::cip::assign_cip_descriptors(&molecule, &mut perception, options)
        .expect_err("the later center should exceed the resource limit");
    assert!(matches!(
        cip_failures(&error),
        [CipAssignmentFailure::LimitExceeded { element, limit }]
            if *element == StereoElementId::new(1)
                && limit.resource() == crate::diagnostics::Resource::DigraphNodes
                && limit.limit() == 1
    ));
    assert!(installed_cip_descriptors(&perception).is_empty());
    assert!(perception.cip().is_none());
    assert!(molecule.stereo_elements().all(|(element_id, _)| perception
        .cip()
        .and_then(|cip| cip.cip_descriptor(element_id))
        .is_none()));
}

#[test]
fn failed_cip_validation_preserves_previous_stereo_section() {
    let mut mol = crate::topology::TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let adjacent = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let nonadjacent = mol.add_atom(carbon()).expect("atom identifier capacity");
    mol.add_bond(center, adjacent, BondOrder::Single)
        .expect("center bond");
    mol.add_bond(adjacent, nonadjacent, BondOrder::Single)
        .expect("connecting bond");
    let element = StereoElementId::new(0);
    mol.graph_mut().push_stereo_element(StereoElement {
        kind: StereoElementKind::Tetrahedral(TetrahedralStereo {
            center,
            carriers: [StereoCarrier::Atom(adjacent); 4],
            orientation: None,
        }),
        group: None,
    });
    // Inject nonadjacency through internal storage to test defensive CIP
    // validation; checked editing now rejects this malformed reference.
    let stored = mol
        .graph_mut()
        .stereo_element_mut(element)
        .expect("stored stereo element");
    let StereoElementKind::Tetrahedral(stereo) = &mut stored.kind else {
        unreachable!("test element is tetrahedral");
    };
    stereo.carriers[2] = StereoCarrier::Atom(nonadjacent);
    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    perception.install_cip_descriptor(element, StereoDescriptor::R);
    let before = installed_cip_descriptors(&perception);

    let error = stereo_api::cip::assign_cip_descriptors(&mol, &mut perception, Default::default())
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
    stereo_api::cip::assign_cip_descriptors(&mol, &mut perception, Default::default())
        .expect_err("invalid stored stereo should still reject CIP assignment");
    assert_eq!(perception, present_empty);
    assert!(perception.cip().is_some());
}

#[test]
fn successful_cip_reassignment_replaces_the_complete_descriptor_set() {
    let mut mol = crate::topology::TopologyEditor::new();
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

#[test]
fn cip_rule6_descriptor_case_is_invariant_to_equivalent_smiles_neighbor_order() {
    // Published Hanson validation suite VS294-298 specifies absolute R/S.
    // These reordered encodings preserve the complete chiral graph. RDKit
    // 2026.03.5 changes only the central label's case for some encodings;
    // retain the published descriptors rather than that traversal dependence.
    use StereoDescriptor::{R, S};
    for (smiles, expected) in [
        (
            "O[C@H]1O[C@@]2(O[C@H]1O)O[C@H]([C@H](O2)O)O",
            vec![(1, S), (3, R), (5, R), (8, R), (9, S)],
        ),
        (
            "[C@]12(O[C@@H]([C@H](O)O1)O)O[C@H]([C@H](O2)O)O",
            vec![(0, R), (2, S), (3, R), (8, R), (9, S)],
        ),
        (
            "O[C@H]1O[C@@]2(O[C@H]1O)O[C@@H]([C@@H](O2)O)O",
            vec![(1, S), (3, S), (5, R), (8, S), (9, R)],
        ),
        (
            "O1[C@H]([C@H](O[C@]21O[C@H]([C@H](O2)O)O)O)O",
            vec![(1, R), (2, S), (4, S), (6, R), (7, S)],
        ),
        (
            "[C@@H]1(O)[C@@H](O[C@@]2(O[C@H](O)[C@H](O)O2)O1)O",
            vec![(0, S), (2, R), (4, S), (6, S), (8, R)],
        ),
        (
            "C1[C@@]2(OCCC1)CC[C@]3(CC2)CC[C@@]4(CC3)OCCCC4",
            vec![(1, S), (8, S), (13, S)],
        ),
        (
            "C1[C@]2(CCCCO2)CC[C@@]2(CC[C@]3(CC2)OCCCC3)C1",
            vec![(1, S), (9, S), (12, S)],
        ),
        (
            "C1[C@@]2(CC[C@]3(C1)OCCC3)CC[C@@]4(CC2)CCCO4",
            vec![(1, R), (4, S), (12, S)],
        ),
        (
            "C1[C@]2(CC[C@]3(CC[C@@]4(CC3)CCCO4)C1)OCCC2",
            vec![(1, S), (4, R), (7, S)],
        ),
        (
            "[C@]12(CC[C@]3(OCCC3)CC1)CC[C@]1(CC2)OCCC1",
            vec![(0, R), (3, S), (12, S)],
        ),
        (
            "Cl[C@H]1C[C@]2(C1)C[C@H](C2)Cl",
            vec![(1, R), (3, S), (6, R)],
        ),
        (
            "C1[C@@]2(C[C@H](Cl)C2)C[C@@H]1Cl",
            vec![(1, S), (3, R), (7, R)],
        ),
        (
            "Cl[C@H]1C[C@@]2(C[C@@H](Cl)C2)C1",
            vec![(1, R), (3, S), (5, R)],
        ),
    ] {
        let molecule = read_smiles(smiles).expect("validation molecule parses");
        let mut perception = perceive(&molecule).expect("validation molecule perceives");
        assign_cip(&molecule, &mut perception);
        assert_eq!(
            tetrahedral_descriptor_map(&molecule, &perception),
            expected,
            "{smiles}"
        );
    }
}

#[test]
fn cip_assigns_mutually_dependent_double_bond_auxiliary_descriptors() {
    // Hanson validation suite VS188: each alkene differentiates the two
    // otherwise equivalent ring paths used to label the other alkene.
    for (smiles, expected) in [
        (
            r"C\C=C/1\C/C(/C1)=C\C",
            vec![(1, 2, StereoDescriptor::E), (4, 6, StereoDescriptor::E)],
        ),
        (
            r"C/C=C1\C/C(=C/C)C1",
            vec![(1, 2, StereoDescriptor::E), (4, 5, StereoDescriptor::E)],
        ),
    ] {
        let molecule = read_smiles(smiles).expect("VS188 parses");
        let mut perception = perceive(&molecule).expect("VS188 perceives");
        assign_cip(&molecule, &mut perception);
        assert_eq!(
            double_bond_descriptor_map(&molecule, &perception),
            expected,
            "{smiles}"
        );
    }
}

#[test]
fn cip_uses_locally_rooted_alkene_auxiliary_labels_at_tetrahedral_centers() {
    // Hanson validation suite VS191, VS214 and VS246 exercise ordinary,
    // pseudoasymmetric and sequence-cis/trans auxiliary labels respectively.
    for (smiles, atoms, bonds) in [
        (
            r"C/C=C\C/C(=C\[C@H](C=C(C/C=C\C)C/C=C\C)O)/C/C=C/C",
            vec![(6, StereoDescriptor::S)],
            vec![
                (1, 2, StereoDescriptor::Z),
                (4, 5, StereoDescriptor::Z),
                (10, 11, StereoDescriptor::Z),
                (14, 15, StereoDescriptor::Z),
                (19, 20, StereoDescriptor::E),
            ],
        ),
        (
            r"CC[C@@H]1CC/C(/CC1)=C\2/CC[C@H](CC2)CC",
            vec![
                (2, StereoDescriptor::LowerS),
                (11, StereoDescriptor::LowerS),
            ],
            vec![(5, 8, StereoDescriptor::E)],
        ),
        (
            r"C/C=C/1\CC[C@H](C)CC1",
            vec![(5, StereoDescriptor::R)],
            vec![(1, 2, StereoDescriptor::SeqCis)],
        ),
    ] {
        let molecule = read_smiles(smiles).expect("validation molecule parses");
        let mut perception = perceive(&molecule).expect("validation molecule perceives");
        assign_cip(&molecule, &mut perception);
        assert_eq!(
            tetrahedral_descriptor_map(&molecule, &perception),
            atoms,
            "{smiles}"
        );
        assert_eq!(
            double_bond_descriptor_map(&molecule, &perception),
            bonds,
            "{smiles}"
        );
    }
}

#[test]
fn cip_progressive_expansion_labels_large_pubchem_cage_with_default_limits() {
    // External PubChem100k pack_038.smi:223. Eager complete expansion exhausted
    // 100,000 nodes even though Rule 1a resolves every center near its root.
    let molecule = read_smiles("C[C@H]1[C@H]2CC=C3C2(COC14[C@@H](CC(O4)(C)C)O)C(=O)C[C@H]5[C@H]3CC[C@@H]6[C@@]5(CC7=NC8=C(C[C@]9([C@H](C8)CC[C@@H]1[C@@H]9C[C@H]([C@]2(C1=C[C@H]1[C@@]2([C@@H](C2(O1)[C@@H](C[C@@](O2)(C)CO)O)C)O)C)O)C)N=C7C6)C").expect("PubChem cage parses");
    let mut perception = perceive(&molecule).expect("PubChem cage perceives");
    assign_cip(&molecule, &mut perception);
    assert_eq!(
        tetrahedral_descriptor_map(&molecule, &perception),
        vec![
            (1, StereoDescriptor::S),
            (2, StereoDescriptor::R),
            (10, StereoDescriptor::R),
            (20, StereoDescriptor::S),
            (21, StereoDescriptor::R),
            (24, StereoDescriptor::S),
            (25, StereoDescriptor::S),
            (32, StereoDescriptor::S),
            (33, StereoDescriptor::S),
            (37, StereoDescriptor::R),
            (38, StereoDescriptor::S),
            (40, StereoDescriptor::R),
            (41, StereoDescriptor::R),
            (44, StereoDescriptor::S),
            (45, StereoDescriptor::S),
            (46, StereoDescriptor::S),
            (49, StereoDescriptor::R),
            (51, StereoDescriptor::S),
        ]
    );
}

fn tetrahedral_descriptor_map(
    mol: &Topology,
    perception: &Perception,
) -> Vec<(u32, StereoDescriptor)> {
    mol.stereo_elements()
        .filter_map(|(element_id, element)| match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => perception
                .cip()
                .and_then(|cip| cip.cip_descriptor(element_id))
                .map(|descriptor| (stereo.center.raw(), descriptor)),
            StereoElementKind::DoubleBond(_)
            | StereoElementKind::Allene(_)
            | StereoElementKind::Axis(_) => None,
        })
        .collect()
}

fn double_bond_descriptor_map(
    mol: &Topology,
    perception: &Perception,
) -> Vec<(u32, u32, StereoDescriptor)> {
    mol.stereo_elements()
        .filter_map(|(element_id, element)| match &element.kind {
            StereoElementKind::DoubleBond(stereo) => perception
                .cip()
                .and_then(|cip| cip.cip_descriptor(element_id))
                .map(|descriptor| (stereo.left.raw(), stereo.right.raw(), descriptor)),
            StereoElementKind::Tetrahedral(_)
            | StereoElementKind::Allene(_)
            | StereoElementKind::Axis(_) => None,
        })
        .collect()
}

/// The per-element failures a CIP assignment error reports, or none.
fn cip_failures(error: &crate::diagnostics::ChemistryError) -> &[CipAssignmentFailure] {
    match error.kind() {
        crate::diagnostics::ChemistryErrorKind::CipAssignment(failures) => failures,
        _ => &[],
    }
}
