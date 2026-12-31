//! Stereo read from SMILES direction marks, Molfile wedges, 3D tetrahedra,
//! atropisomeric axes and V3000 stereo groups.

use crate::math::Point3;
use crate::stereo::cleanup::AtomPositionSource;
use crate::structure::Structure;
use crate::test_fixtures::{
    carbon, element_atom, implicit_h_wedge_geometry_molblock, perceive,
    rdkit_bms986142_atrop5_molblock, rdkit_macrocycle8_ortho_hash_molblock,
    rdkit_macrocycle8_ortho_wedge_molblock, rdkit_rp6306_atrop3_molblock,
    rdkit_rp6306_atrop_molblock, rdkit_zm374979_atrop1_molblock, rdkit_zm374979_atrop2_molblock,
    read_molfile, read_molfile_with_report, read_sdf_molecules, read_smiles, test_positions,
    test_structure, tetrahedral_marked_graph, CanonicalizeFixture,
};
use crate::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use crate::{
    molecule::{BondOrder, ImplicitHydrogens},
    stereo::{
        AxisOrientation, StereoCarrier, StereoDescriptor, StereoElement, StereoElementKind,
        TetrahedralOrientation, TetrahedralStereo,
    },
};
use crate::{molfile, stereo as stereo_api};
use crate::{
    normalization::canonicalize_molecule_for_publication,
    stereo::marks::{BondMark, BondMarkKind, MarkIssue, MarkWarning},
};

#[test]
fn equivalent_smiles_direction_tokens_publish_equivalent_canonical_stereo() {
    for (first, second) in [("C/C=C/C", r"C\C=C\C"), (r"C/C=C\C", r"C\C=C/C")] {
        let first = read_smiles(first).expect("first directional spelling should interpret");
        let second = read_smiles(second).expect("second directional spelling should interpret");
        let first = first
            .stereo_elements()
            .map(|(_, element)| element.clone())
            .collect::<Vec<_>>();
        let second = second
            .stereo_elements()
            .map(|(_, element)| element.clone())
            .collect::<Vec<_>>();

        assert_eq!(first, second);
        assert_eq!(first.len(), 1);
    }
}

#[test]
fn alternate_directional_source_carriers_publish_identical_double_bond_stereo() {
    let source_graph = || {
        let mut molecule = crate::topology::TopologyEditor::new();
        let left = molecule
            .add_atom(carbon())
            .expect("atom identifier capacity");
        let right = molecule
            .add_atom(carbon())
            .expect("atom identifier capacity");
        let left_reference = molecule
            .add_atom(element_atom("F"))
            .expect("atom identifier capacity");
        let left_alternative = molecule
            .add_atom(element_atom("Cl"))
            .expect("atom identifier capacity");
        let right_reference = molecule
            .add_atom(element_atom("Br"))
            .expect("atom identifier capacity");
        let right_alternative = molecule
            .add_atom(element_atom("I"))
            .expect("atom identifier capacity");
        molecule
            .add_bond(left, right, BondOrder::Double)
            .expect("double bond");
        let left_reference_bond = molecule
            .add_bond(left, left_reference, BondOrder::Single)
            .expect("left reference bond");
        let left_alternative_bond = molecule
            .add_bond(left, left_alternative, BondOrder::Single)
            .expect("left alternative bond");
        let right_reference_bond = molecule
            .add_bond(right, right_reference, BondOrder::Single)
            .expect("right reference bond");
        let right_alternative_bond = molecule
            .add_bond(right, right_alternative, BondOrder::Single)
            .expect("right alternative bond");
        (
            molecule,
            left,
            right,
            left_reference_bond,
            left_alternative_bond,
            right_reference_bond,
            right_alternative_bond,
        )
    };

    let canonicalize = |mut molecule: TopologyEditor, marks: &[BondMark]| {
        let report = canonicalize_molecule_for_publication(&mut molecule, None, marks)
            .expect("paired directional source marks should canonicalize");
        assert_eq!(report.created_stereo_elements.len(), 1);
        molecule
            .stereo_element(report.created_stereo_elements[0])
            .expect("created double-bond element")
            .clone()
    };

    let (molecule, left, right, left_reference, _, right_reference, _) = source_graph();
    let expected = canonicalize(
        molecule,
        &[
            BondMark {
                bond: left_reference,
                from: left,
                kind: BondMarkKind::DirectionalUp,
            },
            BondMark {
                bond: right_reference,
                from: right,
                kind: BondMarkKind::DirectionalUp,
            },
        ],
    );

    let (molecule, left, right, _, left_alternative, right_reference, _) = source_graph();
    let alternate_left = canonicalize(
        molecule,
        &[
            BondMark {
                bond: left_alternative,
                from: left,
                kind: BondMarkKind::DirectionalUp,
            },
            BondMark {
                bond: right_reference,
                from: right,
                kind: BondMarkKind::DirectionalDown,
            },
        ],
    );

    let (molecule, left, right, _, left_alternative, _, right_alternative) = source_graph();
    let both_alternatives = canonicalize(
        molecule,
        &[
            BondMark {
                bond: left_alternative,
                from: left,
                kind: BondMarkKind::DirectionalUp,
            },
            BondMark {
                bond: right_alternative,
                from: right,
                kind: BondMarkKind::DirectionalUp,
            },
        ],
    );

    assert_eq!(alternate_left, expected);
    assert_eq!(both_alternatives, expected);
}

#[test]
fn smiles_ring_direction_preserves_the_textual_origin_endpoint() {
    let marked_when_opened =
        read_smiles(r"F/C=C/1CC(C)CCC1").expect("opening ring direction should interpret");
    let marked_when_closed =
        read_smiles(r"F/C=C1CC(C)CCC\1").expect("closing ring direction should interpret");
    let opened_stereo = marked_when_opened
        .stereo_elements()
        .map(|(_, element)| element.clone())
        .collect::<Vec<_>>();
    let closed_stereo = marked_when_closed
        .stereo_elements()
        .map(|(_, element)| element.clone())
        .collect::<Vec<_>>();

    assert_eq!(opened_stereo.len(), 1);
    assert_eq!(closed_stereo, opened_stereo);
}

#[test]
fn interpretation_assembles_molfile_wedge_into_tetrahedral_element() {
    let input = "\
wedge
kekule

  5  4  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0
    1.0000    0.0000    0.0000 F   0  0  0  0  0  0
   -1.0000    0.0000    0.0000 Cl  0  0  0  0  0  0
    0.0000    1.0000    0.0000 Br  0  0  0  0  0  0
    0.0000   -1.0000    0.0000 I   0  0  0  0  0  0
  1  2  1  1  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
  1  5  1  0  0  0  0
M  END
";
    let (molecule, report) =
        read_molfile_with_report(input).expect("wedge molfile should interpret");
    assert_eq!(report.created_stereo_elements.len(), 1);
    let element = molecule
        .stereo_element(report.created_stereo_elements[0])
        .expect("created stereo element");
    assert!(element.is_specified());
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            assert_eq!(stereo.center, AtomIndex::new(0));
            assert_eq!(
                stereo.carriers,
                [
                    StereoCarrier::Atom(AtomIndex::new(1)),
                    StereoCarrier::Atom(AtomIndex::new(2)),
                    StereoCarrier::Atom(AtomIndex::new(3)),
                    StereoCarrier::Atom(AtomIndex::new(4)),
                ]
            );
            assert_eq!(
                stereo.orientation,
                Some(TetrahedralOrientation::CounterClockwise)
            );
        }
        other => panic!("expected tetrahedral stereo, found {other:?}"),
    }
}

#[test]
fn canonical_tetrahedral_stereo_is_identical_across_smiles_molfile_and_manual_sources() {
    let smiles = read_smiles("F[C@](Cl)(Br)I").expect("tetrahedral SMILES should interpret");
    let expected = smiles
        .stereo_elements()
        .next()
        .expect("SMILES should create canonical tetrahedral stereo")
        .1
        .clone();

    let structure = tetrahedral_drawing(&smiles);
    for written in [
        molfile::write(
            &structure,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            },
        )
        .expect("canonical stereo should project to V2000")
        .0,
        molfile::write(
            &structure,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            },
        )
        .expect("canonical stereo should project to V3000")
        .0,
    ] {
        let interpreted = read_molfile(&written).expect("projected Molfile should interpret");
        let actual = interpreted
            .stereo_elements()
            .next()
            .expect("Molfile should recreate canonical tetrahedral stereo")
            .1;
        assert_eq!(actual, &expected);
    }

    let mut manual = crate::topology::TopologyEditor::new();
    let fluorine = manual
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    let center = manual.add_atom(carbon()).expect("atom identifier capacity");
    let chlorine = manual
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let bromine = manual
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    let iodine = manual
        .add_atom(element_atom("I"))
        .expect("atom identifier capacity");
    for carrier in [fluorine, chlorine, bromine, iodine] {
        manual
            .add_bond(center, carrier, BondOrder::Single)
            .expect("tetrahedral carrier bond");
    }
    let manual_id = manual
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: [
                    StereoCarrier::Atom(fluorine),
                    StereoCarrier::Atom(chlorine),
                    StereoCarrier::Atom(bromine),
                    StereoCarrier::Atom(iodine),
                ],
                orientation: Some(TetrahedralOrientation::Clockwise),
            },
        )))
        .expect("manual canonical stereo element");
    assert_eq!(manual.stereo_element(manual_id).unwrap(), &expected);
}

#[test]
fn interpretation_uses_source_declared_h_for_molfile_wedge_geometry() {
    let (molecule, report) = read_molfile_with_report(implicit_h_wedge_geometry_molblock())
        .expect("implicit-H wedge molfile should interpret");
    assert_eq!(report.created_stereo_elements.len(), 1);
    let element = molecule
        .stereo_element(report.created_stereo_elements[0])
        .expect("created stereo element");
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            assert_eq!(stereo.center, AtomIndex::new(0));
            assert_eq!(
                stereo.carriers,
                [
                    StereoCarrier::Atom(AtomIndex::new(1)),
                    StereoCarrier::Atom(AtomIndex::new(2)),
                    StereoCarrier::Atom(AtomIndex::new(3)),
                    StereoCarrier::ImplicitHydrogen,
                ]
            );
            assert_eq!(
                stereo.orientation,
                Some(TetrahedralOrientation::CounterClockwise)
            );
        }
        other => panic!("expected tetrahedral stereo, found {other:?}"),
    }
}

#[test]
fn normalization_assembles_wedge_either_as_explicit_unknown() {
    let (mut mol, center, carriers, marked_bond) = tetrahedral_marked_graph();
    let source_stereo = [BondMark {
        bond: marked_bond,
        from: center,
        kind: BondMarkKind::WedgeEither,
    }];

    let report = canonicalize_molecule_for_publication(&mut mol, None, &source_stereo)
        .expect("wedge/either should assemble as unknown stereo");
    assert_eq!(report.created_stereo_elements.len(), 1);
    let element = mol
        .stereo_element(report.created_stereo_elements[0])
        .expect("created stereo element");
    assert!(element.is_explicitly_unknown());
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            assert_eq!(stereo.center, center);
            assert_eq!(stereo.carriers[0], StereoCarrier::Atom(carriers[0]));
            assert_eq!(stereo.orientation, None);
        }
        other => panic!("expected tetrahedral stereo, found {other:?}"),
    }
}

#[test]
fn alternate_tetrahedral_wedge_carriers_publish_identical_canonical_stereo() {
    struct Drawing([Point3; 5]);
    impl AtomPositionSource for Drawing {
        fn position_value(&self, atom: AtomIndex) -> Option<Point3> {
            self.0.get(atom.index()).copied()
        }
    }
    let canonicalize = |kind, bond| {
        let (mut molecule, center, _, _) = tetrahedral_marked_graph();
        let points = Drawing([
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, -1.0, 0.0),
        ]);
        let report = canonicalize_molecule_for_publication(
            &mut molecule,
            Some(&points),
            &[BondMark {
                bond,
                from: center,
                kind,
            }],
        )
        .expect("tetrahedral source wedge should canonicalize");
        assert_eq!(report.created_stereo_elements.len(), 1);
        molecule
            .stereo_element(report.created_stereo_elements[0])
            .expect("created tetrahedral element")
            .clone()
    };

    let wedge_on_first = canonicalize(BondMarkKind::WedgeUp, BondIndex::new(0));
    // In this cross-shaped drawing, opposite bonds use the same wedge direction
    // to encode the same configuration; carrier-list parity alone is insufficient.
    let wedge_on_second = canonicalize(BondMarkKind::WedgeUp, BondIndex::new(1));
    assert_eq!(wedge_on_second, wedge_on_first);

    let unknown_on_first = canonicalize(BondMarkKind::WedgeEither, BondIndex::new(0));
    let unknown_on_second = canonicalize(BondMarkKind::WedgeEither, BondIndex::new(1));
    assert_eq!(unknown_on_second, unknown_on_first);
    assert!(unknown_on_first.is_explicitly_unknown());
}

#[test]
fn source_stereo_rejects_an_origin_outside_the_marked_bond() {
    let mut molecule = crate::topology::TopologyEditor::new();
    let a = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let b = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let outside = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let bond = molecule
        .add_bond(a, b, BondOrder::Single)
        .expect("marked bond");
    let source_stereo = [BondMark {
        bond,
        from: outside,
        kind: BondMarkKind::WedgeUp,
    }];

    let error = canonicalize_molecule_for_publication(&mut molecule, None, &source_stereo)
        .expect_err("the marked origin must be an endpoint of its bond");

    assert!(matches!(
        error.kind(),
        crate::diagnostics::ChemistryErrorKind::StereoMarks(issues)
            if *issues == vec![MarkIssue::InvalidSourceBondMarkEndpoint {
                bond,
                from: outside,
            }]
    ));
}

#[test]
fn normalization_reports_ambiguous_tetrahedral_wedge_marks() {
    let (mut mol, center, _carriers, first_bond) = tetrahedral_marked_graph();
    let second_bond = BondIndex::new(1);
    let source_stereo = [
        BondMark {
            bond: first_bond,
            from: center,
            kind: BondMarkKind::WedgeUp,
        },
        BondMark {
            bond: second_bond,
            from: center,
            kind: BondMarkKind::WedgeDown,
        },
    ];

    let report = canonicalize_molecule_for_publication(&mut mol, None, &source_stereo)
        .expect("ambiguous wedges should warn without failing");

    assert!(report
        .warnings
        .contains(&MarkWarning::AmbiguousTetrahedralWedgeMarks {
            center,
            mark_count: 2,
        }));
    assert!(report.created_stereo_elements.is_empty());
    assert!(mol.stereo_elements().next().is_none());
}

#[test]
fn a_wedge_without_coordinates_does_not_define_atom_order_parity() {
    for kind in [BondMarkKind::WedgeUp, BondMarkKind::WedgeDown] {
        let (mut molecule, center, _, bond) = tetrahedral_marked_graph();
        let report = canonicalize_molecule_for_publication(
            &mut molecule,
            None,
            &[BondMark {
                bond,
                from: center,
                kind,
            }],
        )
        .unwrap();
        assert!(report.created_stereo_elements.is_empty());
        assert_eq!(
            report.warnings,
            vec![MarkWarning::AmbiguousTetrahedralWedgeMarks {
                center,
                mark_count: 1
            }]
        );
        assert!(molecule.stereo_elements().next().is_none());
    }
}

#[test]
fn invalid_source_stereo_reports_an_issue_without_publishing_a_placeholder_element() {
    let mut marked = crate::topology::TopologyEditor::new();
    let a = marked.add_atom(carbon()).expect("atom identifier capacity");
    let b = marked.add_atom(carbon()).expect("atom identifier capacity");
    let bond = marked.add_bond(a, b, BondOrder::Single).expect("bond");
    let marked_source = [BondMark {
        bond,
        from: a,
        kind: BondMarkKind::WedgeEither,
    }];

    let positions = crate::structure::Positions::zeros(marked.atom_count());
    let coordinate_result = stereo_api::coordinates::infer_coordinate_stereo(
        &marked.snapshot().0,
        &positions,
        Default::default(),
    )
    .expect("coordinate inference is independent of detached source marks");
    assert!(coordinate_result.elements.is_empty());
    let marked_report = canonicalize_molecule_for_publication(&mut marked, None, &marked_source)
        .expect("a stray wedge is dropped");
    assert_eq!(marked_report.warnings, [MarkWarning::StrayWedge { bond }]);
    assert!(marked_report.created_stereo_elements.is_empty());
    assert!(marked.stereo_elements().next().is_none());

    let mut unsupported = crate::topology::TopologyEditor::new();
    let c = unsupported
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let d = unsupported
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let double_bond = unsupported.add_bond(c, d, BondOrder::Double).expect("bond");
    let unsupported_source = [BondMark {
        bond: double_bond,
        from: c,
        kind: BondMarkKind::DoubleBondEither,
    }];
    let unsupported_error =
        canonicalize_molecule_for_publication(&mut unsupported, None, &unsupported_source)
            .expect_err("unsupported double-bond mark should fail");
    assert!(matches!(
        unsupported_error.kind(),
        crate::diagnostics::ChemistryErrorKind::StereoMarks(issues)
            if issues.contains(&MarkIssue::UnsupportedSourceBondMark {
            bond: double_bond,
            kind: BondMarkKind::DoubleBondEither,
        })
    ));

    let mut unknown = crate::topology::TopologyEditor::new();
    let left = unknown
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let right = unknown
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let left_carrier = unknown
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let right_carrier = unknown
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let unknown_bond = unknown
        .add_bond(left, right, BondOrder::Double)
        .expect("double bond");
    unknown
        .add_bond(left, left_carrier, BondOrder::Single)
        .expect("left carrier");
    unknown
        .add_bond(right, right_carrier, BondOrder::Single)
        .expect("right carrier");
    let unknown_source = [BondMark {
        bond: unknown_bond,
        from: left,
        kind: BondMarkKind::DoubleBondEither,
    }];

    let unknown_report = canonicalize_molecule_for_publication(&mut unknown, None, &unknown_source)
        .expect("double-bond either should assemble as unknown stereo");
    assert_eq!(unknown_report.created_stereo_elements.len(), 1);
    let (_, element) = unknown.stereo_elements().next().expect("unknown element");
    assert!(matches!(
        &element.kind,
        StereoElementKind::DoubleBond(stereo)
            if stereo.bond == unknown_bond && stereo.orientation.is_none()
    ));

    let mut absent = crate::topology::TopologyEditor::new();
    let x = absent.add_atom(carbon()).expect("atom identifier capacity");
    let y = absent.add_atom(carbon()).expect("atom identifier capacity");
    absent.add_bond(x, y, BondOrder::Single).expect("bond");
    let absent_report = canonicalize_molecule_for_publication(&mut absent, None, &[])
        .expect("unmarked molecule should normalize");
    assert!(absent_report.created_stereo_elements.is_empty());
    assert!(absent.stereo_elements().next().is_none());
}

#[test]
fn source_stereo_canonicalization_drops_and_reports_the_unpaired_mark() {
    let mut molecule = read_smiles("F[C@](Cl)(Br)I").expect("stereo SMILES should parse");
    let mut perception = perceive(&molecule).expect("stored stereo should prepare");
    let marked_bond = molecule.bond_ids().next().expect("single bond");
    let source_stereo = [BondMark {
        bond: marked_bond,
        from: molecule.bond(marked_bond).expect("marked bond").a(),
        kind: BondMarkKind::DirectionalUp,
    }];
    let cip =
        stereo_api::cip::assign_cip_descriptors(&molecule, &mut perception, Default::default())
            .expect("CIP assignment should succeed");
    assert_eq!(cip.assigned.len(), 1);
    crate::molecule::validate_represented_stereo(molecule.graph())
        .expect("stored-state validation should succeed");
    let report = molecule
        .canonicalize_fixture_with_source_stereo(&source_stereo)
        .expect("an unpaired directional mark is dropped");

    assert_eq!(
        report.warnings,
        [MarkWarning::UnpairedDirectionalBondMark { bond: marked_bond }]
    );
    assert_eq!(molecule.stereo_elements().count(), 1);
}

#[test]
fn interpretation_assembles_molfile_atropisomeric_axis() {
    let (molecule, report) = read_molfile_with_report(rdkit_rp6306_atrop_molblock())
        .expect("RDKit atropisomer fixture interprets");
    assert_eq!(report.created_stereo_elements.len(), 1);
    let element = molecule
        .stereo_element(report.created_stereo_elements[0])
        .expect("created axis element");
    match &element.kind {
        StereoElementKind::Axis(stereo) => {
            assert_eq!(stereo.axis, BondIndex::new(3));
            assert_eq!(
                stereo.carriers,
                [
                    StereoCarrier::Atom(AtomIndex::new(6)),
                    StereoCarrier::Atom(AtomIndex::new(11)),
                ]
            );
            assert_eq!(stereo.orientation, Some(AxisOrientation::Clockwise));
        }
        other => panic!("expected axis stereo, found {other:?}"),
    }
}

#[test]
fn molfile_writers_project_tetrahedral_stereo_independent_of_bond_endpoint_storage() {
    let molecule = canonical_tetrahedral_molecule();
    let reversed = reverse_bond_endpoint_storage(&molecule);
    let expected = molecule
        .stereo_elements()
        .next()
        .expect("canonical tetrahedral element")
        .1
        .clone();

    for molecule in [&molecule, &reversed] {
        let before = molecule.clone();
        let structure = tetrahedral_drawing(molecule);
        for written in [
            molfile::write(
                &structure,
                molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V2000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .expect("V2000 projects tetrahedral stereo")
            .0,
            molfile::write(
                &structure,
                molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V3000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .expect("V3000 projects tetrahedral stereo")
            .0,
        ] {
            let (reparsed, report) =
                read_molfile_with_report(&written).expect("projected tetrahedral stereo reparses");
            assert_eq!(report.created_stereo_elements.len(), 1);
            let actual = reparsed
                .stereo_element(report.created_stereo_elements[0])
                .expect("reparsed tetrahedral element");
            assert_eq!(actual.kind, expected.kind);
        }
        assert_eq!(*molecule, before);
    }
}

#[test]
fn geometry_free_molfile_writers_reject_axis_stereo_without_mutating_the_molecule() {
    let (molecule, report) = read_molfile_with_report(rdkit_rp6306_atrop_molblock())
        .expect("RDKit atropisomer fixture interprets");
    let expected = molecule
        .stereo_element(report.created_stereo_elements[0])
        .expect("canonical axis element");
    let axis = match &expected.kind {
        StereoElementKind::Axis(stereo) => stereo.axis,
        other => panic!("expected canonical axis stereo, found {other:?}"),
    };
    let reversed = reverse_bond_endpoint_storage_except(&molecule, &[axis]);

    for molecule in [&molecule, &reversed] {
        let before = molecule.clone();
        assert!(molfile::write(
            molecule,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            }
        )
        .is_err());
        assert!(molfile::write(
            molecule,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            }
        )
        .is_err());
        assert_eq!(*molecule, before);
    }
}

#[test]
fn interpretation_prefers_exocyclic_molfile_atropisomeric_axis() {
    let (molecule, report) = read_molfile_with_report(rdkit_rp6306_atrop3_molblock())
        .expect("RDKit alternate atropisomer fixture interprets");
    assert_eq!(report.created_stereo_elements.len(), 1);
    let element = molecule
        .stereo_element(report.created_stereo_elements[0])
        .expect("created axis element");
    match &element.kind {
        StereoElementKind::Axis(stereo) => {
            assert_eq!(stereo.axis, BondIndex::new(3));
            assert_eq!(
                stereo.carriers,
                [
                    StereoCarrier::Atom(AtomIndex::new(6)),
                    StereoCarrier::Atom(AtomIndex::new(11)),
                ]
            );
            assert_eq!(stereo.orientation, Some(AxisOrientation::Clockwise));
        }
        other => panic!("expected axis stereo, found {other:?}"),
    }
}

#[test]
fn interpretation_materializes_omitted_hydrogen_alongside_atrop_stereo() {
    let (molecule, report) = read_molfile_with_report(rdkit_bms986142_atrop5_molblock())
        .expect("source valence defines the omitted hydrogen");
    assert_eq!(report.created_stereo_elements.len(), 2);
    assert_eq!(
        molecule.atom(AtomIndex::new(10)).unwrap().hydrogens,
        ImplicitHydrogens::Fixed(1)
    );
    assert!(molecule.stereo_elements().any(|(_, element)| matches!(&element.kind, StereoElementKind::Axis(stereo) if stereo.axis == BondIndex::new(8))));
    let mut perception = perceive(&molecule).unwrap();
    let assigned =
        stereo_api::cip::assign_cip_descriptors(&molecule, &mut perception, Default::default())
            .unwrap();
    assert_eq!(
        assigned
            .assigned
            .iter()
            .map(|assignment| assignment.descriptor)
            .collect::<Vec<_>>(),
        vec![StereoDescriptor::S, StereoDescriptor::P]
    );
}

#[test]
fn interpretation_preserves_one_ring_endpoint_atrop_and_omitted_hydrogen() {
    for fixture in [
        rdkit_zm374979_atrop1_molblock(),
        rdkit_zm374979_atrop2_molblock(),
    ] {
        let (molecule, report) =
            read_molfile_with_report(fixture).expect("omitted source hydrogen interprets");
        assert_eq!(report.created_stereo_elements.len(), 2);
        assert_eq!(
            molecule.atom(AtomIndex::new(3)).unwrap().hydrogens,
            ImplicitHydrogens::Fixed(1)
        );
        assert!(molecule.stereo_elements().any(|(_, element)| matches!(&element.kind, StereoElementKind::Axis(stereo) if stereo.axis == BondIndex::new(33))));
        let mut perception = perceive(&molecule).unwrap();
        let assigned =
            stereo_api::cip::assign_cip_descriptors(&molecule, &mut perception, Default::default())
                .unwrap();
        assert_eq!(
            assigned
                .assigned
                .iter()
                .map(|assignment| assignment.descriptor)
                .collect::<Vec<_>>(),
            vec![StereoDescriptor::R, StereoDescriptor::M]
        );
    }
}

#[test]
fn interpretation_assembles_ring_internal_molfile_atrop_axis() {
    for fixture in [
        rdkit_macrocycle8_ortho_wedge_molblock(),
        rdkit_macrocycle8_ortho_hash_molblock(),
    ] {
        let (molecule, report) = read_molfile_with_report(fixture)
            .expect("RDKit macrocyclic atropisomer fixture interprets");
        assert_eq!(report.created_stereo_elements.len(), 1);
        assert!(molecule.stereo_elements().any(|(_, element)| {
            matches!(&element.kind, StereoElementKind::Axis(stereo) if stereo.axis == BondIndex::new(15))
        }));
    }
}

fn tetrahedral_drawing(molecule: &Topology) -> Structure {
    let points = molecule
        .atoms()
        .map(|(_, atom)| match atom.element.symbol() {
            "C" => Point3::origin(),
            "F" => Point3::new(1.0, 0.0, 0.0),
            "Cl" => Point3::new(-1.0, 0.0, 0.0),
            "Br" => Point3::new(0.0, 1.0, 0.0),
            "I" => Point3::new(0.0, -1.0, 0.0),
            _ => unreachable!("tetrahalomethane regression"),
        })
        .collect();
    Structure::new(molecule.clone(), test_positions(points)).unwrap()
}

fn canonical_tetrahedral_molecule() -> Topology {
    let (mut molecule, center, carriers, _) = tetrahedral_marked_graph();
    molecule
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo {
                center,
                carriers: carriers
                    .into_iter()
                    .map(StereoCarrier::Atom)
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap(),
                orientation: Some(TetrahedralOrientation::CounterClockwise),
            },
        )))
        .expect("canonical tetrahedral element");
    molecule.finish().expect("tetrahedral molecule publishes").0
}

fn reverse_bond_endpoint_storage(molecule: &Topology) -> Topology {
    reverse_bond_endpoint_storage_except(molecule, &[])
}

fn reverse_bond_endpoint_storage_except(molecule: &Topology, excluded: &[BondIndex]) -> Topology {
    let mut editor = molecule.edit();
    for (id, _) in molecule.bonds() {
        if excluded.contains(&id) {
            continue;
        }
        let bond = editor.graph_mut().bond_mut(id).expect("live bond");
        std::mem::swap(&mut bond.a, &mut bond.b);
    }
    editor.into_unchecked()
}

fn coordinate_tetrahedron(v3000: bool, points: &[[f64; 3]], mark: u8) -> String {
    let symbols = ["C", "F", "Cl", "Br", "I"];
    let mut source = if v3000 {
        format!("coordinate stereo\nkekule\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS {} {} 0 0 0\nM  V30 BEGIN ATOM\n", points.len(), points.len() - 1)
    } else {
        format!(
            "coordinate stereo\nkekule\n\n{:3}{:3}  0  0  0  0            999 V2000\n",
            points.len(),
            points.len() - 1
        )
    };
    for (index, [x, y, z]) in points.iter().enumerate() {
        if v3000 {
            source += &format!("M  V30 {} {} {x} {y} {z} 0\n", index + 1, symbols[index]);
        } else {
            source += &format!(
                "{x:10.4}{y:10.4}{z:10.4} {:<3} 0  0  0  0  0  0\n",
                symbols[index]
            );
        }
    }
    if v3000 {
        source += "M  V30 END ATOM\nM  V30 BEGIN BOND\n";
    }
    for index in 1..points.len() {
        let mark = if index == 1 { mark } else { 0 };
        if v3000 {
            source += &format!(
                "M  V30 {index} 1 1 {}{}\n",
                index + 1,
                if mark == 0 {
                    String::new()
                } else {
                    format!(" CFG={mark}")
                }
            );
        } else {
            source += &format!("  1{:3}  1{mark:3}  0  0  0\n", index + 1);
        }
    }
    if v3000 {
        source += "M  V30 END BOND\nM  V30 END CTAB\n";
    }
    source + "M  END\n"
}

#[test]
fn molfile_unmarked_3d_tetrahedra_use_shared_geometry_without_installing_perception() {
    for v3000 in [false, true] {
        for explicit_count in [3, 4] {
            let mut descriptors = Vec::new();
            for reflected in [false, true] {
                let sign = if reflected { -1.0 } else { 1.0 };
                let points = [
                    [0.0, 0.0, 0.0],
                    [sign, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, 1.0],
                    [-sign, -1.0, -1.0],
                ];
                let source = coordinate_tetrahedron(v3000, &points[..=explicit_count], 0);
                let (molecule, report) = read_molfile_with_report(&source).unwrap();
                assert_eq!(report.created_stereo_elements.len(), 1);
                assert!(report.issues.is_empty());
                if explicit_count == 3 {
                    assert_eq!(
                        molecule.atom(AtomIndex::new(0)).unwrap().hydrogens,
                        ImplicitHydrogens::Fixed(1)
                    );
                }
                let mut perception = perceive(&molecule).unwrap();
                let assigned = stereo_api::cip::assign_cip_descriptors(
                    &molecule,
                    &mut perception,
                    Default::default(),
                )
                .unwrap();
                assert_eq!(assigned.assigned.len(), 1);
                let descriptor = assigned.assigned[0].descriptor;
                // Independently checked with RDKit 2026.03.3 from these CTAB
                // coordinates, including the omitted fourth hydrogen.
                let expected = if (explicit_count == 3) != reflected {
                    StereoDescriptor::R
                } else {
                    StereoDescriptor::S
                };
                assert_eq!(descriptor, expected);
                descriptors.push(descriptor);
            }
            assert_ne!(descriptors[0], descriptors[1]);
        }
    }
}

#[test]
fn molfile_3d_tetrahedral_inference_is_scale_rotation_and_translation_invariant() {
    for scale in [1.0e-100, 1.0, 1.0e100] {
        for rotated in [false, true] {
            let points = [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ]
            .map(|[x, y, z]| {
                let [x, y, z] = if rotated { [z, x, y] } else { [x, y, z] };
                [scale * (x + 2.0), scale * (y - 3.0), scale * (z + 4.0)]
            });
            let source = coordinate_tetrahedron(true, &points, 0);
            let (molecule, _) = read_molfile_with_report(&source).unwrap();
            let mut perception = perceive(&molecule).unwrap();
            let assigned = stereo_api::cip::assign_cip_descriptors(
                &molecule,
                &mut perception,
                Default::default(),
            )
            .unwrap();
            assert_eq!(assigned.assigned.len(), 1);
            assert_eq!(assigned.assigned[0].descriptor, StereoDescriptor::R);
        }
    }
}

#[test]
fn molfile_3d_inference_preserves_unknown_and_rejects_degenerate_or_symmetric_sites() {
    for v3000 in [false, true] {
        let points = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        let unknown = coordinate_tetrahedron(v3000, &points, if v3000 { 2 } else { 4 });
        let (molecule, _) = read_molfile_with_report(&unknown).unwrap();
        assert_eq!(molecule.stereo_elements().count(), 1);
        assert!(molecule
            .stereo_elements()
            .all(|(_, element)| !element.is_specified()));
        let source = coordinate_tetrahedron(v3000, &points, 0);
        let symmetric = source.replace("Cl", "F ");
        assert!(read_molfile_with_report(&symmetric)
            .unwrap()
            .0
            .stereo_elements()
            .next()
            .is_none());
        let flat = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [-1.0, -1.0, -2.0],
        ];
        let source = coordinate_tetrahedron(v3000, &flat, 0);
        assert!(read_molfile_with_report(&source)
            .unwrap()
            .0
            .stereo_elements()
            .next()
            .is_none());
    }
}

#[test]
fn molfile_writers_preserve_unasserted_3d_tetrahedra_as_unknown() {
    let points = [
        Point3::origin(),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
        Point3::new(-1.0, -1.0, -1.0),
        Point3::new(-1.0, 1.0, 1.5),
    ];
    // The aziridine nitrogen's lone pair is its fourth carrier; its ring
    // carbon has two methyls and no stereo.
    for smiles in ["C(F)(Cl)Br", "C(F)(Cl)(Br)I", "N1(F)CC1(C)C"] {
        let molecule = read_smiles(smiles).unwrap();
        let positions = test_positions(points[..molecule.atom_count()].to_vec());
        let structure = Structure::new(molecule.clone(), positions).unwrap();
        let before = structure.clone();
        for source in [
            molfile::write(
                &structure,
                molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V2000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .unwrap()
            .0,
            molfile::write(
                &structure,
                molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V3000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .unwrap()
            .0,
        ] {
            let (parsed, _) = read_molfile_with_report(&source).unwrap();
            let unknown = parsed
                .stereo_elements()
                .map(|(_, element)| match &element.kind {
                    StereoElementKind::Tetrahedral(stereo) => (stereo.center, stereo.orientation),
                    other => panic!("expected tetrahedral stereo, found {other:?}"),
                })
                .collect::<Vec<_>>();
            assert_eq!(unknown, [(AtomIndex::new(0), None)], "{smiles}");
        }
        assert_eq!(structure, before);
    }
}

fn wedged_tetrahedron(symbol: &str, charge_code: u8, mirror: bool) -> String {
    let y = if mirror { -1.0 } else { 1.0 };
    format!(
        "stereo drawing\nkekule\n\n  4  3  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 {symbol:<3} 0  {charge_code}  0  0  0  0\n    1.0000    0.0000    0.0000 F   0  0  0  0  0  0\n   -1.0000    0.0000    0.0000 Cl  0  0  0  0  0  0\n    0.0000{y:10.4}    0.0000 Br  0  0  0  0  0  0\n  1  2  1  1  0  0  0\n  1  3  1  0  0  0  0\n  1  4  1  0  0  0  0\nM  END\n"
    )
}

fn wedge_drawing(points: &[[f64; 2]], scale: f64, mirror: f64, v3000: bool) -> String {
    let symbols = ["C", "F", "Cl", "Br", "I"];
    let mut source = format!(
        "drawing\nkekule\n\n{:3}{:3}  0  0  0  0            999 V2000\n",
        points.len(),
        points.len() - 1
    );
    if v3000 {
        source = format!("drawing\nkekule\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS {} {} 0 0 0\nM  V30 BEGIN ATOM\n", points.len(), points.len() - 1);
    }
    for (index, [x, y]) in points.iter().enumerate() {
        let (x, y) = (scale * (x + 3.0), scale * (mirror * y - 2.0));
        if v3000 {
            source += &format!("M  V30 {} {} {x} {y} 0 0\n", index + 1, symbols[index]);
        } else {
            source += &format!(
                "{x:10.4}{y:10.4}    0.0000 {:<3} 0  0  0  0  0  0\n",
                symbols[index]
            );
        }
    }
    if v3000 {
        source += "M  V30 END ATOM\nM  V30 BEGIN BOND\n";
    }
    for index in 1..points.len() {
        if v3000 {
            source += &format!(
                "M  V30 {index} 1 1 {}{}\n",
                index + 1,
                if index == 1 { " CFG=1" } else { "" }
            );
        } else {
            source += &format!(
                "  1{:3}  1{:3}  0  0  0\n",
                index + 1,
                usize::from(index == 1)
            );
        }
    }
    if v3000 {
        source += "M  V30 END BOND\nM  V30 END CTAB\n";
    }
    source + "M  END\n"
}

#[test]
fn molfile_ambiguous_wedge_geometry_never_invents_a_configuration() {
    for points in [
        // Coincident and almost coincident unmarked directions, even with
        // different bond lengths, do not establish a drawing order.
        vec![[0.0, 0.0], [1.0, 0.0], [-1.0, 1.0], [-2.0, 2.0]],
        vec![[0.0, 0.0], [1.0, 0.0], [-1.0, 1.0], [-2.0, 2.01]],
        vec![[0.0, 0.0], [1.0, 0.0], [0.0, 0.0], [0.0, 1.0]],
        vec![[0.0, 0.0]; 4],
        vec![
            [0.0, 0.0],
            [1.0, 0.0],
            [-1.0, 0.0],
            [-2.0, 0.0],
            [-3.0, 0.0],
        ],
    ] {
        for v3000 in [false, true] {
            for scale in [0.1, 1.0, 10.0] {
                for mirror in [-1.0, 1.0] {
                    let source = wedge_drawing(&points, scale, mirror, v3000);
                    let (molecule, report) = read_molfile_with_report(&source).unwrap();
                    assert!(molecule.stereo_elements().next().is_none(), "{source}");
                    assert_eq!(report.issues.len(), 1, "{source}");
                    assert!(report.created_stereo_elements.is_empty());
                }
            }
        }
    }
}

#[test]
fn molfile_specified_tetrahedral_export_requires_a_drawing() {
    let molecule = read_smiles("F[C@](Cl)(Br)I").unwrap();
    for result in [
        molfile::write(
            &molecule,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            },
        ),
        molfile::write(
            &molecule,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            },
        ),
    ] {
        assert!(
            result.is_err(),
            "zero coordinates cannot encode a wedge configuration"
        );
    }
    let structure = test_structure(&molecule);
    for result in [
        molfile::write(
            &structure,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            },
        ),
        molfile::write(
            &structure,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            },
        ),
    ] {
        assert!(
            result.is_err(),
            "a degenerate drawing cannot preserve specified stereo"
        );
    }
}

#[test]
fn crowded_wedge_drawing_respects_carrier_permutations() {
    let points = [
        [6.3981, -0.4499],
        [6.3820, -1.4914],
        [7.2641, 0.0501],
        [6.1950, -0.0800],
        [5.5320, 0.0501],
    ];
    for (order, expected) in [
        ([2, 3, 4], StereoDescriptor::S),
        ([3, 4, 2], StereoDescriptor::S),
        ([4, 2, 3], StereoDescriptor::S),
        ([2, 4, 3], StereoDescriptor::R),
        ([4, 3, 2], StereoDescriptor::R),
        ([3, 2, 4], StereoDescriptor::R),
    ] {
        let permuted = [
            points[0],
            points[1],
            points[order[0]],
            points[order[1]],
            points[order[2]],
        ];
        for v3000 in [false, true] {
            let source = wedge_drawing(&permuted, 1.0, 1.0, v3000);
            let molecule = read_molfile(&source).unwrap();
            let mut perception = perceive(&molecule).unwrap();
            let assigned = stereo_api::cip::assign_cip_descriptors(
                &molecule,
                &mut perception,
                Default::default(),
            )
            .unwrap();
            assert_eq!(assigned.assigned.len(), 1);
            assert_eq!(assigned.assigned[0].descriptor, expected, "{source}");
        }
    }
}

#[test]
fn molfile_wedges_use_drawing_geometry_for_hydrogen_and_lone_pair_carriers() {
    // RDKit 2026.03.5 AssignCIPLabels gives S for the original drawing,
    // and R after reflection, for all four fourth-carrier chemistries.
    for (symbol, charge_code) in [("C", 0), ("S", 0), ("S", 3), ("P", 0)] {
        for (mirror, expected) in [(false, StereoDescriptor::S), (true, StereoDescriptor::R)] {
            let source = wedged_tetrahedron(symbol, charge_code, mirror);
            let molecule = read_molfile(&source).expect("wedged center interprets");
            let mut perception = perceive(&molecule).expect("valence perceives");
            let assigned = stereo_api::cip::assign_cip_descriptors(
                &molecule,
                &mut perception,
                Default::default(),
            )
            .unwrap();
            assert_eq!(assigned.assigned.len(), 1, "{symbol} {charge_code}");
            assert_eq!(assigned.assigned[0].descriptor, expected, "{source}");
        }
    }
}

#[test]
fn molfile_wedge_assembles_tetrahedral_p_with_a_double_bond() {
    let input = r#"tetrahedral phosphorus
  kekule

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 P   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -1.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  1  0  0  0
  1  3  2  0  0  0  0
  1  4  1  0  0  0  0
  1  5  1  0  0  0  0
M  END
$$$$
"#;
    let molecule = read_sdf_molecules(input)
        .expect("compact phosphorus regression parses")
        .into_iter()
        .next()
        .expect("one molecule");

    assert_eq!(molecule.stereo_elements().count(), 1);
    let element = molecule
        .stereo_elements()
        .next()
        .expect("created tetrahedral element")
        .1;
    assert!(matches!(
        &element.kind,
        StereoElementKind::Tetrahedral(stereo) if stereo.center == AtomIndex::new(0)
    ));
}

#[test]
fn molfile_wedge_assembles_pyramidal_s_with_a_lone_pair() {
    let input = r#"pyramidal sulfur
  kekule

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 S   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  1  0  0  0
  1  3  2  0  0  0  0
  1  4  1  0  0  0  0
M  END
$$$$
"#;
    let molecule = read_sdf_molecules(input)
        .expect("compact sulfur regression parses")
        .into_iter()
        .next()
        .expect("one molecule");

    assert_eq!(molecule.stereo_elements().count(), 1);
    let element = molecule
        .stereo_elements()
        .next()
        .expect("created tetrahedral element")
        .1;
    assert!(matches!(
        &element.kind,
        StereoElementKind::Tetrahedral(stereo)
            if stereo.center == AtomIndex::new(0)
                && stereo.carriers.contains(&StereoCarrier::ImplicitLonePair)
    ));
}
