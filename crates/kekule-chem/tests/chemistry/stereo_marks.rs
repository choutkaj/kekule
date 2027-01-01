//! Stereo elements decoded from the stereo marks a source states on bonds.

use crate::support::CanonicalizeFixture;
use kekule_core::stereo::{DoubleBondOrientation, StereoCarrier, StereoElementKind};
use kekule_core::topology::{AtomIndex, BondIndex};

use crate::support::read_smiles_with_report;
use crate::support::{carbon, element_atom, perceive, read_smiles, tetrahedral_marked_graph};
use kekule_chem::normalization::canonicalize_molecule_for_publication;
use kekule_chem::stereo::marks::{
    AtomPositionSource, BondMark, BondMarkKind, MarkIssue, MarkWarning,
};
use kekule_core::math::Point3;
use kekule_core::molecule::BondOrder;
use kekule_core::topology::TopologyEditor;

#[test]
fn interpretation_assembles_paired_directional_marks_into_double_bond_element() {
    let read = read_smiles_with_report("C/C=C\\F").expect("directional smiles should interpret");
    assert_eq!(read.created_stereo_elements.len(), 1);
    assert!(read.topology.stereo_elements().next().is_some());
    let element = read
        .topology
        .stereo_element(read.created_stereo_elements[0])
        .expect("created stereo element");
    match &element.kind {
        StereoElementKind::DoubleBond(stereo) => {
            assert_eq!(stereo.bond, BondIndex::new(1));
            assert_eq!(stereo.left, AtomIndex::new(1));
            assert_eq!(stereo.right, AtomIndex::new(2));
            assert_eq!(stereo.left_carrier, StereoCarrier::Atom(AtomIndex::new(0)));
            assert_eq!(stereo.right_carrier, StereoCarrier::Atom(AtomIndex::new(3)));
            assert_eq!(stereo.orientation, Some(DoubleBondOrientation::Together));
        }
        other => panic!("expected double-bond stereo, found {other:?}"),
    }
}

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
        let mut molecule = kekule_core::topology::TopologyEditor::new();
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
    let mut molecule = kekule_core::topology::TopologyEditor::new();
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
        kekule_chem::diagnostics::ChemistryErrorKind::StereoMarks(issues)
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
    let mut marked = kekule_core::topology::TopologyEditor::new();
    let a = marked.add_atom(carbon()).expect("atom identifier capacity");
    let b = marked.add_atom(carbon()).expect("atom identifier capacity");
    let bond = marked.add_bond(a, b, BondOrder::Single).expect("bond");
    let marked_source = [BondMark {
        bond,
        from: a,
        kind: BondMarkKind::WedgeEither,
    }];

    let positions = kekule_core::structure::Positions::zeros(marked.atom_count());
    let coordinate_result = kekule_chem::stereo::coordinates::infer_coordinate_stereo(
        &marked.snapshot().0,
        &positions,
        &Default::default(),
    )
    .expect("coordinate inference is independent of detached source marks");
    assert!(coordinate_result.elements.is_empty());
    let marked_report = canonicalize_molecule_for_publication(&mut marked, None, &marked_source)
        .expect("a stray wedge is dropped");
    assert_eq!(marked_report.warnings, [MarkWarning::StrayWedge { bond }]);
    assert!(marked_report.created_stereo_elements.is_empty());
    assert!(marked.stereo_elements().next().is_none());

    let mut unsupported = kekule_core::topology::TopologyEditor::new();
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
        kekule_chem::diagnostics::ChemistryErrorKind::StereoMarks(issues)
            if issues.contains(&MarkIssue::UnsupportedSourceBondMark {
            bond: double_bond,
            kind: BondMarkKind::DoubleBondEither,
        })
    ));

    let mut unknown = kekule_core::topology::TopologyEditor::new();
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

    let mut absent = kekule_core::topology::TopologyEditor::new();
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
    let marked_bond = molecule.bond_indices().next().expect("single bond");
    let source_stereo = [BondMark {
        bond: marked_bond,
        from: molecule.bond(marked_bond).expect("marked bond").a(),
        kind: BondMarkKind::DirectionalUp,
    }];
    let cip = kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
        .expect("CIP assignment should succeed");
    assert_eq!(cip.assigned.len(), 1);
    kekule_core::topology::validate_represented_stereo(&molecule)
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
