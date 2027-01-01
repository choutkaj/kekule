use crate::molfile;
use crate::molfile::parse_molfile_document;
use crate::test_fixtures::{
    carbon, molfile_failure, oxygen, perceive, read_molfile, read_molfile_with_report,
    FailureStage, MolfileInterpretationTestExt,
};
use kekule_core::diagnostics::{DiagnosticKind, SourceLocation};
use kekule_core::properties::{PropertyKey, PropertyValue};
use kekule_core::topology::{AtomIndex, BondIndex};
use kekule_core::{
    molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens},
    stereo::{
        DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoDescriptor, StereoElement,
        StereoElementKind, TetrahedralOrientation, TetrahedralStereo,
    },
};
use std::num::{NonZeroU16, NonZeroU32};

fn atom_cfg_tetrahedron(cfg: u8, fourth: Option<&str>) -> String {
    let atoms = if fourth.is_some() { 5 } else { 4 };
    let extra_atom = fourth
        .map(|symbol| format!("M  V30 15 {symbol} 0 -1 0 0\n"))
        .unwrap_or_default();
    let extra_bond = fourth.map(|_| "M  V30 4 1 99 15\n").unwrap_or_default();
    // Deliberately nonmonotonic atom serials and bond rows: parity follows
    // atom-block position, not serial number or incident-bond insertion order.
    format!("parity\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS {atoms} {} 0 0 0\nM  V30 BEGIN ATOM\nM  V30 99 C 0 0 0 0 CFG={cfg}\nM  V30 20 F 1 0 0 0\nM  V30 70 Cl -1 0 0 0\nM  V30 4 Br 0 1 0 0\n{extra_atom}M  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 3 1 99 4\nM  V30 1 1 99 20\nM  V30 2 1 99 70\n{extra_bond}M  V30 END BOND\nM  V30 END CTAB\nM  END\n", atoms - 1)
}

#[test]
fn v3000_atom_cfg_preserves_parity_unknown_and_atom_block_order() {
    // Reference: RDKit 2026.03.6 AssignAtomChiralTagsFromMolParity,
    // followed by rdCIPLabeler.AssignCIPLabels (the default reader only
    // retains molParity, so the explicit parity conversion is required).
    for (fourth, expected) in [
        (None, StereoDescriptor::S),
        (Some("I"), StereoDescriptor::R),
        (Some("H"), StereoDescriptor::S),
    ] {
        for cfg in 0..=3 {
            let source = atom_cfg_tetrahedron(cfg, fourth);
            let (molecule, report) = read_molfile_with_report(&source).unwrap();
            assert_eq!(report.created_stereo_elements.len(), usize::from(cfg != 0));
            if cfg == 0 {
                continue;
            }
            assert_eq!(
                molecule
                    .stereo_elements()
                    .next()
                    .unwrap()
                    .1
                    .is_explicitly_unknown(),
                cfg == 3
            );
            let mut perception = perceive(&molecule).unwrap();
            let assigned =
                kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
                    .unwrap();
            if cfg == 3 {
                assert!(assigned.assigned.is_empty());
            } else {
                let expected = if cfg == 1 {
                    expected
                } else if expected == StereoDescriptor::R {
                    StereoDescriptor::S
                } else {
                    StereoDescriptor::R
                };
                assert_eq!(assigned.assigned[0].descriptor, expected);
            }
            let interpreted = molfile::read_record(&source).unwrap();
            for output in [
                molfile::write_with(
                    &interpreted.structure,
                    &molfile::MolfileWriteOptions {
                        version: molfile::MolfileWriteVersion::V2000,
                        ..molfile::MolfileWriteOptions::default()
                    },
                )
                .unwrap()
                .0,
                molfile::write_with(
                    &interpreted.structure,
                    &molfile::MolfileWriteOptions {
                        version: molfile::MolfileWriteVersion::V3000,
                        ..molfile::MolfileWriteOptions::default()
                    },
                )
                .unwrap()
                .0,
            ] {
                let reread = read_molfile(&output).unwrap();
                let mut reread_perception = perceive(&reread).unwrap();
                assert_eq!(
                    kekule_chem::stereo::cip::assign_cip_descriptors(
                        &reread,
                        &mut reread_perception
                    )
                    .unwrap()
                    .assigned,
                    assigned.assigned
                );
            }
        }
    }
    for cfg in ["4", "-1", "1 CFG=1"] {
        assert!(parse_molfile_document(
            &atom_cfg_tetrahedron(1, None).replace("CFG=1", &format!("CFG={cfg}")),
            Default::default()
        )
        .is_err());
    }
}

/// Propene drawn with its hydrogens, as V2000 text. `deuterium` makes one
/// methylene hydrogen 2H; `methyl_z` lifts the methyl out of the drawing plane.
fn drawn_propene(deuterium: bool, methyl_z: f64) -> String {
    let atoms = [
        ("C", 0.0, 0.0, 0.0),
        ("C", 1.33, 0.0, 0.0),
        ("C", 2.0, 1.2, methyl_z),
        ("H", -0.55, 0.95, 0.0),
        ("H", -0.55, -0.95, 0.0),
        ("H", 1.9, -0.95, 0.0),
    ];
    let mut source = "propene\n  kekule\n\n  6  5  0  0  0  0            999 V2000\n".to_owned();
    for (symbol, x, y, z) in atoms {
        source.push_str(&format!(
            "{x:10.4}{y:10.4}{z:10.4} {symbol:<3} 0  0  0  0  0  0\n"
        ));
    }
    source.push_str("  1  2  2  0\n  2  3  1  0\n  1  4  1  0\n  1  5  1  0\n  2  6  1  0\n");
    if deuterium {
        source.push_str("M  ISO  1   4   2\n");
    }
    source + "M  END\n"
}

#[test]
fn molfile_coordinates_specify_e_z_only_at_locally_eligible_double_bonds() {
    // RDKit 2026.03.3 assigns no E/Z to either propene and Z to the
    // 3D isotopologue, whose 2H and methyl share a side. A flat drawing, like
    // a conformation, gives E/Z only to a bond that can have it.
    let together = DoubleBondStereo {
        bond: BondIndex::new(0),
        left: AtomIndex::new(0),
        right: AtomIndex::new(1),
        left_carrier: StereoCarrier::Atom(AtomIndex::new(3)),
        right_carrier: StereoCarrier::Atom(AtomIndex::new(2)),
        orientation: Some(DoubleBondOrientation::Together),
    };
    for (deuterium, methyl_z, expected) in [
        (false, 0.1, vec![]),
        (false, 0.0, vec![]),
        (true, 0.1, vec![together.clone()]),
        (true, 0.0, vec![together.clone()]),
    ] {
        let molecule = read_molfile(&drawn_propene(deuterium, methyl_z)).unwrap();
        let double_bonds = molecule
            .stereo_elements()
            .map(|(_, element)| match &element.kind {
                StereoElementKind::DoubleBond(stereo) => stereo.clone(),
                other => panic!("expected double-bond stereo, found {other:?}"),
            })
            .collect::<Vec<_>>();
        assert_eq!(
            double_bonds, expected,
            "deuterium {deuterium}, z {methyl_z}"
        );
    }
}

#[test]
fn molfile_drawings_of_double_bonds_without_e_z_round_trip_unmarked() {
    // 2-methylbut-2-ene: the drawn C(CH3)2=CH bond has no configuration to
    // assert, so it reads without E/Z and writes without a crossed bond.
    let drawing = "\n  kekule\n\n  5  4  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.3300    0.0000    0.0000 C   0  0  0  0  0  0\n   -0.7000    1.2000    0.0000 C   0  0  0  0  0  0\n   -0.7000   -1.2000    0.0000 C   0  0  0  0  0  0\n    2.0000    1.2000    0.0000 C   0  0  0  0  0  0\n  1  2  2  0\n  1  3  1  0\n  1  4  1  0\n  2  5  1  0\nM  END\n";
    let interpretation = molfile::read_record(drawing).unwrap();
    assert!(interpretation
        .structure
        .topology()
        .stereo_elements()
        .next()
        .is_none());
    let written = molfile::write(&interpretation.structure).unwrap().0;
    let document = parse_molfile_document(&written, Default::default()).unwrap();
    assert!(
        document.bonds().iter().all(|bond| bond.stereo.is_none()),
        "{written}"
    );
}

#[test]
fn mol_v3000_parses_raw_atoms_bonds_coordinates_and_metadata() {
    let input = "\
charged radical
kekule benchmark
metadata fixture
  0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 3 2 0 0 0
M  V30 BEGIN ATOM
M  V30 1 N 0.1000 0.2000 0.3000 7 CHG=1 RAD=2
M  V30 2 C 1.4000 0.0000 0.0000 0 MASS=13
M  V30 3 O 2.5000 0.0000 0.0000 0 CHG=-1
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 2 2 3
M  V30 END BOND
M  V30 END CTAB
M  END
";

    let (small, report) = read_molfile_with_report(input).expect("V3000 should parse");
    let [issue] = report.issues.as_slice() else {
        panic!("one issue: {:?}", report.issues);
    };
    assert_eq!(
        issue.severity(),
        kekule_core::diagnostics::Severity::Warning
    );
    assert!(
        issue
            .message()
            .ends_with("No stereo is read from the coordinates."),
        "{issue}"
    );
    assert!(small.stereo_elements().next().is_none());
    let mol = small;

    assert_eq!(mol.atom_count(), 3);
    assert_eq!(mol.bond_count(), 2);
    assert!(mol
        .properties()
        .owner()
        .get(&PropertyKey::new("sdf.title").unwrap())
        .is_none());
    let atom0 = mol.atom(AtomIndex::new(0)).expect("atom exists");
    let atom1 = mol.atom(AtomIndex::new(1)).expect("atom exists");
    let atom2 = mol.atom(AtomIndex::new(2)).expect("atom exists");
    assert_eq!(atom0.element().symbol(), "N");
    assert_eq!(atom0.formal_charge(), 1);
    assert_eq!(atom0.radical(), AtomRadical::new(1, Some(2)));
    assert_eq!(atom0.atom_map(), NonZeroU32::new(7));
    assert_eq!(atom1.isotope(), NonZeroU16::new(13));
    assert_eq!(atom2.formal_charge(), -1);
    let bond0 = mol.bond(BondIndex::new(0)).expect("bond exists");
    let bond1 = mol.bond(BondIndex::new(1)).expect("bond exists");
    assert_eq!(bond0.order(), BondOrder::Single);
    assert_eq!(bond1.order(), BondOrder::Double);
    assert_eq!(mol.atom_count(), 3);
}

#[test]
fn v3000_valence_is_source_semantics_but_unsupported_chemistry_is_interpretation_owned() {
    let valence = "\
declared valence
kekule

  0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 1 0 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0 VAL=4
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 END BOND
M  V30 END CTAB
M  END
";
    let document =
        parse_molfile_document(valence, Default::default()).expect("VAL is valid V3000 syntax");
    let molecule = document
        .read(false)
        .expect("VAL can be interpreted from source semantics")
        .into_molecule();
    let carbon = molecule.atom(AtomIndex::new(0)).expect("carbon");
    assert_eq!(carbon.hydrogens(), ImplicitHydrogens::Fixed(4));

    let zero_declarations = valence.replace("VAL=4", "VAL=-1");
    let document = parse_molfile_document(&zero_declarations, Default::default())
        .expect("zero-count sentinels are valid syntax");
    let molecule = document
        .read(false)
        .expect("zero-count sentinels have exact source semantics")
        .into_molecule();
    let carbon = molecule.atom(AtomIndex::new(0)).expect("carbon");
    assert_eq!(carbon.hydrogens(), ImplicitHydrogens::Fixed(0));

    let undeclared = valence.replace(" VAL=4", "");
    let document = parse_molfile_document(&undeclared, Default::default())
        .expect("undeclared atom is valid syntax");
    let molecule = document
        .read(false)
        .expect("undeclared hydrogen policy interprets")
        .into_molecule();
    assert_eq!(
        molecule
            .atom(AtomIndex::new(0))
            .expect("carbon")
            .hydrogens(),
        ImplicitHydrogens::Inferred
    );

    let unsupported = valence.replace("1 C 0 0 0 0 VAL=4", "1 Xx 0 0 0 0");
    let document = parse_molfile_document(&unsupported, Default::default())
        .expect("unknown symbol remains valid syntax");
    assert!(document
        .read(false)
        .expect_err("core element support belongs to interpretation")
        .message()
        .contains("is unknown"));
}

#[test]
fn mol_v3000_line_continuations_and_aromatic_bonds_localize_without_perception() {
    let input = "\
benzene-ish
kekule

  0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.0 0.0 0.0 -
M  V30 0
M  V30 2 C 1.4 0.0 0.0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 4 1 2
M  V30 END BOND
M  V30 END CTAB
M  END
";

    let small = read_molfile(input).expect("V3000 should parse");
    let mol = small;

    assert_eq!(
        mol.bond(BondIndex::new(0)).expect("bond").order(),
        BondOrder::Double
    );
}

#[test]
fn malformed_mol_v3000_fails_with_structured_kinds_and_lines() {
    let cases = [
        (
            "bad counts",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS nope 0 0 0 0\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(6)),
        ),
        (
            "count mismatch",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Inconsistent, Some(6)),
        ),
        (
            "non-finite coordinates",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 1e999 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(8)),
        ),
        (
            "bad endpoint",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::InvalidReference, Some(11)),
        ),
        (
            "unsupported bond type",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 8 1 2\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Unsupported, Some(12)),
        ),
        (
            "incomplete counts",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(6)),
        ),
        (
            "zero atom index",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 0 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::InvalidValue, Some(8)),
        ),
        (
            "duplicate bond index",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 3 2 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1 0 0 0\nM  V30 3 C 2 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 1 1 2 3\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Inconsistent, Some(14)),
        ),
        (
            "duplicate counts",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(7)),
        ),
        (
            "counts after atom section",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(6)),
        ),
        (
            "duplicate atom section",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 BEGIN ATOM\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(12)),
        ),
        (
            "duplicate bond section",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(12)),
        ),
        (
            "record outside CTAB",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 NOTE=outside\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(5)),
        ),
        (
            "malformed atom option",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0 BROKEN\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(8)),
        ),
        (
            "duplicate atom option",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0 CHG=1 CHG=2\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(8)),
        ),
        (
            "unsupported bond option",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2 TOPO=1\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Interpret, DiagnosticKind::Unsupported, Some(12)),
        ),
        (
            "declared bonds without a BOND section",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1 0 0 0\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(12)),
        ),
        (
            "BOND section after COLLECTION",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN COLLECTION\nM  V30 MDLV30/HILITE ATOMS=(1 1)\nM  V30 END COLLECTION\nM  V30 BEGIN BOND\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(13)),
        ),
        (
            "duplicate bond option",
            "Bad\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2 CFG=1 CFG=1\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n",
            (FailureStage::Parse, DiagnosticKind::Syntax, Some(12)),
        ),
    ];

    for (name, input, expected) in cases {
        let failure = std::panic::catch_unwind(|| molfile_failure(input))
            .unwrap_or_else(|_| panic!("{name} panicked"));
        assert_eq!(failure, expected, "{name}");
    }
}

#[test]
fn mol_v3000_bond_block_is_optional_without_declared_bonds() {
    // RDKit 2026.03.6 `MolToV3KMolBlock` writes the first two inputs byte for
    // byte, omitting the BOND section of a CTAB without bonds, and
    // `MolFromMolBlock` reads them back. It rejects declared bonds without one.
    let ions = "\n     RDKit          2D\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 Na 0.000000 0.000000 0.000000 0 CHG=1 VAL=-1\nM  V30 2 Cl 1.000000 0.000000 0.000000 0 CHG=-1\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n";
    let methane = "\n     RDKit          2D\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0.000000 0.000000 0.000000 0\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n";
    let highlighted = methane.replace(
        "M  V30 END CTAB",
        "M  V30 BEGIN COLLECTION\nM  V30 MDLV30/HILITE ATOMS=(1 1)\nM  V30 END COLLECTION\nM  V30 END CTAB",
    );
    let hilite = molfile::MolfileUnsupported {
        content: molfile::MolfileUnsupportedContent::Collection("MDLV30/HILITE".to_owned()),
        location: SourceLocation::at_line(11),
    };
    for (input, charges, unsupported) in [
        (ions, vec![1, -1], vec![]),
        (methane, vec![0], vec![]),
        (highlighted.as_str(), vec![0], vec![hilite]),
    ] {
        let document = parse_molfile_document(input, Default::default()).unwrap();
        assert!(document.bonds().is_empty(), "{input}");
        assert_eq!(
            document
                .atoms()
                .iter()
                .map(|atom| atom.formal_charge)
                .collect::<Vec<_>>(),
            charges
        );
        assert_eq!(document.unsupported(), unsupported);
        let structure = document.read(true).unwrap().structure;
        assert_eq!(structure.topology().molecule_count(), charges.len());
        assert_eq!(structure.topology().bond_count(), 0);
    }
}

#[test]
fn mol_v3000_writer_round_trips_supported_metadata() {
    let mut molecule = kekule_core::topology::TopologyEditor::new();
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("sdf.title").unwrap(),
            PropertyValue::String("metadata title".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("sdf.program").unwrap(),
            PropertyValue::String("metadata program".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("sdf.comment").unwrap(),
            PropertyValue::String("metadata comment".to_owned()),
        )
        .unwrap();

    let mut nitrogen = Atom::new(Element::from_symbol("N").expect("N"));
    nitrogen = nitrogen.with_formal_charge(1);
    nitrogen = nitrogen.with_radical(AtomRadical::new(1, Some(2)));
    nitrogen = nitrogen.with_atom_map(NonZeroU32::new(42));
    let n = molecule
        .add_atom(nitrogen)
        .expect("atom identifier capacity");

    let mut carbon = carbon();
    carbon = carbon.with_isotope(NonZeroU16::new(13));
    let c = molecule.add_atom(carbon).expect("atom identifier capacity");

    let mut oxygen = oxygen();
    oxygen = oxygen.with_formal_charge(-1);
    let o = molecule.add_atom(oxygen).expect("atom identifier capacity");

    molecule
        .add_bond(n, c, BondOrder::Single)
        .expect("single bond");
    molecule
        .add_bond(c, o, BondOrder::Double)
        .expect("double bond");

    let molecule = molecule.into_unchecked();
    let written = molfile::write_with(
        &molecule,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        },
    )
    .expect("V3000 should write")
    .0;
    assert_eq!(written.lines().nth(1), Some("  kekule            2D"));
    assert!(written.contains("V3000"));
    assert!(written.contains("CHG=1"));
    assert!(written.contains("MASS=13"));
    assert!(written.contains("RAD=2"));

    let reparsed = read_molfile(&written).expect("written V3000 should parse");
    assert!(reparsed
        .properties()
        .owner()
        .get(&PropertyKey::new("sdf.title").unwrap())
        .is_none());
    assert_eq!(
        reparsed
            .atom(AtomIndex::new(0))
            .expect("atom")
            .formal_charge(),
        1
    );
    assert_eq!(
        reparsed.atom(AtomIndex::new(0)).expect("atom").radical(),
        AtomRadical::new(1, Some(2))
    );
    assert_eq!(
        reparsed.atom(AtomIndex::new(0)).expect("atom").atom_map(),
        NonZeroU32::new(42)
    );
    assert_eq!(
        reparsed.atom(AtomIndex::new(1)).expect("atom").isotope(),
        NonZeroU16::new(13)
    );
    assert_eq!(reparsed.atom_count(), 3);
}

#[test]
fn mol_v3000_writer_rejects_unsupported_stereo_and_bonds() {
    let mut molecule = kekule_core::topology::TopologyEditor::new();
    let a = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    molecule.push_stereo_element_unchecked(StereoElement::new(StereoElementKind::Tetrahedral(
        TetrahedralStereo {
            center: a,
            carriers: [StereoCarrier::ImplicitHydrogen; 4],
            orientation: Some(TetrahedralOrientation::Clockwise),
        },
    )));
    let molecule = molecule.into_unchecked();
    assert!(molfile::write_with(
        &molecule,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        }
    )
    .expect_err("invalid stereo element should be rejected")
    .message()
    .contains("needs coordinates"));

    let mut molecule = kekule_core::topology::TopologyEditor::new();
    let a = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let b = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let bond = molecule.add_bond(a, b, BondOrder::Double).expect("bond");
    let left_carrier = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let right_carrier = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    molecule
        .add_bond(a, left_carrier, BondOrder::Single)
        .expect("bond");
    molecule
        .add_bond(b, right_carrier, BondOrder::Single)
        .expect("bond");
    molecule
        .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond,
                left: a,
                right: b,
                left_carrier: StereoCarrier::Atom(left_carrier),
                right_carrier: StereoCarrier::Atom(right_carrier),
                orientation: Some(DoubleBondOrientation::Together),
            },
        )))
        .expect("double-bond stereo");
    assert!(molfile::write_with(
        &molecule.snapshot().0,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        }
    )
    .expect_err("specified double-bond stereo should be rejected")
    .message()
    .contains("specified stereo"));

    let element = molecule
        .stereo_element_ids()
        .next()
        .expect("stereo element");
    molecule
        .remove_stereo_element(element)
        .expect("remove stereo element");
    molecule
        .set_order_unsettled(bond, BondOrder::Quadruple)
        .expect("bond");
    assert!(molfile::write_with(
        &molecule.snapshot().0,
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V3000,
            ..molfile::MolfileWriteOptions::default()
        }
    )
    .expect_err("quadruple should be rejected")
    .message()
    .contains("quadruple"));
}
