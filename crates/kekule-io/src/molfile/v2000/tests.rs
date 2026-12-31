use crate::molfile::parse_molfile_document;
use crate::test_fixtures::{
    carbon, molfile_failure, read_molfile, read_molfile_with_report, read_sdf_molecules,
    read_smiles, FailureStage, MolfileInterpretationTestExt,
};
use crate::{molfile, sdf};
use kekule_core::diagnostics::{DiagnosticKind, FormatStage, SourceLocation};
use kekule_core::topology::{AtomIndex, BondIndex};
use kekule_core::{
    molecule::{AtomRadical, BondOrder, ImplicitHydrogens},
    stereo::{
        DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoElement, StereoElementKind,
    },
};
use std::num::{NonZeroU16, NonZeroU32};

#[test]
fn molfile_document_reports_nonempty_content_after_m_end_as_unsupported() {
    let input = "Header title\nprogram line\ncomment line\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  END\ntrailing content\n";
    let document =
        parse_molfile_document(input, Default::default()).expect("Molfile document parses");
    assert_eq!(
        document.unsupported(),
        [molfile::MolfileUnsupported {
            content: molfile::MolfileUnsupportedContent::TrailingContent,
            location: SourceLocation::at_line(7),
        }]
    );
    let error = document
        .read(false)
        .expect_err("trailing content is not discarded");
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert_eq!(error.location(), Some(SourceLocation::at_line(7)));
    assert_eq!(
        error.message(),
        "The content after \"M  END\" is not supported."
    );
}

#[test]
fn molfile_and_sdf_documents_parse_adjacent_three_digit_counts() {
    let mut molfile_text =
        String::from("Large\nprogram\ncomment\n999999  0  0  0  0            999 V2000\n");
    for _ in 0..999 {
        molfile_text.push_str("    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n");
    }
    for atom in 1..999 {
        molfile_text.push_str(&format!("{atom:>3}{:>3}  1  0  0  0  0\n", atom + 1));
    }
    molfile_text.push_str("999  1  1  0  0  0  0\n");
    molfile_text.push_str("M  END\n");

    let document = parse_molfile_document(&molfile_text, Default::default())
        .expect("fixed-width counts parse");
    assert_eq!(document.atoms().len(), 999);
    assert_eq!(document.bonds().len(), 999);

    let sdf_text = format!("{molfile_text}$$$$\n");
    let record = sdf::read(&sdf_text, &Default::default())
        .expect("SDF delegates to fixed-width Molfile counts parsing");
    assert_eq!(record.molfile.atom_lines.len(), 999);
    assert_eq!(record.molfile.bond_lines.len(), 999);
}

#[test]
fn sdf_v2000_rejects_v3000_and_bad_endpoints() {
    let v3000 = "\
V3000
  kekule

  0  0  0  0  0  0            999 V3000
M  END
$$$$
";
    let err = read_sdf_molecules(v3000).expect_err("V3000 should fail");
    assert!(!err.to_string().is_empty());

    let bad_endpoint = "\
Bad
  kekule

  1  1  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0
  1  2  1  0  0  0  0
M  END
$$$$
";
    let err = read_sdf_molecules(bad_endpoint).expect_err("bad endpoint should fail");
    assert!(err.to_string().contains("but the atom block has"));
}

#[test]
fn v2000_malformed_structural_fields_fail_with_structured_kinds_and_lines() {
    let cases = [
            (
                "zero endpoint",
                "Bad\nkekule\n\n  1  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n  0  1  1  0  0  0  0\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::InvalidReference, Some(6)),
            ),
            (
                "non-ASCII counts",
                "Bad\nkekule\n\né  1  0  0  0  0            999 V2000\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::Syntax, Some(4)),
            ),
            (
                "non-ASCII atom",
                "Bad\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 Cé  0  0  0  0  0  0\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::Syntax, Some(5)),
            ),
            (
                "truncated atom",
                "Bad\nkekule\n\n  1  0  0  0  0  0            999 V2000\n0.0 C\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::Syntax, Some(5)),
            ),
            (
                "non-ASCII bond",
                "Bad\nkekule\n\n  1  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n  1  é  1  0\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::Syntax, Some(6)),
            ),
            (
                "count over format limit",
                "Bad\nkekule\n\n1000 0 V2000\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::InvalidValue, Some(4)),
            ),
            (
                "inconsistent counts",
                "Bad\nkekule\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::Syntax, Some(6)),
            ),
            (
                "truncated M record",
                "Bad\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  CHG  2   1   1\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::Syntax, Some(6)),
            ),
            (
                "zero M-record atom",
                "Bad\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  CHG  1   0   1\nM  END\n",
                (FailureStage::Parse, DiagnosticKind::InvalidReference, Some(6)),
            ),
        ];

    for (name, input, expected) in cases {
        let failure = std::panic::catch_unwind(|| molfile_failure(input))
            .unwrap_or_else(|_| panic!("{name} panicked"));
        assert_eq!(failure, expected, "{name}");
    }
}

#[test]
fn sdf_v2000_aromatic_source_is_localized_without_perception() {
    let input = "\
Benzene-ish
  kekule

  2  1  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0
  1  2  4  0  0  0  0
M  END
$$$$
";

    let molecules = read_sdf_molecules(input).expect("record should parse");
    let mol = &molecules[0];

    assert_eq!(
        mol.bond(BondIndex::new(0)).expect("bond exists").order(),
        BondOrder::Double
    );
}

#[test]
fn mol_v2000_preserves_coordinates_charges_isotopes_radicals_and_atom_maps() {
    let input = "\
charged radical
kekule benchmark
metadata fixture
  2  1  0  0  0  0            999 V2000
    0.1000    0.2000    0.3000 N   0  0  0  0  0  0  0  0  0  7  0  0
    1.4000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
M  CHG  1   1   1
M  ISO  1   2  13
M  RAD  1   1   2
M  END
";

    let small = read_molfile(input).expect("mol should parse");
    let atom0 = small.atom(AtomIndex::new(0)).expect("atom exists");
    let atom1 = small.atom(AtomIndex::new(1)).expect("atom exists");
    assert_eq!(atom0.formal_charge(), 1);
    assert_eq!(atom0.radical(), AtomRadical::new(1, Some(2)));
    assert_eq!(atom0.atom_map(), NonZeroU32::new(7));
    assert_eq!(atom1.isotope(), NonZeroU16::new(13));
    assert_eq!(small.atom_count(), 2);
}

#[test]
fn v2000_atom_block_charge_code_four_preserves_a_doublet_radical() {
    let input = "\
doublet
kekule

  1  0  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  4  0  0  0  0  0  0  0  0  0  0
M  END
";

    let molecule = read_molfile(input).expect("atom-block doublet radical should parse");
    let atom = molecule.atom(AtomIndex::new(0)).expect("radical atom");
    assert_eq!(atom.formal_charge(), 0);
    assert_eq!(atom.radical(), AtomRadical::new(1, Some(2)));
}

#[test]
fn v2000_charge_and_radical_properties_replace_all_legacy_values() {
    let prefix = "precedence\nkekule\n\n  3  2  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  3  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  5  0  0  0  0\n    2.0000    0.0000    0.0000 C   0  4  0  0  0  0\n  1  2  1  0\n  2  3  1  0\n";
    for (properties, expected) in [
        ("M  CHG  1   1  -1\n", [(-1, None), (0, None), (0, None)]),
        (
            "M  RAD  1   1   1\n",
            [(0, AtomRadical::new(2, Some(1))), (0, None), (0, None)],
        ),
        ("M  RAD  1   3   0\n", [(0, None); 3]),
    ] {
        let molecule = read_molfile(&format!("{prefix}{properties}M  END\n")).unwrap();
        let observed = molecule
            .atoms()
            .map(|(_, atom)| (atom.formal_charge(), atom.radical()))
            .collect::<Vec<_>>();
        assert_eq!(observed, expected, "{properties}");
    }

    let entries = [
        "M  CHG  1   1   1",
        "M  CHG  1   2  -1",
        "M  RAD  1   1   2",
        "M  RAD  1   3   3",
    ];
    for order in [[0, 1, 2, 3], [3, 2, 1, 0], [2, 0, 3, 1]] {
        let properties = order.map(|i| entries[i]).join("\n");
        let molecule = read_molfile(&format!("{prefix}{properties}\nM  END\n")).unwrap();
        let observed = molecule
            .atoms()
            .map(|(_, atom)| (atom.formal_charge(), atom.radical()))
            .collect::<Vec<_>>();
        assert_eq!(
            observed,
            [
                (1, AtomRadical::new(1, Some(2))),
                (-1, None),
                (0, AtomRadical::new(2, Some(3)))
            ],
            "{properties}"
        );
    }
}

#[test]
fn v2000_radical_codes_round_trip_exact_multiplicity() {
    for (code, expected) in [
        (1, AtomRadical::new(2, Some(1)).unwrap()),
        (2, AtomRadical::new(1, Some(2)).unwrap()),
        (3, AtomRadical::new(2, Some(3)).unwrap()),
    ] {
        let input = format!(
                "radical {code}\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  RAD  1   1   {code}\nM  END\n"
            );
        let parsed = read_molfile(&input).expect("radical record should parse");
        assert_eq!(
            parsed.atom(AtomIndex::new(0)).expect("atom").radical(),
            Some(expected)
        );

        let written = molfile::write(
            &parsed,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            },
        )
        .expect("radical record should write")
        .0;
        assert!(
            written.contains(&format!("M  RAD  1   1   {code}")),
            "written code {code}: {written}"
        );
        let reparsed = read_molfile(&written).expect("written radical record should parse");
        assert_eq!(
            reparsed.atom(AtomIndex::new(0)).expect("atom").radical(),
            Some(expected)
        );
    }
}

#[test]
fn v2000_declared_valence_defines_stereo_hydrogen_carriers() {
    // The hydrogen-count field is a query constraint, not a declaration; see
    // v2000_query_and_reaction_fields_are_unsupported_content.
    for (declaration_fields, expected_hydrogens) in [("0  0  0  0  0  4", 1)] {
        for (stereo_code, expected_specified) in [(1, true), (6, true), (4, false)] {
            let input = format!(
                "declared stereo hydrogen\nkekule\n\n  4  3  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   {declaration_fields}\n    1.0000    0.0000    0.0000 F   0  0  0  0  0  0\n   -1.0000    0.0000    0.0000 Cl  0  0  0  0  0  0\n    0.0000    1.0000    0.0000 Br  0  0  0  0  0  0\n  1  2  1  {stereo_code}  0  0  0\n  1  3  1  0  0  0  0\n  1  4  1  0  0  0  0\nM  END\n"
            );

            let document =
                parse_molfile_document(&input, Default::default()).expect("source syntax parses");
            let interpreted = document.read(false).expect("source declaration interprets");
            assert_eq!(interpreted.created_stereo_elements.len(), 1);
            let written = molfile::write(
                &interpreted.structure,
                molfile::MolfileWriteOptions {
                    version: molfile::MolfileWriteVersion::V2000,
                    ..molfile::MolfileWriteOptions::default()
                },
            )
            .expect("canonical stereo should project with its drawing")
            .0;
            let molecule = interpreted.into_molecule();
            let center = molecule.atom(AtomIndex::new(0)).expect("stereo center");
            assert_eq!(
                center.hydrogens(),
                ImplicitHydrogens::Fixed(expected_hydrogens)
            );
            assert_eq!(molecule.stereo_elements().count(), 1);
            assert_eq!(
                molecule
                    .stereo_elements()
                    .next()
                    .expect("canonical stereo element")
                    .1
                    .is_specified(),
                expected_specified
            );

            let (reparsed, report) =
                read_molfile_with_report(&written).expect("projected stereo should re-interpret");
            assert_eq!(report.created_stereo_elements.len(), 1);
            assert_eq!(reparsed.stereo_elements().count(), 1);
            assert_eq!(
                reparsed
                    .atom(AtomIndex::new(0))
                    .expect("reparsed center")
                    .hydrogens(),
                ImplicitHydrogens::Fixed(expected_hydrogens)
            );
            assert_eq!(
                reparsed
                    .stereo_elements()
                    .next()
                    .expect("reparsed canonical stereo element")
                    .1
                    .is_specified(),
                expected_specified
            );
        }
    }

    let undeclared = "undeclared hydrogen policy\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  END\n";
    let molecule = read_molfile(undeclared).expect("undeclared V2000 atom interprets");
    assert_eq!(
        molecule
            .atom(AtomIndex::new(0))
            .expect("carbon")
            .hydrogens(),
        ImplicitHydrogens::Inferred
    );
}

#[test]
fn molfile_and_sdf_parse_supported_syntax_before_chemistry_interpretation() {
    let molfile_source = "unknown element\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 Xx  0  0  0  0  0  0\nM  END\n";
    let document = parse_molfile_document(molfile_source, Default::default())
        .expect("a syntactically valid atom record should parse independently");
    assert!(document
        .read(false)
        .expect_err("unsupported core elements belong to interpretation")
        .message()
        .contains("is unknown"));

    let sdf_source = format!("{molfile_source}$$$$\n");
    let error = sdf::read(&sdf_source, &Default::default())
        .expect_err("SDF delegates chemistry interpretation to Molfile");
    assert_eq!(
        error.stage(),
        FormatStage::Interpret,
        "SDF record structure should parse independently"
    );
    assert_eq!(error.record(), Some(1));
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue);
    assert_eq!(error.location(), Some(SourceLocation::at_line(5)));
    assert_eq!(error.message(), "Element symbol \"Xx\" is unknown.");
}

#[test]
fn v2000_rejects_unsupported_stereo_and_bond_representations() {
    for bond_line in ["  1  2  1  3  0  0  0", "  1  2  2  4  0  0  0"] {
        let input = format!(
                "bad stereo\nkekule\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0\n{bond_line}\nM  END\n"
            );
        assert!(read_molfile(&input).is_err());
    }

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
                orientation: Some(DoubleBondOrientation::Opposite),
            },
        )))
        .expect("double-bond stereo");
    let mut molecule = molecule.into_unchecked();
    assert!(molfile::write(
        &molecule,
        molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        }
    )
    .expect_err("specified double-bond stereo should be rejected")
    .message()
    .contains("Molfile stereo needs coordinates"));

    let element = molecule
        .stereo_element_ids()
        .next()
        .expect("stereo element");
    crate::test_fixtures::edit(&mut molecule, |editor| {
        editor
            .remove_stereo_element(element)
            .expect("remove stereo element");
    });
    crate::test_fixtures::edit(&mut molecule, |editor| {
        editor
            .set_order_unsettled(bond, BondOrder::Quadruple)
            .expect("bond");
    });
    assert!(molfile::write(
        &molecule,
        molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        }
    )
    .expect_err("quadruple bond should be rejected")
    .message()
    .contains("quadruple"));
}

/// A V2000 CTAB of the given atom lines (symbol and fields after the
/// coordinates), bond lines and property lines.
fn v2000_ctab(atoms: &[&str], bonds: &[&str], properties: &[&str]) -> String {
    let mut source = format!(
        "audit\nkekule\n\n{:>3}{:>3}  0  0  0  0            999 V2000\n",
        atoms.len(),
        bonds.len()
    );
    for atom in atoms {
        source.push_str(&format!("    0.0000    0.0000    0.0000 {atom}\n"));
    }
    for line in bonds.iter().chain(properties) {
        source.push_str(line);
        source.push('\n');
    }
    source + "M  END\n"
}

#[test]
fn v2000_atom_fields_are_read_from_their_ctfile_columns() {
    // A three-digit atom map fills its column and touches the field before it.
    for atom_map in [1, 99, 100, 999] {
        let molecule = read_smiles(&format!("[CH4:{atom_map}]")).unwrap();
        let written = molfile::write(
            &molecule,
            molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V2000,
                ..molfile::MolfileWriteOptions::default()
            },
        )
        .unwrap()
        .0;
        let document = parse_molfile_document(&written, Default::default()).unwrap();
        assert_eq!(document.atoms()[0].atom_map, Some(atom_map), "{written}");
        let reread = document.read(false).unwrap();
        let (_, atom) = reread.structure.topology().atoms().next().unwrap();
        assert_eq!(atom.atom_map(), NonZeroU32::new(atom_map));
    }
}

#[test]
fn v2000_query_and_reaction_fields_are_unsupported_content() {
    use molfile::MolfileUnsupportedContent::{AtomField, BondField};
    // Per the BIOVIA CTfile Formats specification (2020), a nonzero
    // hydrogen-count code is the query "at least code - 1 hydrogens", never a
    // fixed molecular count.
    for (atoms, bonds, expected) in [
        (
            ["C   0  0  0  3  0  0  0  0  0  0  0  0"].as_slice(),
            [].as_slice(),
            (
                AtomField {
                    atom: 0,
                    field: "hydrogen count".to_owned(),
                },
                5,
            ),
        ),
        (
            &["C   0  0  0  1  0  0  0  0  0  0  0  0"],
            &[],
            (
                AtomField {
                    atom: 0,
                    field: "hydrogen count".to_owned(),
                },
                5,
            ),
        ),
        (
            &["C   0  0  0  0  1  0  0  0  0  0  0  0"],
            &[],
            (
                AtomField {
                    atom: 0,
                    field: "stereo care".to_owned(),
                },
                5,
            ),
        ),
        (
            &["C   0  0  0  0  0  0  1  0  0  0  0  0"],
            &[],
            (
                AtomField {
                    atom: 0,
                    field: "H0 designator".to_owned(),
                },
                5,
            ),
        ),
        (
            &["C   0  0  0  0  0  0  0  0  0  0  1  0"],
            &[],
            (
                AtomField {
                    atom: 0,
                    field: "inversion/retention".to_owned(),
                },
                5,
            ),
        ),
        (
            &["C   0  0  0  0  0  0  0  0  0  0  0  2"],
            &[],
            (
                AtomField {
                    atom: 0,
                    field: "exact change".to_owned(),
                },
                5,
            ),
        ),
        (
            &["C   0  0", "C   0  0"],
            &["  1  2  1  0  0  1  0"],
            (
                BondField {
                    bond: 0,
                    field: "topology".to_owned(),
                },
                7,
            ),
        ),
        (
            &["C   0  0", "C   0  0"],
            &["  1  2  1  0  0  0  4"],
            (
                BondField {
                    bond: 0,
                    field: "reacting center".to_owned(),
                },
                7,
            ),
        ),
    ] {
        let document =
            parse_molfile_document(&v2000_ctab(atoms, bonds, &[]), Default::default()).unwrap();
        let unsupported = [molfile::MolfileUnsupported {
            content: expected.0,
            location: SourceLocation::at_line(expected.1),
        }];
        assert_eq!(document.unsupported(), unsupported);
        assert_eq!(
            document.read(false).unwrap_err().kind(),
            DiagnosticKind::Unsupported
        );
        let interpretation = document.read(true).unwrap();
        assert_eq!(interpretation.omitted, unsupported);
        let molecule = interpretation.structure.topology();
        assert_eq!(
            molecule
                .atoms()
                .map(|(_, atom)| atom.hydrogens())
                .collect::<Vec<_>>(),
            vec![ImplicitHydrogens::Inferred; atoms.len()]
        );
    }
}

#[test]
fn v2000_mass_difference_sets_the_isotope_unless_m_iso_replaces_it() {
    // RDKit 2026.03.3 reads the first three rows as 13C, 2H and 80Br: the
    // legacy offset counts from the most abundant isotope, which for Br (79)
    // differs from the rounded standard atomic weight (80).
    for (atoms, properties, expected) in [
        (["C   1  0  0  0  0  0"].as_slice(), [].as_slice(), Ok(vec![Some(13)])),
        (&["H   1  0  0  0  0  0"], &[], Ok(vec![Some(2)])),
        (&["Br  1  0  0  0  0  0"], &[], Ok(vec![Some(80)])),
        (&["C   1  0  0  0  0  0"], &["M  ISO  1   1  14"], Ok(vec![Some(14)])),
        (
            &["C   1  0  0  0  0  0", "O   0  0  0  0  0  0"],
            &["M  ISO  1   2  18"],
            Ok(vec![None, Some(18)]),
        ),
        (
            &["Tc  1  0  0  0  0  0"],
            &[],
            Err((
                DiagnosticKind::Unsupported,
                "Element Tc has no reference mass for a V2000 mass difference. Declare the mass number with an \"M  ISO\" line.",
            )),
        ),
        (
            &["H  -1  0  0  0  0  0"],
            &[],
            Err((
                DiagnosticKind::InvalidValue,
                "Mass difference -1 gives no valid mass number for H.",
            )),
        ),
    ] {
        let source = v2000_ctab(atoms, &[], properties);
        let document = parse_molfile_document(&source, Default::default()).unwrap();
        let result = document.read(false)
            .map(|interpretation| {
                interpretation
                    .structure
                    .topology()
                    .atoms()
                    .map(|(_, atom)| atom.isotope().map(std::num::NonZero::get))
                    .collect::<Vec<_>>()
            })
            .map_err(|error| (error.kind(), error.message().to_owned()));
        assert_eq!(
            result,
            expected.map_err(|(kind, message)| (kind, message.to_owned())),
            "{source}"
        );
    }
    let error = molfile::read(
        &v2000_ctab(&["C   5  0  0  0  0  0"], &[], &[]),
        &Default::default(),
    )
    .unwrap_err();
    assert_eq!(
        (error.kind(), error.message()),
        (
            DiagnosticKind::InvalidValue,
            "The mass difference 5 of atom 1 is outside -3 to 4."
        )
    );
}
