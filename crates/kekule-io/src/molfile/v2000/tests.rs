use crate::molfile::parse_molfile_document;
use crate::test_fixtures::{
    read_molfile, read_molfile_with_report, read_smiles, MolfileInterpretationTestExt,
};
use crate::{molfile, sdf};
use kekule_core::diagnostics::{DiagnosticKind, FormatStage, SourceLocation};
use kekule_core::molecule::ImplicitHydrogens;
use kekule_core::topology::AtomIndex;
use std::num::NonZeroU32;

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
    let record =
        sdf::read_record(&sdf_text).expect("SDF delegates to fixed-width Molfile counts parsing");
    assert_eq!(record.molfile.atom_lines.len(), 999);
    assert_eq!(record.molfile.bond_lines.len(), 999);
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
            let written = molfile::write_with(
                &interpreted.structure,
                &molfile::MolfileWriteOptions {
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
    let error = sdf::read_record(&sdf_source)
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
        let written = molfile::write_with(
            &molecule,
            &molfile::MolfileWriteOptions {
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
    let error = molfile::read_record(&v2000_ctab(&["C   5  0  0  0  0  0"], &[], &[])).unwrap_err();
    assert_eq!(
        (error.kind(), error.message()),
        (
            DiagnosticKind::InvalidValue,
            "The mass difference 5 of atom 1 is outside -3 to 4."
        )
    );
}
