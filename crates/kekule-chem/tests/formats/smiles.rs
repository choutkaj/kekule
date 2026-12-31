//! SMILES interpretation: CXSMILES radicals and fields, grammar errors,
//! source aromaticity and bracket radicals.

use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_core::diagnostics::{DiagnosticKind, FormatError, FormatStage, SourceLocation};
use kekule_core::molecule::AtomRadical;
use kekule_core::topology::AtomIndex;

use crate::support::read_smiles;

fn byte_offset(error: &FormatError) -> usize {
    error
        .location()
        .and_then(|location| location.column())
        .expect("SMILES failures carry a byte column")
        - 1
}

#[test]
fn cxsmiles_radicals_preserve_electron_occupancy_and_explicit_spin() {
    for (code, electrons, spin) in [
        (1, 1, None),
        (2, 2, None),
        (3, 2, Some(1)),
        (4, 2, Some(3)),
        (5, 3, None),
        (6, 3, Some(2)),
        (7, 3, Some(4)),
    ] {
        for base in ["C".to_owned(), format!("[CH{}]", 4 - electrons)] {
            let source = format!("{base} |^{code}:0| radical");
            let interpretation = smiles::read(&source, &Default::default()).unwrap();
            assert!(interpretation.omitted_cx_fields.is_empty());
            let molecule = interpretation.topology;
            let atom = molecule.atom(AtomIndex::new(0)).unwrap();
            assert_eq!(
                atom.radical(),
                AtomRadical::new(electrons, spin),
                "{source}"
            );
            let perception = Perception::of(&molecule).unwrap();
            assert_eq!(
                molecule
                    .atom(AtomIndex::new(0))
                    .unwrap()
                    .hydrogens()
                    .represented_count()
                    + perception
                        .valence()
                        .and_then(|valence| valence.inferred_hydrogen_count(AtomIndex::new(0)))
                        .unwrap(),
                4 - electrons
            );
        }
    }
    let source = "C(.O)N |^1:2,^2:1|";
    let interpreted = smiles::read(source, &Default::default()).unwrap();
    let topology = &interpreted.topology;
    assert_eq!(
        topology.atom(AtomIndex::new(2)).unwrap().radical(),
        AtomRadical::new(1, None)
    );
    assert_eq!(
        topology.atom(AtomIndex::new(1)).unwrap().radical(),
        AtomRadical::new(2, None)
    );
    assert_eq!(topology.atom(AtomIndex::new(0)).unwrap().radical(), None);
}

#[test]
fn cxsmiles_rejects_ambiguous_invalid_and_unsupported_chemical_fields() {
    use DiagnosticKind::*;
    use FormatStage::{Interpret, Parse};

    // Field text starts at byte 14 of `F[C@H](Cl)Br |...|`.
    for (fields, stage, kind, offset) in [
        ("^0:1", Parse, InvalidValue, 15),
        ("^8:1", Parse, InvalidValue, 15),
        ("^1:", Parse, Syntax, 17),
        ("^1:4", Interpret, InvalidReference, 14),
        ("^1:-1", Parse, Syntax, 17),
        ("^1:1,1", Interpret, Inconsistent, 14),
        ("^1:1,^2:1", Interpret, Inconsistent, 19),
        ("a:1,1", Interpret, Inconsistent, 14),
        ("a:1,&2:1", Interpret, Inconsistent, 18),
        ("a:0", Interpret, Chemistry, 14),
        ("&:1", Parse, Syntax, 15),
        ("&999999999999999999999999999999:1", Parse, InvalidValue, 15),
        ("&1:1,", Parse, Syntax, 19),
        ("&1:1,,r", Parse, Syntax, 19),
        ("r,r", Interpret, Inconsistent, 16),
        ("r:0", Interpret, Unsupported, 14),
        ("&1:1,unknown:0", Interpret, Unsupported, 19),
        ("w:0.0", Interpret, Unsupported, 14),
        ("C:0.0", Interpret, Unsupported, 14),
        ("(0,0,0)", Interpret, Unsupported, 14),
    ] {
        let source = format!("F[C@H](Cl)Br |{fields}|");
        let error = smiles::read(&source, &Default::default()).unwrap_err();
        assert_eq!(
            (error.stage(), error.kind(), byte_offset(&error)),
            (stage, kind, offset),
            "{source}: {error}"
        );
        if error.stage() == Interpret {
            assert!(error.message().contains("CXSMILES"), "{source}: {error}");
        }
    }
}

#[test]
fn malformed_smiles_grammar_is_rejected_by_the_document_parser() {
    for (input, kind, offset) in [
        ("C(", DiagnosticKind::Syntax, 2),
        ("C1", DiagnosticKind::Syntax, 2),
        ("C%1", DiagnosticKind::Syntax, 1),
        ("C%a1", DiagnosticKind::Syntax, 1),
        ("C=", DiagnosticKind::Syntax, 1),
        ("=C", DiagnosticKind::Syntax, 0),
        ("C..C", DiagnosticKind::Syntax, 2),
        ("C=1CCCCC-1", DiagnosticKind::Inconsistent, 9),
        ("[]", DiagnosticKind::Syntax, 0),
        ("[13]", DiagnosticKind::Syntax, 0),
        ("[é]", DiagnosticKind::Syntax, 0),
        ("[C@@@H]", DiagnosticKind::Unsupported, 4),
        ("[C/]", DiagnosticKind::Unsupported, 2),
        ("[*]", DiagnosticKind::Syntax, 1),
        ("[C+999]", DiagnosticKind::InvalidValue, 6),
        ("[C:]", DiagnosticKind::Syntax, 3),
        ("[Clx]", DiagnosticKind::Unsupported, 3),
        ("[si]1ccccc1", DiagnosticKind::Unsupported, 2),
        ("Cé", DiagnosticKind::Syntax, 1),
    ] {
        let parsed = std::panic::catch_unwind(|| smiles::read(input, &Default::default()))
            .unwrap_or_else(|_| panic!("`{input}` panicked"));
        let error = parsed.expect_err("malformed SMILES must fail document parsing");
        assert_eq!(error.stage(), FormatStage::Parse, "{input}: {error}");
        assert_eq!(
            (error.kind(), byte_offset(&error)),
            (kind, offset),
            "{input}: {error}"
        );
        assert_eq!(
            error.location(),
            Some(SourceLocation::at_column(1, offset + 1))
        );
    }
    assert_eq!(
        smiles::read("C(", &Default::default())
            .unwrap_err()
            .to_string(),
        "Cannot parse the SMILES input at line 1, column 3. A branch is not closed."
    );
}

#[test]
fn smiles_interpretation_rejects_inconsistent_source_aromaticity() {
    let cases = [
        ("c", 0, "The aromatic atom has no aromatic bond."),
        ("c-C", 0, "The aromatic atom has no aromatic bond."),
        ("c-c", 0, "The aromatic atom has no aromatic bond."),
        ("c=C", 0, "The aromatic atom has no aromatic bond."),
        (
            "C:C",
            1,
            "The aromatic bond joins an atom that is not aromatic.",
        ),
        (
            "c:C",
            1,
            "The aromatic bond joins an atom that is not aromatic.",
        ),
        (
            "C:c",
            1,
            "The aromatic bond joins an atom that is not aromatic.",
        ),
    ];

    for (source, offset, message) in cases {
        let error = match smiles::read(source, &Default::default()) {
            Ok(_) => panic!("inconsistent source aromaticity should fail: {source}"),
            Err(error) => error,
        };
        assert_eq!(
            error.stage(),
            FormatStage::Interpret,
            "source syntax should parse: {source}"
        );

        assert_eq!(byte_offset(&error), offset, "{source}: {error}");
        assert_eq!(error.message(), message, "{source}: {error}");
    }
}

#[test]
fn bracket_atoms_interpret_radical_electrons_without_asserting_spin() {
    for (smiles, atom_index, electrons) in [
        ("[C]", 0, 4),
        ("[C]C", 0, 3),
        ("C=[C]", 1, 2),
        ("C#[C]", 1, 1),
        ("[N]", 0, 3),
        ("[O]", 0, 2),
        ("[c]1ccccc1", 0, 1),
        ("[CH4]", 0, 0),
        ("[NH4+]", 0, 0),
        ("[CH2-]", 0, 1),
        ("[Co]", 0, 1),
        ("[Co+]", 0, 0),
        ("[Co]C", 0, 0),
        ("[H]", 0, 1),
        ("[He]", 0, 0),
        ("[BH2]", 0, 1),
        ("[BH4-]", 0, 0),
        ("[F]", 0, 1),
        ("[Cl]", 0, 1),
        ("[PH4]", 0, 1),
        ("[SH3]", 0, 1),
        ("[SH]", 0, 1),
        ("[Na+]", 0, 0),
        ("[CoH]", 0, 1),
        ("[Co+127]", 0, 0),
        ("[C+127]", 0, 131),
        ("[C-128]", 0, 0),
    ] {
        let molecule = read_smiles(smiles).expect("bracket SMILES should interpret");
        assert_eq!(
            molecule
                .atom(AtomIndex::new(atom_index))
                .expect("bracket atom")
                .radical(),
            AtomRadical::new(electrons, None),
            "{smiles}"
        );
    }

    let error = smiles::read("[Xx]", &Default::default())
        .expect_err("unsupported core element belongs to interpretation");
    assert_eq!(
        error.stage(),
        FormatStage::Interpret,
        "element spelling is valid syntax"
    );
    assert!(error.message().contains("is unknown"));
}
