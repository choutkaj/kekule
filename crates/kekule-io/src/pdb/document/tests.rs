use super::*;

#[test]
fn hybrid36_continues_the_decimal_range() {
    for (field, width, value) in [
        ("99999", 5, 99_999),
        ("A0000", 5, 100_000),
        ("A0001", 5, 100_001),
        ("ZZZZZ", 5, 100_000 + 26 * 36i64.pow(4) - 1),
        ("a0000", 5, 100_000 + 26 * 36i64.pow(4)),
        ("zzzzz", 5, 87_440_031),
        ("9999", 4, 9_999),
        ("A000", 4, 10_000),
        ("  -1", 4, -1),
    ] {
        assert_eq!(hybrid36(field, width), Ok(Some(value)), "{field}");
    }
    assert_eq!(hybrid36("    ", 4), Ok(None));
    for invalid in ["A0a0", " A00", "1A00", "!000"] {
        assert_eq!(hybrid36(invalid, 4), Err(()), "{invalid}");
    }
}

#[test]
fn vmd_hexadecimal_numbers_need_the_sequence_to_prove_them() {
    let mut serials = Numbering::default();
    let mut read = |field: &str| serials.decode(field, 5);
    assert_eq!(read("99999"), Ok((Some(99_999), false)));
    // Hexadecimal 186a0 is 100,000, one past the decimal range.
    assert_eq!(read("186a0"), Ok((Some(100_000), true)));
    // All digits, yet hexadecimal while the sequence continues.
    assert_eq!(read("18700"), Ok((Some(100_096), false)));
    // A number below the last ends hexadecimal numbering.
    assert_eq!(read("00001"), Ok((Some(1), false)));
    assert_eq!(read("00002"), Ok((Some(2), false)));

    // Without a decimal predecessor, lowercase letters are hybrid-36.
    let mut serials = Numbering::default();
    assert_eq!(
        serials.decode("a0000", 5),
        Ok((Some(100_000 + 26 * 36i64.pow(4)), false))
    );
    assert_eq!(vmd_hexadecimal("0ffff", 5), None);
}

#[test]
fn records_parse_by_fixed_columns() {
    let text = [
        "HEADER    HYDROLASE                               01-JAN-00   1ABC              ",
        "REMARK   2 RESOLUTION.    1.50 ANGSTROMS.",
        "ATOM      1  N  AGLY A  -1A     -1.250   2.500  30.125  0.60 15.25      SEGA N1+",
        "HETATMA0000 FE   HEM B9999      10.000  -0.500   1.000  1.00 20.00          FE  ",
        "HETATM    3  O   HOH WA000       1.000   2.000   3.000",
        "TER       4      HEM B9999",
        "LINK        FE   HEM B9999                 NE2 HIS A  93     1555   2555  2.09",
        "SSBOND   1 CYS A    6    CYS A  127                          1555   1555  2.03",
        "CONECT    1A0000    3    3",
        "CONECT    3    1",
        "MASTER        0    0    0    0    0    0    0    0    3    1    2    0",
        // The unit cell of 1AKE.
        "CRYST1   73.200   79.800   85.000  90.00  90.00  90.00 P 21 2 21     8          ",
    ]
    .join("\r\n")
        + "\rEND\r\n";
    let document = crate::pdb::parse_str(&text, Default::default()).unwrap();
    assert_eq!(document.id_code(), Some("1ABC"));
    assert!(document.models.is_empty());

    let atoms = document.atoms();
    assert_eq!(atoms.len(), 3);
    let first = &atoms[0];
    assert_eq!(first.kind(), PdbAtomKind::Atom);
    assert_eq!(first.serial(), Some(1));
    assert_eq!(first.name(), "N");
    assert_eq!(first.name_field(), " N  ");
    assert_eq!(first.alternate_location(), Some('A'));
    assert_eq!(first.residue_name(), "GLY");
    assert_eq!(first.chain_id(), Some('A'));
    assert_eq!(first.residue_sequence(), -1);
    assert_eq!(first.insertion_code(), Some('A'));
    assert_eq!(
        [first.position().x, first.position().y, first.position().z],
        [-1.25, 2.5, 30.125]
    );
    assert_eq!(first.occupancy(), Some(0.6));
    assert_eq!(first.temperature_factor(), Some(15.25));
    assert_eq!(first.segment_id(), Some("SEGA"));
    assert_eq!(first.element(), Some("N"));
    assert_eq!(first.formal_charge(), Some(1));
    assert_eq!(first.model(), None);
    assert_eq!(first.location(), SourceLocation::at_line(3));

    // Hybrid-36 numbers continue past the decimal columns.
    let iron = &atoms[1];
    assert_eq!(iron.kind(), PdbAtomKind::Hetatm);
    assert_eq!(iron.serial(), Some(100_000));
    assert_eq!(iron.name_field(), "FE  ");
    assert_eq!(iron.residue_sequence(), 9999);
    assert_eq!(iron.element(), Some("FE"));
    assert_eq!(iron.formal_charge(), None);
    let water = &atoms[2];
    assert_eq!(water.residue_sequence(), 10_000);
    assert_eq!(water.chain_id(), Some('W'));
    assert_eq!(
        (
            water.occupancy(),
            water.temperature_factor(),
            water.element()
        ),
        (None, None, None)
    );

    let [ter] = document.ter_records() else {
        panic!("one TER record");
    };
    assert_eq!(
        (
            ter.serial,
            ter.residue_name.as_deref(),
            ter.chain_id,
            ter.residue_sequence
        ),
        (Some(4), Some("HEM"), Some('B'), Some(9999))
    );
    assert_eq!(ter.preceding_atoms(), 3);

    let [link] = document.link_records() else {
        panic!("one LINK record");
    };
    let [iron, histidine] = link.partners();
    assert_eq!(
        (
            iron.atom_name(),
            iron.residue_name(),
            iron.chain_id(),
            iron.residue_sequence(),
            iron.symmetry()
        ),
        (Some("FE"), "HEM", Some('B'), 9999, Some("1555"))
    );
    assert_eq!(
        (
            histidine.atom_name(),
            histidine.residue_name(),
            histidine.chain_id(),
            histidine.residue_sequence(),
            histidine.symmetry()
        ),
        (Some("NE2"), "HIS", Some('A'), 93, Some("2555"))
    );
    assert_eq!(link.distance, Some(2.09));

    let [disulfide] = document.ssbond_records() else {
        panic!("one SSBOND record");
    };
    assert_eq!(disulfide.serial(), Some(1));
    let [left, right] = disulfide.partners();
    assert_eq!(
        (
            left.atom_name(),
            left.residue_name(),
            left.chain_id(),
            left.residue_sequence()
        ),
        (None, "CYS", Some('A'), 6)
    );
    assert_eq!(right.residue_sequence(), 127);
    assert_eq!(disulfide.distance, Some(2.03));

    let conect = document.conect_records();
    assert_eq!(conect.len(), 2);
    assert_eq!(conect[0].serial(), 1);
    assert_eq!(conect[0].bonded(), &[100_000, 3, 3]);
    assert_eq!(conect[1].location, SourceLocation::at_line(10));

    let other = document
        .other_records()
        .iter()
        .map(|record| (record.name(), record.location.line()))
        .collect::<Vec<_>>();
    assert_eq!(other, [("HEADER", 1), ("REMARK", 2), ("MASTER", 11)]);

    let cryst1 = document.cryst1().unwrap();
    assert_eq!(cryst1.lengths(), [Some(73.2), Some(79.8), Some(85.0)]);
    assert_eq!(cryst1.angles(), [Some(90.0); 3]);
    assert_eq!(cryst1.space_group(), Some("P 21 2 21"));
    assert_eq!(cryst1.z, Some(8));
    assert_eq!(cryst1.location(), SourceLocation::at_line(12));
}

/// The document of `lines` and an `END` record.
fn document(lines: &[String]) -> PdbDocument {
    let text = lines.join("\n") + "\nEND\n";
    crate::pdb::parse_str(&text, Default::default()).unwrap()
}

#[test]
fn coordinate_models_keep_their_serials() {
    let atom = "HETATM    1  O   HOH W   1       0.000   0.000   0.000  1.00 20.00           O";
    let models = document(&[
        "MODEL        1".to_owned(),
        atom.to_owned(),
        "ENDMDL".to_owned(),
        "MODEL        2".to_owned(),
        atom.to_owned(),
        "ENDMDL".to_owned(),
    ])
    .models;
    let serials = models.iter().map(|model| model.serial).collect::<Vec<_>>();
    assert_eq!(serials, [1, 2]);
}

#[test]
fn unread_records_are_kept_verbatim() {
    let text = include_str!("../../../../kekule/tests/fixtures/pdb/1IRO.pdb");
    let document = crate::pdb::parse_str(text, Default::default()).unwrap();
    let remarks = document
        .other_records()
        .iter()
        .filter(|record| record.text().starts_with("REMARK 350"))
        .count();
    assert_eq!(
        remarks,
        text.lines()
            .filter(|line| line.starts_with("REMARK 350"))
            .count()
    );
}

#[test]
fn charge_columns_read_explicit_zeros_and_unsigned_digits() {
    let charged = |charge: &str| {
        document(&[format!(
            "HETATM    1  N   LIG A   1       0.000   0.000   0.000  1.00 20.00           N{charge}"
        )])
        .atoms()[0]
            .formal_charge()
    };
    for zero in ["0", " 0", "0+", "0-"] {
        assert_eq!(charged(zero), Some(0), "{zero:?}");
    }
    assert_eq!(charged("1"), Some(1));
    assert_eq!(charged("1+"), Some(1));
    assert_eq!(charged(""), None);
}

#[test]
fn vmd_hexadecimal_numbers_continue_the_decimal_range() {
    let water = |serial: &str, sequence: &str, x: f64| {
        format!(
            "HETATM{serial:>5}  O   HOH W{sequence:>4}    {x:>8.3}   0.000   0.000  1.00 20.00           O"
        )
    };
    let document = document(&[
        water("99998", "9998", 0.0),
        water("99999", "9999", 3.0),
        water("186a0", "2710", 6.0),
        water("186a1", "2711", 9.0),
    ]);
    let serials = document
        .atoms()
        .iter()
        .map(|atom| atom.serial())
        .collect::<Vec<_>>();
    assert_eq!(
        serials,
        [Some(99_998), Some(99_999), Some(100_000), Some(100_001)]
    );
    let numbers = document
        .atoms()
        .iter()
        .map(|atom| atom.residue_sequence())
        .collect::<Vec<_>>();
    assert_eq!(numbers, [9998, 9999, 10_000, 10_001]);
}
