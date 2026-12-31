use super::*;
use crate::molfile;

#[test]
fn molfile_documents_decode_atoms_bonds_and_stereo_groups() {
    use {
        MolfileAtomParity as Parity, MolfileBondOrder as Order, MolfileBondStereo as Stereo,
        MolfileRadical as Radical,
    };
    type AtomFields = (
        String,
        [f64; 3],
        i32,
        Option<u16>,
        Option<Radical>,
        Option<u8>,
        Option<u32>,
        Option<Parity>,
        usize,
    );
    fn atoms(document: &MolfileDocument) -> Vec<AtomFields> {
        document
            .atoms()
            .iter()
            .map(|atom| {
                let position = atom.position;
                (
                    atom.symbol.clone(),
                    [position.x, position.y, position.z],
                    atom.formal_charge,
                    atom.isotope,
                    atom.radical,
                    atom.valence,
                    atom.atom_map,
                    atom.parity,
                    atom.location.line(),
                )
            })
            .collect()
    }
    fn bonds(document: &MolfileDocument) -> Vec<([usize; 2], Order, Option<Stereo>, usize)> {
        document
            .bonds()
            .iter()
            .map(|bond| (bond.atoms, bond.order, bond.stereo, bond.location.line()))
            .collect()
    }

    // Codes decoded per the BIOVIA CTfile Formats specification (2020):
    // charge code 3 is +1 and 4 a doublet radical.
    let v2000 = parse_molfile_document(
        "typed\nkekule\n\n  3  2  0  0  1  0            999 V2000\n    0.0000    0.0000    0.0000 N   0  3  0  0  0  0  0  0  0  0  0  0\n    1.5000    0.0000    0.0000 C   0  0  0  0  0  4  0  0  0  7  0  0\n    2.0000    1.0000    0.0000 O   0  4  0  0  0  0  0  0  0  0  0  0\n  1  2  1  1  0  0  0\n  2  3  2  0  0  0  0\nM  ISO  1   1  15\nM  END\n",
        Default::default(),
    )
    .unwrap();
    assert_eq!(v2000.version(), molfile::MolfileVersion::V2000);
    assert_eq!(v2000.title(), "typed");
    assert!(v2000.chiral_flag());
    let expected: [AtomFields; 3] = [
        (
            "N".to_owned(),
            [0.0, 0.0, 0.0],
            1,
            Some(15),
            None,
            None,
            None,
            None,
            5,
        ),
        (
            "C".to_owned(),
            [1.5, 0.0, 0.0],
            0,
            None,
            None,
            Some(4),
            Some(7),
            None,
            6,
        ),
        (
            "O".to_owned(),
            [2.0, 1.0, 0.0],
            0,
            None,
            Some(Radical::Doublet),
            None,
            None,
            None,
            7,
        ),
    ];
    assert_eq!(atoms(&v2000), expected);
    assert_eq!(
        bonds(&v2000),
        [
            ([0, 1], Order::Single, Some(Stereo::Up), 8),
            ([1, 2], Order::Double, None, 9),
        ]
    );
    assert!(v2000.stereo_groups().is_empty());
    assert!(v2000.unsupported().is_empty());

    // A continued logical line is located at its first physical line.
    let v3000 = parse_molfile_document(
        "typed\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 3 2 0 0 1\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0 CFG=2 MASS=13\nM  V30 2 N 1.5 0 0 3 CHG=1 -\nM  V30 VAL=4\nM  V30 3 O -1 0.5 0 0 RAD=2\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2 CFG=3\nM  V30 2 1 1 3\nM  V30 END BOND\nM  V30 BEGIN COLLECTION\nM  V30 MDLV30/STERAC2 ATOMS=(1 1)\nM  V30 END COLLECTION\nM  V30 END CTAB\nM  END\n",
        Default::default(),
    )
    .unwrap();
    assert_eq!(v3000.version(), molfile::MolfileVersion::V3000);
    assert!(v3000.chiral_flag());
    let expected: [AtomFields; 3] = [
        (
            "C".to_owned(),
            [0.0, 0.0, 0.0],
            0,
            Some(13),
            None,
            None,
            None,
            Some(Parity::Even),
            8,
        ),
        (
            "N".to_owned(),
            [1.5, 0.0, 0.0],
            1,
            None,
            None,
            Some(4),
            Some(3),
            None,
            9,
        ),
        (
            "O".to_owned(),
            [-1.0, 0.5, 0.0],
            0,
            None,
            Some(Radical::Doublet),
            None,
            None,
            None,
            11,
        ),
    ];
    assert_eq!(atoms(&v3000), expected);
    assert_eq!(
        bonds(&v3000),
        [
            ([0, 1], Order::Single, Some(Stereo::Down), 14),
            ([0, 2], Order::Single, None, 15),
        ]
    );
    let [group] = v3000.stereo_groups() else {
        panic!("one stereo group");
    };
    assert_eq!(group.kind, MolfileStereoGroupKind::And(2));
    assert_eq!(group.atoms, [0]);
    assert_eq!(group.location, SourceLocation::at_line(18));
}

#[test]
fn record_locations_count_lines_of_the_original_input() {
    let unknown = "unknown\nkekule\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.0000    0.0000    0.0000 Xx  0  0  0  0  0  0\n  1  2  1  0  0  0  0\nM  END\n";
    let first = "first\nkekule\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\nM  END\n$$$$\n";
    let lf = format!("{first}{unknown}$$$$\n");
    // The unknown element of the second record fails at its atom line; the
    // same record with a known element reads with its atom and bond lines.
    let known = lf.replace("Xx", "O ");
    for (unknown, known) in [
        (lf.clone(), known.clone()),
        (lf.replace('\n', "\r\n"), known.replace('\n', "\r\n")),
        (lf.replace('\n', "\r"), known.replace('\n', "\r")),
    ] {
        let reads =
            crate::sdf::records(unknown.as_bytes(), &Default::default()).collect::<Vec<_>>();
        let [Ok(_), Err(error)] = reads.as_slice() else {
            panic!("the first record reads and the second fails: {reads:?}");
        };
        assert_eq!(error.record(), Some(2));
        assert_eq!(error.location(), Some(SourceLocation::at_line(13)));
        let reads = crate::sdf::records(known.as_bytes(), &Default::default())
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        let record = &reads[1].molfile;
        assert_eq!(record.atom_lines[1], SourceLocation::at_line(13));
        assert_eq!(record.bond_lines[0], SourceLocation::at_line(14));
    }
}
