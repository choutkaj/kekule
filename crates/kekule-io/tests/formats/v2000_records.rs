//! V2000 molfile records.

use kekule_core::molecule::AtomRadical;
use kekule_core::topology::AtomIndex;
use kekule_io::molfile;

use crate::support::read_molfile;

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

        let written = molfile::write_with(
            &parsed,
            &molfile::MolfileWriteOptions {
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
