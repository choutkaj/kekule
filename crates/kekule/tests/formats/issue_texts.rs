//! The texts of interpretation issues: sentences that name atoms and bonds
//! as the source does.

use kekule::diagnostics::{Issue, Severity, SourceLocation, UnsupportedContent};
use kekule::molfile::UnrepresentableStereoReason;
use kekule::topology::TopologyAtomIndex;
use kekule::xyz::XyzInterpretOptions;

use crate::support::{issue_containing, issue_messages};

const REASONS: [UnrepresentableStereoReason; 3] = [
    UnrepresentableStereoReason::ZeroOrDativeBond,
    UnrepresentableStereoReason::MoreThanFourNeighbors,
    UnrepresentableStereoReason::SeveralCandidateAxes,
];

/// A V2000 record of `atoms` (symbol, x, y) and `bonds` (from, to, order,
/// stereo code), one-based, with the counts-line chiral flag `chiral`. Atom
/// `n` is at line `4 + n`.
fn v2000(atoms: &[(&str, f64, f64)], bonds: &[(usize, usize, u8, u8)], chiral: bool) -> String {
    let mut text = format!(
        "issues\nkekule\n\n{:>3}{:>3}  0  0{:>3}  0            999 V2000\n",
        atoms.len(),
        bonds.len(),
        u8::from(chiral)
    );
    for (symbol, x, y) in atoms {
        text.push_str(&format!(
            "{x:>10.4}{y:>10.4}{:>10.4} {symbol:<3} 0  0  0  0  0  0\n",
            0.0
        ));
    }
    for (from, to, order, stereo) in bonds {
        text.push_str(&format!("{from:>3}{to:>3}{order:>3}{stereo:>3}  0  0  0\n"));
    }
    text.push_str("M  END\n");
    text
}

/// A flat record of `symbols` in a row, the first singly bonded to each
/// other.
fn star(symbols: &[&str]) -> String {
    let atoms = (symbols.iter().enumerate())
        .map(|(index, symbol)| (*symbol, index as f64 * 1.5, 0.0))
        .collect::<Vec<_>>();
    let bonds = (2..=symbols.len())
        .map(|atom| (1, atom, 1, 0))
        .collect::<Vec<_>>();
    v2000(&atoms, &bonds, false)
}

/// The issues of every molecule of a Molfile record, in order.
fn molfile_issues(text: &str) -> Vec<Issue> {
    let interpretation = kekule::molfile::parse_str(text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap_or_else(|error| panic!("{error}\n{text}"));
    (interpretation.reports().iter())
        .flat_map(|report| report.issues().iter().cloned())
        .collect()
}

/// The issues of one XYZ frame.
fn xyz_issues(text: &str, options: XyzInterpretOptions) -> Vec<Issue> {
    kekule::xyz::parse_str(text, Default::default())
        .unwrap()
        .interpret(options)
        .unwrap()
        .report()
        .issues()
        .to_vec()
}

/// Bromochlorofluoromethane with a wedge from carbon to fluorine, and
/// 1-bromo-1,2-difluoro-2-chloroethane with a wedge at each carbon, both
/// without the chiral flag.
fn unflagged_centers() -> [String; 2] {
    let one = v2000(
        &[
            ("C", 0.0, 0.0),
            ("F", 0.0, 1.0),
            ("Cl", 0.87, -0.5),
            ("Br", -0.87, -0.5),
        ],
        &[(1, 2, 1, 1), (1, 3, 1, 0), (1, 4, 1, 0)],
        false,
    );
    let two = v2000(
        &[
            ("C", 0.0, 0.0),
            ("F", 0.0, 1.0),
            ("Cl", -0.87, -0.5),
            ("C", 0.87, -0.5),
            ("F", 0.87, -1.5),
            ("Br", 1.74, 0.0),
        ],
        &[
            (1, 2, 1, 1),
            (1, 3, 1, 0),
            (1, 4, 1, 0),
            (4, 5, 1, 1),
            (4, 6, 1, 0),
        ],
        false,
    );
    [one, two]
}

/// A trigonal-bipyramidal phosphorus wedged to fluorine at line 11.
fn wedged_phosphorane() -> String {
    v2000(
        &[
            ("P", 0.0, 0.0),
            ("F", 0.0, 1.6),
            ("Cl", 1.5, 0.3),
            ("Br", -1.5, 0.3),
            ("I", 0.9, -1.3),
            ("C", -0.9, -1.3),
        ],
        &[
            (1, 2, 1, 1),
            (1, 3, 1, 0),
            (1, 4, 1, 0),
            (1, 5, 1, 0),
            (1, 6, 1, 0),
        ],
        true,
    )
}

/// Records whose interpretation has issues: trimethylsulfonium and a
/// tetramethylborate drawn neutral, DMSO with a single S-O bond, a sodium
/// atom, trimethylphosphine on palladium, wedges without the chiral flag, a
/// wedge at a phosphorane, and an atom whose valence has no coordinate
/// stereo.
fn molfile_records() -> Vec<String> {
    let mut records = vec![
        star(&["S", "C", "C", "C"]),
        star(&["B", "C", "C", "C", "C"]),
        star(&["S", "C", "C", "O"]),
        star(&["Na"]),
        star(&["P", "C", "C", "C", "Pd"]),
        wedged_phosphorane(),
        UNSUPPORTED_VALENCE.to_owned(),
    ];
    records.extend(unflagged_centers());
    records
}

/// Frames whose interpretation has issues, with their options.
fn xyz_frames() -> Vec<(String, XyzInterpretOptions)> {
    let s = 1.09 * 3.0_f64.sqrt() / 2.0;
    let columns = XyzInterpretOptions::default().with_extra_columns(UnsupportedContent::Report);
    vec![
        (
            "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n".to_owned(),
            Default::default(),
        ),
        ("2\n\nEs 0 0 0\nEs 9 0 0\n".to_owned(), Default::default()),
        (
            "4\n\nFe 0 0 0\nCl 2.2 0 0\nHe 5 5 5\nHe 5.3 5 5\n".to_owned(),
            Default::default(),
        ),
        ("2\n\nLi 0 0 0\nC 0 0 2.28\n".to_owned(), Default::default()),
        (
            format!(
                "6\nCH5\nC 0 0 0\nH 0 0 1.09\nH 0 0 -1.09\nH 1.09 0 0\nH -0.545 {s:.4} 0\nH \
                 -0.545 -{s:.4} 0\n"
            ),
            Default::default(),
        ),
        ("1\nextended\nHe 0 0 0 0.5\n".to_owned(), columns),
        (
            "2\nextended\nHe 0 0 0 0.5\nHe 9 0 0 1\n".to_owned(),
            columns,
        ),
    ]
}

fn assert_sentences(text: &str) {
    assert!(!text.contains("  "), "double space in {text:?}");
    assert!(text.ends_with('.'), "no final period in {text:?}");
    assert!(
        text.starts_with(|first: char| first.is_uppercase()),
        "no capital letter in {text:?}"
    );
}

#[test]
fn issue_texts_are_sentences() {
    let molfile = molfile_records()
        .iter()
        .flat_map(|record| molfile_issues(record))
        .collect::<Vec<_>>();
    let xyz = xyz_frames()
        .into_iter()
        .flat_map(|(frame, options)| xyz_issues(&frame, options))
        .collect::<Vec<_>>();
    assert!(molfile.len() >= molfile_records().len());
    assert!(xyz.len() > xyz_frames().len());
    let texts = (molfile.iter().chain(&xyz))
        .map(ToString::to_string)
        .chain(REASONS.iter().map(ToString::to_string));
    for text in texts {
        assert_sentences(&text);
    }
}

#[test]
fn molfile_issues_name_atoms_and_bonds_by_line() {
    let texts = molfile_records()
        .iter()
        .flat_map(|record| issue_messages(&molfile_issues(record)))
        .collect::<Vec<_>>();
    for expected in [
        "The atom at line 5 takes charge +1 from its bonds.",
        "The atom at line 5 takes charge -1 from its bonds.",
        "The atom at line 5 takes charge +1 from its bonds. Its neighbor at line 8 takes \
         charge -1.",
        "The metal atom at line 5 has valence 0, invalid for its element and charge. It takes \
         no hydrides.",
        "The atom at line 5 is read as a donor to metals. It takes no hydrogens.",
        "The stereo mark on the bond at line 11 is not read. The marked atom has more than \
         four neighbors.",
        "The chiral flag is unset, but 1 drawn configuration is read as absolute.",
        "The chiral flag is unset, but 2 drawn configurations are read as absolute.",
    ] {
        assert!(
            texts.iter().any(|text| text == expected),
            "{expected:?} in {texts:#?}"
        );
    }
}

#[test]
fn xyz_issues_number_atoms_from_one() {
    let texts = xyz_frames()
        .into_iter()
        .flat_map(|(frame, options)| issue_messages(&xyz_issues(&frame, options)))
        .collect::<Vec<_>>();
    for expected in [
        "Atom 1 (Es) has no tabulated covalent radius. Its bonds use the fallback radius.",
        "Atoms 3 and 4 are only 0.30 Å apart. They are not bonded.",
        "Atoms 1 and 2 are 2.28 Å apart, near bonding distance. They are not bonded.",
        "Atom 1 (C) has 5 single bonds, more than its largest valence of 4. Its distances do \
         not give its connectivity.",
        "The columns after the coordinates of atom 1 at line 3 are not read.",
        "The columns after the coordinates of 2 atoms from line 3 are not read.",
    ] {
        assert!(
            texts.iter().any(|text| text == expected),
            "{expected:?} in {texts:#?}"
        );
    }
}

#[test]
fn interpreted_xyz_reports_carry_displayable_issues() {
    let interpretation = kekule::xyz::parse_str(
        "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n",
        Default::default(),
    )
    .unwrap()
    .interpret(Default::default())
    .unwrap();
    let issues = interpretation.report().issues();
    let unknown = issue_containing(issues, "states no bond orders or charges");
    assert_eq!(
        unknown.message(),
        "The XYZ file states no bond orders or charges. Bonds are read as single or dative, and \
         atoms as neutral."
    );
    assert_eq!(unknown.to_string(), unknown.message());
    for issue in issues {
        assert_sentences(&issue.to_string());
    }
}

/// A charged oxygen with a valence outside the coordinate-stereo model, in
/// the second molecule: atom 4 of the file, at line 11, but atom 2 of its
/// molecule.
const UNSUPPORTED_VALENCE: &str = "\
second molecule
kekule
unsupported valence
  0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 4 2 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 5.0000 5.0000 5.0000 0
M  V30 2 N 0.1000 0.2000 0.3000 0 CHG=1 RAD=2
M  V30 3 C 1.4000 0.0000 0.0000 0
M  V30 4 O 2.5000 0.0000 0.0000 0 CHG=-1
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 2 3
M  V30 2 2 3 4
M  V30 END BOND
M  V30 END CTAB
M  END
";

#[test]
fn unsupported_coordinate_valence_names_the_atom_by_its_line() {
    let interpretation = kekule::molfile::parse_str(UNSUPPORTED_VALENCE, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    assert!(interpretation.reports()[0].issues().is_empty());
    let report = &interpretation.reports()[1];
    let [issue] = report.issues() else {
        panic!("{:?}", report.issues());
    };
    let oxygen = report.atom_mappings()[2];
    assert_eq!(oxygen.location(), SourceLocation::at_line(11));
    assert_eq!(issue.location(), Some(oxygen.location()));
    assert_eq!(issue.severity(), Severity::Warning);
    // The atoms are numbered in the file: the oxygen is its fourth, and
    // every atom whose valence is outside the model is of the second
    // molecule.
    let atoms = issue.atoms();
    assert!(atoms.contains(&TopologyAtomIndex::new(3)), "{atoms:?}");
    assert!(
        atoms.iter().all(|atom| (1..=3).contains(&atom.index())),
        "{atoms:?}"
    );
    let text = issue.to_string();
    assert!(text.starts_with("The atom at line 11 has "), "{text}");
    assert!(
        text.ends_with(" No stereo is read from the coordinates."),
        "{text}"
    );
}
