//! Alternate locations of mmCIF atom sites: which are selected, and what the
//! report says of them.

use std::collections::BTreeMap;

use crate::support::{error_detail, geometry_atoms, has_issue, issue_containing};
use kekule_core::diagnostics::{FormatError, FormatErrorDetail};
use kekule_io::interpretation::*;
use kekule_io::mmcif::*;

fn document(rows: &str) -> MmcifDocument {
    parse_with(
        &format!(
            "data_alternates\nloop_\n\
_atom_site.id\n\
_atom_site.type_symbol\n\
_atom_site.label_atom_id\n\
_atom_site.label_comp_id\n\
_atom_site.label_asym_id\n\
_atom_site.label_seq_id\n\
_atom_site.auth_seq_id\n\
_atom_site.pdbx_PDB_ins_code\n\
_atom_site.label_alt_id\n\
_atom_site.occupancy\n\
_atom_site.Cartn_x\n\
_atom_site.Cartn_y\n\
_atom_site.Cartn_z\n\
_atom_site.pdbx_PDB_model_num\n{rows}\n"
        ),
        &Default::default(),
    )
    .unwrap()
}

// Synthetic coordinate examples are focused unit regressions, not benchmarks.
const CROSSED: &str = "\
1 C C1 LIG X 42 142 . A 0.9 0 0 0 1
2 C C1 LIG X 42 142 . B 0.1 2.4 2.4 0 1
3 O O1 LIG X 42 142 . A 0.2 1.2 0 0 1
4 O O1 LIG X 42 142 . B 0.8 2.4 1.2 0 1
5 N N1 LIG X 42 142 . . 1.0 2.4 0 0 1";

fn selected(
    document: &MmcifDocument,
    policy: impl Into<AltLocSelection>,
) -> Result<StructureInterpretation, FormatError> {
    document.interpret_with(&StructureInterpretOptions {
        altlocs: policy.into(),
        ..StructureInterpretOptions::default()
    })
}

fn choices(result: &StructureInterpretation) -> Vec<Vec<String>> {
    result
        .report()
        .alternate_locations
        .iter()
        .map(|choice| choice.selected_labels.to_vec())
        .collect()
}

#[test]
fn mmcif_altloc_default_keeps_residue_coherent_and_shared_atoms() {
    let source = document(CROSSED);
    let original = source.clone();
    let result = source.interpret().unwrap();
    assert_eq!(source, original);
    assert_eq!(
        source.blocks()[0]
            .loop_with_tag("_atom_site.id")
            .unwrap()
            .row_count(),
        5
    );
    assert_eq!(choices(&result), [vec!["A"]]);
    let atoms = result
        .provenance()
        .atoms()
        .iter()
        .flatten()
        .collect::<Vec<_>>();
    assert_eq!(
        atoms
            .iter()
            .map(|atom| atom.selected_alternate_location())
            .collect::<Vec<_>>(),
        [Some("A"), Some("A"), None]
    );
    let points = result.structure().positions().values();
    assert!((points[1].x - 0.12).abs() < 1e-12);
    let report = &result.report().alternate_locations[0];
    assert_eq!(report.selected_source_lines.len(), 3);
    assert_eq!(report.omitted_source_lines.len(), 2);
}

#[test]
fn mmcif_altloc_exact_and_preferred_selection_are_distinct() {
    let source = document(CROSSED);
    let exact = selected(&source, AltLocPolicy::SelectLabel("B".into())).unwrap();
    assert_eq!(choices(&exact), [vec!["B"]]);
    assert_eq!(
        exact.report().alternate_locations[0].reason,
        AltLocSelectionReason::ExactSelection
    );
    assert!(selected(&source, AltLocPolicy::SelectLabel("Z".into())).is_err());
    let preferred = selected(&source, AltLocPolicy::PreferLabel("B".into())).unwrap();
    assert_eq!(choices(&preferred), [vec!["B"]]);
    assert_eq!(
        preferred.report().alternate_locations[0].reason,
        AltLocSelectionReason::PreferredLabel
    );
    let fallback = selected(&source, AltLocPolicy::PreferLabel("Z".into())).unwrap();
    assert_eq!(choices(&fallback), [vec!["A"]]);
    assert_eq!(
        fallback.report().alternate_locations[0].reason,
        AltLocSelectionReason::PreferredLabelUnavailable
    );
}

#[test]
fn mmcif_altloc_ties_and_unknown_occupancies_are_reported() {
    let source = document("1 C C1 LIG X 1 1 . B ? 1 0 0 1\n2 C C1 LIG X 1 1 . A . 0 0 0 1");
    let result = source.interpret().unwrap();
    assert_eq!(choices(&result), [vec!["A"]]);
    // The tie keeps the first label by label order, which no issue reports.
    let issues = &result.report().issues;
    assert!(!has_issue(issues, "equal occupancy"));
    let missing = issue_containing(issues, " without occupancy");
    assert!(
        missing
            .message()
            .ends_with(" has 2 alternate-location atom sites without occupancy from line 17."),
        "{missing}"
    );
    assert_eq!(missing.residues().len(), 1);
    assert_eq!(
        result
            .structure()
            .occupancy(kekule_core::topology::AtomIndex::new(0)),
        None
    );
}

#[test]
fn mmcif_altloc_incomplete_alternatives_are_never_patched() {
    let source = document("1 C C1 LIG X 1 1 . A 0.9 0 0 0 1\n2 C C1 LIG X 1 1 . B 0.1 5 0 0 1\n3 O O1 LIG X 1 1 . B 0.1 6.2 0 0 1");
    let result = source.interpret().unwrap();
    assert_eq!(choices(&result), [vec!["B"]]);
    assert_eq!(result.structure().atom_count(), 2);
    assert!(result.report().issues.iter().any(|issue| {
        issue.message().starts_with("Alternate location \"A\" of ")
            && issue
                .message()
                .ends_with(" lacks atom \"O1\". It is not read.")
    }));
    // The label asked for is read as it is.
    let exact = selected(&source, AltLocPolicy::SelectLabel("A".into())).unwrap();
    assert_eq!(choices(&exact), [vec!["A"]]);
    assert_eq!(exact.structure().atom_count(), 1);
    assert_eq!(exact.report().alternate_locations[0].missing_atoms, ["O1"]);
}

/// Residues without a complete alternative take the one that lacks the fewest
/// heavy atoms, then the preferred one, then the highest occupied one.
#[test]
fn incomplete_alternatives_are_read_where_none_is_complete() {
    let disjoint = document("1 C C1 LIG X 1 1 . A 0.9 0 0 0 1\n2 O O1 LIG X 1 1 . B 0.1 5 0 0 1");
    let read = |policy| {
        let result = selected(&disjoint, policy).unwrap();
        let [decision] = result.report().alternate_locations.as_slice() else {
            panic!("one residue has alternatives");
        };
        (
            decision.selected_labels.join(""),
            decision.missing_atoms.join(" "),
        )
    };
    let text = |labels: &str, missing: &str| (labels.to_owned(), missing.to_owned());
    assert_eq!(read(AltLocPolicy::HighestOccupancy), text("A", "O1"));
    assert_eq!(read(AltLocPolicy::PreferLabel("B".into())), text("B", "C1"));
    assert_eq!(read(AltLocPolicy::SelectLabel("B".into())), text("B", "C1"));
    assert!(selected(&disjoint, AltLocPolicy::SelectLabel("C".into())).is_err());

    // B lacks a hydrogen, A a heavy atom.
    let heavy = document(
        "1 C C1 LIG X 1 1 . A 0.9 0 0 0 1\n2 H H1 LIG X 1 1 . A 0.9 1 0 0 1\n\
         3 C C1 LIG X 1 1 . B 0.1 0 0 1 1\n4 O O1 LIG X 1 1 . B 0.1 0 1.4 1 1",
    );
    let result = selected(&heavy, AltLocPolicy::PreferLabel("A".into())).unwrap();
    assert_eq!(choices(&result), [vec!["B"]]);
}

/// Lysine 1 of PDB entry 2VB1, whose alternatives each lack a hydrogen the
/// other has.
#[test]
fn an_entry_whose_alternatives_all_lack_hydrogens_reads() {
    let document = kekule_io::pdb::parse(
        "\
ATOM      1  N   LYS A   1       1.984   5.113  14.226  1.00  6.14           N
ATOM      2  CA  LYS A   1       1.811   6.069  13.092  1.00  5.23           C
ATOM      3  C   LYS A   1       2.502   7.339  13.503  1.00  4.84           C
ATOM      4  O   LYS A   1       2.414   7.746  14.659  1.00  5.74           O
ATOM      5  CB  LYS A   1       0.325   6.305  12.891  1.00  5.48           C
ATOM      6  CG  LYS A   1       0.013   7.371  11.851  1.00  5.12           C
ATOM      7  CD  LYS A   1      -1.494   7.455  11.617  1.00  5.56           C
ATOM      8  CE ALYS A   1      -1.966   8.606  10.745  0.69  5.10           C
ATOM      9  CE BLYS A   1      -1.791   8.575  10.680  0.31  5.79           C
ATOM     10  NZ ALYS A   1      -1.548   8.473   9.287  0.69  4.56           N
ATOM     11  NZ BLYS A   1      -3.148   8.376  10.084  0.31  6.86           N
ATOM     12  H1 BLYS A   1       2.852   4.975  14.368  0.50  9.20           H
ATOM     20  HD2ALYS A   1      -1.786   6.625  11.210  0.50  6.67           H
END
",
    )
    .unwrap();
    let result = document.interpret().unwrap();
    assert_eq!(result.structure().atom_count(), 10);
    let [decision] = result.report().alternate_locations.as_slice() else {
        panic!("one residue has alternatives");
    };
    assert_eq!(decision.selected_labels, ["A"]);
    assert_eq!(decision.missing_atoms, ["H1"]);
    assert_eq!(
        decision.selected_source_lines,
        [8, 10, 13, 1, 2, 3, 4, 5, 6, 7]
    );
    let issues = result
        .report()
        .issues
        .iter()
        .map(ToString::to_string)
        .filter(|message| {
            message.starts_with("Alternate location ")
                || message.contains(" is read at alternate location ")
                || message.contains(" of other alternate locations ")
        })
        .collect::<Vec<_>>();
    let residue = r#"author residue "1" of chain "A" in model "1""#;
    assert_eq!(
        issues,
        [
            format!(r#"Alternate location "B" of {residue} lacks atom "HD2". It is not read."#),
            r#"Author residue "1" of chain "A" in model "1" is read at alternate location "A" without atom "H1"."#.to_owned(),
            // The rows of B at lines 9, 11 and 12.
            "3 atom sites of other alternate locations in 1 residue are not read.".to_owned(),
        ]
    );
    let omitted = issue_containing(&result.report().issues, " of other alternate locations ");
    assert_eq!(omitted.location().map(|location| location.line()), Some(9));
    assert_eq!(omitted.residues().len(), 1);
}

fn two_residues() -> MmcifDocument {
    document("1 C C1 LIG X 1 11 . A 0.9 0 0 0 1\n2 C C1 LIG X 1 11 . B 0.1 1 0 0 1\n3 C C1 LIG X 2 12 . A 0.2 5 0 0 1\n4 C C1 LIG X 2 12 . B 0.8 6 0 0 1")
}

#[test]
fn mmcif_altloc_local_overrides_and_linked_groups() {
    let source = two_residues();
    let ids = source.blocks()[0]
        .alternate_locations()
        .unwrap()
        .into_iter()
        .map(|residue| residue.residue.clone())
        .collect::<Vec<_>>();
    assert_eq!(
        choices(&source.interpret().unwrap()),
        [vec!["A"], vec!["B"]]
    );
    let result = selected(
        &source,
        AltLocSelection {
            policy: AltLocPolicy::SelectLabel("A".into()),
            overrides: BTreeMap::from([(ids[1].clone(), "B".into())]),
            ..AltLocSelection::default()
        },
    )
    .unwrap();
    assert_eq!(choices(&result), [vec!["A"], vec!["B"]]);
    let group = AltLocSelection {
        groups: vec![ids.clone()],
        ..AltLocSelection::default()
    };
    assert_eq!(
        choices(&selected(&source, group.clone()).unwrap()),
        [vec!["A"], vec!["A"]]
    );
    let forced = AltLocSelection {
        overrides: BTreeMap::from([(ids[1].clone(), "B".into())]),
        ..group.clone()
    };
    assert_eq!(
        choices(&selected(&source, forced).unwrap()),
        [vec!["B"], vec!["B"]]
    );
    let conflicting = AltLocSelection {
        overrides: BTreeMap::from([(ids[0].clone(), "A".into()), (ids[1].clone(), "B".into())]),
        ..group
    };
    assert!(selected(&source, conflicting).is_err());
}

#[test]
fn mmcif_altloc_invalid_selectors_and_groups_fail() {
    let source = two_residues();
    let ids = source.blocks()[0]
        .alternate_locations()
        .unwrap()
        .into_iter()
        .map(|residue| residue.residue.clone())
        .collect::<Vec<_>>();
    let unknown = SourceResidueId::from_parts(
        ids[0].model_id(),
        ids[0].asym_id(),
        ids[0].position().clone(),
        Some("A".into()),
    );
    for selection in [
        AltLocSelection {
            overrides: BTreeMap::from([(unknown.clone(), "A".into())]),
            ..AltLocSelection::default()
        },
        AltLocSelection {
            groups: vec![vec![]],
            ..AltLocSelection::default()
        },
        AltLocSelection {
            groups: vec![vec![ids[0].clone()]],
            ..AltLocSelection::default()
        },
        AltLocSelection {
            groups: vec![vec![ids[0].clone(), ids[0].clone()]],
            ..AltLocSelection::default()
        },
        AltLocSelection {
            groups: vec![vec![ids[0].clone(), unknown]],
            ..AltLocSelection::default()
        },
    ] {
        assert!(selected(&source, selection).is_err());
    }
}

#[test]
fn mmcif_altloc_residue_identity_preserves_namespaces_and_insertion_codes() {
    let source = document("1 C C1 LIG X 7 17 . A 1 0 0 0 1\n2 C C1 LIG X 7 17 I B 1 3 0 0 1\n3 C C1 LIG X . 17 . A 1 6 0 0 1\n4 C C1 LIG Y . . . A 1 9 0 0 1\n5 C C1 LIG Y . . . A 1 12 0 0 1");
    let inventory = source.blocks()[0].alternate_locations().unwrap();
    assert_eq!(inventory.len(), 5);
    assert_eq!(
        inventory[0].residue.position(),
        &SourceResiduePosition::Label(7)
    );
    assert_eq!(inventory[1].residue.insertion_code(), Some("I"));
    assert_eq!(
        inventory[2].residue.position(),
        &SourceResiduePosition::Author("17".into())
    );
    assert_eq!(
        inventory[3].residue.position(),
        &SourceResiduePosition::Occurrence {
            component_id: "LIG".into(),
            index: 0
        }
    );
    assert_eq!(
        inventory[4].residue.position(),
        &SourceResiduePosition::Occurrence {
            component_id: "LIG".into(),
            index: 1
        }
    );
}

#[test]
fn mmcif_altloc_microheterogeneity_selects_one_component() {
    let source = document("1 C CA GLY X 1 1 . A 0.4 0 0 0 1\n2 C CA ALA X 1 1 . B 0.6 5 0 0 1\n3 C CB ALA X 1 1 . B 0.6 6.5 0 0 1");
    let result = source.interpret().unwrap();
    assert_eq!(choices(&result), [vec!["B"]]);
    assert_eq!(result.structure().atom_count(), 2);
    assert!(result
        .provenance()
        .atoms()
        .iter()
        .flatten()
        .all(|atom| atom.component_id() == "ALA"));
    // The decision names the selected component.
    let component = |result: &StructureInterpretation| {
        result.report().alternate_locations[0]
            .component_id
            .to_owned()
    };
    assert_eq!(component(&result), "ALA");
    let gly = selected(&source, AltLocPolicy::SelectLabel("A".into())).unwrap();
    assert_eq!(gly.structure().atom_count(), 1);
    assert_eq!(component(&gly), "GLY");
}

#[test]
fn mmcif_altloc_rejects_single_label_and_duplicate_sites() {
    let source = document("1 C C1 LIG X 1 1 . A 1 0 0 0 1");
    assert!(selected(&source, AltLocPolicy::ErrorOnAlternateLocations).is_err());
    let duplicate = document("1 C C1 LIG X 1 1 . A 1 0 0 0 1\n2 C C1 LIG X 1 1 . A 1 1 0 0 1");
    assert!(duplicate
        .interpret()
        .unwrap_err()
        .message()
        .contains("has two"));
    let overlapping = document("1 C C1 LIG X 1 1 . A 1 0 0 0 1\n2 C C1 LIG X 1 1 . . 1 1 0 0 1");
    assert!(overlapping
        .interpret()
        .unwrap_err()
        .message()
        .contains("two selected sites"));
}

fn with_conformations(rows: &str, mapping: &str) -> MmcifDocument {
    let source = document(rows);
    // Build the same minimal syntax with an additional independent category.
    let atom_table = source.blocks()[0].loop_with_tag("_atom_site.id").unwrap();
    let mut text = String::from("data_alternates\nloop_\n");
    for tag in atom_table.tags() {
        text.push_str(tag);
        text.push('\n');
    }
    text.push_str(rows);
    text.push_str("\nloop_\n_atom_sites_alt_gen.ens_id\n_atom_sites_alt_gen.alt_id\n");
    text.push_str(mapping);
    parse(&text).unwrap()
}

const DECLARED: &str = "1 C C1 LIG X 1 1 . A 0.9 0 0 0 1\n2 C C1 LIG X 1 1 . B 0.1 1 0 0 1\n3 C C1 LIG X 2 2 . C 0.2 5 0 0 1\n4 C C1 LIG X 2 2 . D 0.8 6 0 0 1";

#[test]
fn mmcif_altloc_source_combinations_constrain_default_and_exact_selection() {
    let source = with_conformations(DECLARED, "first A\nfirst C\nfirst .\nsecond B\nsecond D\n");
    let original = source.clone();
    let result = source.interpret().unwrap();
    assert_eq!(choices(&result), [vec!["A"], vec!["C"]]);
    assert_eq!(
        result.report().alternate_locations[0].reason,
        AltLocSelectionReason::SourceConformation { id: "first".into() }
    );
    let second = selected(
        &source,
        AltLocSelection {
            source_conformation: Some("second".into()),
            ..AltLocSelection::default()
        },
    )
    .unwrap();
    assert_eq!(choices(&second), [vec!["B"], vec!["D"]]);
    assert_eq!(source, original);
    let ids = source.blocks()[0].alternate_locations().unwrap();
    let conflict = AltLocSelection {
        overrides: BTreeMap::from([
            (ids[0].residue.clone(), "A".into()),
            (ids[1].residue.clone(), "D".into()),
        ]),
        ..AltLocSelection::default()
    };
    assert!(selected(&source, conflict).is_err());
    let interpreted = source.interpret_structure_set().unwrap();
    assert_eq!(interpreted.structure_set().len(), 1);
    // The default source conformation, "first", selects A at 0 Å and C at 5 Å.
    assert_eq!(
        geometry_atoms(interpreted.structure_set()),
        [vec![("C", [0.0, 0.0, 0.0]), ("C", [5.0, 0.0, 0.0])]]
    );
    let report = &interpreted.reports()[0];
    assert_eq!(
        report
            .alternate_locations
            .iter()
            .map(|choice| choice.selected_labels.to_vec())
            .collect::<Vec<_>>(),
        [vec!["A"], vec!["C"]]
    );
    assert!(report
        .alternate_locations
        .iter()
        .all(|choice| choice.reason
            == AltLocSelectionReason::SourceConformation { id: "first".into() }));
}

#[test]
fn mmcif_altloc_source_combinations_can_cover_disjoint_parts_of_a_residue() {
    let source = with_conformations("1 C C1 LIG X 1 1 . A 0.7 0 0 0 1\n2 C C1 LIG X 1 1 . B 0.3 5 0 0 1\n3 O O1 LIG X 1 1 . C 0.7 1.2 0 0 1\n4 O O1 LIG X 1 1 . D 0.3 6.2 0 0 1", "first A\nfirst C\nsecond B\nsecond D\n");
    let result = source.interpret().unwrap();
    assert_eq!(choices(&result), [vec!["A", "C"]]);
    assert_eq!(result.structure().atom_count(), 2);
}

#[test]
fn mmcif_altloc_invalid_source_combinations_fail() {
    for mapping in [
        "one Z\n",
        "one ?\n",
        "one A\none A\n",
        "one A\n",
        "one A\none B\none C\n",
    ] {
        assert!(
            with_conformations(DECLARED, mapping).interpret().is_err(),
            "{mapping}"
        );
    }
    assert!(selected(
        &document(CROSSED),
        AltLocSelection {
            source_conformation: Some("absent".into()),
            ..AltLocSelection::default()
        }
    )
    .is_err());
}

#[test]
fn mmcif_altloc_structure_set_uses_source_models_and_stable_site_order() {
    let rows = "1 C C1 LIG X 1 1 . A 0.9 0 0 0 1\n2 O O1 LIG X 1 1 . A 0.9 1.2 0 0 1\n3 O O1 LIG X 1 1 . B 0.1 6.2 0 0 1\n4 C C1 LIG X 1 1 . B 0.1 5 0 0 1\n5 C C1 LIG X 1 1 . A 0.1 10 0 0 2\n6 O O1 LIG X 1 1 . A 0.1 11.2 0 0 2\n7 O O1 LIG X 1 1 . B 0.9 16.2 0 0 2\n8 C C1 LIG X 1 1 . B 0.9 15 0 0 2";
    let source = document(rows);
    let result = source.interpret_structure_set().unwrap();
    assert_eq!(result.structure_set().len(), 2);
    // Each model selects its most occupied label, A in model 1 and B in model
    // 2, and both geometries list C1 before O1, as the first model's rows
    // do, although model 2's B rows list O1 first.
    assert_eq!(
        geometry_atoms(result.structure_set()),
        [
            vec![("C", [0.0, 0.0, 0.0]), ("O", [1.2, 0.0, 0.0])],
            vec![("C", [15.0, 0.0, 0.0]), ("O", [16.2, 0.0, 0.0])],
        ]
    );
    assert_eq!(
        result
            .structure_set()
            .iter()
            .map(|geometry| geometry.occupancies().map(<[_]>::to_vec))
            .collect::<Vec<_>>(),
        [
            Some(vec![Some(0.9), Some(0.9)]),
            Some(vec![Some(0.9), Some(0.9)])
        ]
    );
    assert_eq!(
        result.reports()[0].alternate_locations[0].selected_labels,
        ["A"]
    );
    assert_eq!(
        result.reports()[1].alternate_locations[0].selected_labels,
        ["B"]
    );
    for (index, report) in result.reports().iter().enumerate() {
        assert_eq!(report.alternate_locations.len(), 1);
        assert_eq!(
            report.alternate_locations[0].residue.model_id(),
            (index + 1).to_string()
        );
        // The rows each model leaves out are of its own residue.
        let omitted = issue_containing(&report.issues, " of other alternate locations ");
        assert_eq!(
            omitted.message(),
            "2 atom sites of other alternate locations in 1 residue are not read."
        );
        assert_eq!(omitted.residues().len(), 1);
    }
    let ids = source.blocks()[0]
        .alternate_locations()
        .unwrap()
        .into_iter()
        .map(|residue| residue.residue.clone())
        .collect::<Vec<_>>();
    let result = source
        .interpret_structure_set_with(&StructureSetInterpretOptions {
            altlocs: AltLocSelection {
                overrides: BTreeMap::from([(ids[1].clone(), "A".into())]),
                ..AltLocSelection::default()
            },
            ..StructureSetInterpretOptions::default()
        })
        .unwrap();
    assert_eq!(
        result.reports()[1].alternate_locations[0].selected_labels,
        ["A"]
    );
    // The override selects model 2's A sites, at 10 and 11.2 Å.
    assert_eq!(
        geometry_atoms(result.structure_set()),
        [
            vec![("C", [0.0, 0.0, 0.0]), ("O", [1.2, 0.0, 0.0])],
            vec![("C", [10.0, 0.0, 0.0]), ("O", [11.2, 0.0, 0.0])],
        ]
    );
    assert_eq!(
        result.structure_set().get(1).unwrap().occupancies(),
        Some([Some(0.1), Some(0.1)].as_slice())
    );
    assert!(source
        .interpret_structure_set_with(&StructureSetInterpretOptions {
            altlocs: AltLocSelection {
                groups: vec![ids],
                ..AltLocSelection::default()
            },
            ..StructureSetInterpretOptions::default()
        })
        .is_err());
}

#[test]
fn mmcif_altloc_structure_set_rejects_changed_chemistry_and_keeps_single_plain_model() {
    let source = document("1 C CA GLY X 1 1 . A 0.9 0 0 0 1\n2 C CA ALA X 1 1 . B 0.1 5 0 0 1\n3 C CB ALA X 1 1 . B 0.1 6.5 0 0 1\n4 C CA GLY X 1 1 . A 0.1 0 0 0 2\n5 C CA ALA X 1 1 . B 0.9 5 0 0 2\n6 C CB ALA X 1 1 . B 0.9 6.5 0 0 2");
    assert!(matches!(
        error_detail(source.interpret_structure_set()),
        Some(FormatErrorDetail::InconsistentAtomSet { .. })
    ));
    let plain = document("1 C C1 LIG X 1 1 . . 1 0 0 0 1");
    assert!(plain.blocks()[0].alternate_locations().unwrap().is_empty());
    let interpreted = plain.interpret_structure_set().unwrap();
    assert_eq!(interpreted.structure_set().len(), 1);
    assert_eq!(
        geometry_atoms(interpreted.structure_set()),
        [vec![("C", [0.0, 0.0, 0.0])]]
    );
    assert_eq!(
        interpreted.structure_set().get(0).unwrap().occupancies(),
        Some([Some(1.0)].as_slice())
    );
    assert_eq!(interpreted.reports().len(), 1);
    assert!(interpreted.reports()[0].alternate_locations.is_empty());
    assert_eq!(interpreted.provenance()[0].selected_model(), Some("1"));
}

/// Options reading every coordinate model at each label in turn.
fn conformations(labels: &[&str]) -> StructureSetInterpretOptions {
    let policies = labels
        .iter()
        .map(|&label| AltLocPolicy::SelectLabel(label.into()).into())
        .collect();
    StructureSetInterpretOptions {
        conformations: Some(policies),
        ..StructureSetInterpretOptions::default()
    }
}

#[test]
fn mmcif_altloc_explicit_conformer_structure_set_preserves_order() {
    let source = document(CROSSED);
    let options = conformations(&["B", "A", "B"]);
    let result = source.interpret_structure_set_with(&options).unwrap();
    assert_eq!(result.structure_set().len(), 3);
    // C1, O1, and the shared N1, at the B, A, and B sites in turn.
    let b = vec![
        ("C", [2.4, 2.4, 0.0]),
        ("O", [2.4, 1.2, 0.0]),
        ("N", [2.4, 0.0, 0.0]),
    ];
    let a = vec![
        ("C", [0.0, 0.0, 0.0]),
        ("O", [1.2, 0.0, 0.0]),
        ("N", [2.4, 0.0, 0.0]),
    ];
    assert_eq!(geometry_atoms(result.structure_set()), [b.clone(), a, b]);
    // The models carry no time or step.
    assert!(result
        .structure_set()
        .iter()
        .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
    let detached = document(
        &CROSSED
            .replace("B 0.1 2.4 2.4 0 1", "B 0.1 10 0 0 1")
            .replace("B 0.8 2.4 1.2 0 1", "B 0.8 11.2 0 0 1"),
    );
    assert!(matches!(
        error_detail(detached.interpret_structure_set_with(&options)),
        Some(FormatErrorDetail::InconsistentTopology { .. })
    ));
    assert_eq!(
        result
            .reports()
            .iter()
            .map(|report| report.alternate_locations[0].selected_labels[0].as_str())
            .collect::<Vec<_>>(),
        ["B", "A", "B"]
    );
    assert!(result
        .provenance()
        .iter()
        .all(|provenance| provenance.selected_model() == Some("1")));
    let block = source.blocks()[0]
        .interpret_structure_set_with(&options)
        .unwrap();
    assert_eq!(block.reports(), result.reports());
    assert_eq!(
        geometry_atoms(block.structure_set()),
        geometry_atoms(result.structure_set())
    );
    for (block, document) in block
        .structure_set()
        .iter()
        .zip(result.structure_set().iter())
    {
        assert_eq!(block.geometry(), document.geometry());
    }
    assert_eq!(
        block.structure_set().topology(),
        result.structure_set().topology()
    );
    assert!(matches!(
        error_detail(
            source.interpret_structure_set_with(&StructureSetInterpretOptions {
                conformations: Some(Vec::new()),
                ..StructureSetInterpretOptions::default()
            })
        ),
        Some(FormatErrorDetail::EmptyConformationSelection)
    ));
    assert!(matches!(
        error_detail(source.interpret_structure_set_with(&conformations(&["Z"]))),
        Some(FormatErrorDetail::Conformation { selection: 0, .. })
    ));
}

#[test]
fn mmcif_altloc_explicit_conformer_structure_set_rejects_microheterogeneity() {
    let source = document("1 C CA GLY X 1 1 . A 0.4 0 0 0 1\n2 C CA ALA X 1 1 . B 0.6 5 0 0 1\n3 C CB ALA X 1 1 . B 0.6 6.5 0 0 1");
    assert!(matches!(
        error_detail(source.interpret_structure_set_with(&conformations(&["A", "B"]))),
        Some(FormatErrorDetail::InconsistentAtomSet { .. })
    ));
}

#[test]
fn mmcif_altloc_unselected_models_still_validate_alternate_sites() {
    let source = document("1 C C1 LIG X 1 1 . . 1 0 0 0 1\n2 C C1 LIG X 1 1 . A 1 0 0 0 2\n3 C C1 LIG X 1 1 . A 1 1 0 0 2");
    let error = source
        .interpret_with(&StructureInterpretOptions {
            model_selection: ModelSelection::Select("1".into()),
            ..StructureInterpretOptions::default()
        })
        .unwrap_err();
    assert!(error.message().contains("has two"));
}

#[test]
fn mmcif_altloc_mean_occupancy_does_not_favour_larger_components() {
    let source = document("1 C CA GLY X 1 1 . A 0.6 0 0 0 1\n2 C CA ALA X 1 1 . B 0.4 5 0 0 1\n3 C CB ALA X 1 1 . B 0.4 6.5 0 0 1");
    assert_eq!(choices(&source.interpret().unwrap()), [vec!["A"]]);
}

#[test]
fn mmcif_altloc_source_combinations_respect_user_group_constraints() {
    let rows = "1 C C1 LIG X 1 1 . A 0.9 0 0 0 1\n2 C C1 LIG X 1 1 . B 0.1 1 0 0 1\n3 C C1 LIG X 2 2 . C 0.2 5 0 0 1\n4 C C1 LIG X 2 2 . D 0.8 6 0 0 1";
    let source = with_conformations(rows, "first A\nfirst C\nsecond B\nsecond D\n");
    let ids = source.blocks()[0]
        .alternate_locations()
        .unwrap()
        .into_iter()
        .map(|residue| residue.residue.clone())
        .collect();
    assert!(selected(
        &source,
        AltLocSelection {
            groups: vec![ids],
            ..AltLocSelection::default()
        }
    )
    .is_err());
}

#[test]
fn mmcif_altloc_overlapping_groups_are_transitive() {
    let source = document("1 C C1 LIG X 1 1 . A 0.9 0 0 0 1\n2 C C1 LIG X 1 1 . B 0.1 1 0 0 1\n3 C C1 LIG X 2 2 . A 0.2 5 0 0 1\n4 C C1 LIG X 2 2 . B 0.8 6 0 0 1\n5 C C1 LIG X 3 3 . A 0.1 10 0 0 1\n6 C C1 LIG X 3 3 . B 0.9 11 0 0 1");
    let ids = source.blocks()[0]
        .alternate_locations()
        .unwrap()
        .into_iter()
        .map(|residue| residue.residue.clone())
        .collect::<Vec<_>>();
    let result = selected(
        &source,
        AltLocSelection {
            groups: vec![ids[..2].to_vec(), ids[1..].to_vec()],
            ..AltLocSelection::default()
        },
    )
    .unwrap();
    assert_eq!(choices(&result), [vec!["B"], vec!["B"], vec!["B"]]);
}

#[test]
fn mmcif_altloc_rejected_source_combinations_are_reported() {
    let source = with_conformations(DECLARED, "bad A\nbad B\nbad C\ngood A\ngood C\n");
    let result = source.interpret().unwrap();
    assert_eq!(choices(&result), [vec!["A"], vec!["C"]]);
    let rejected = |issue: &kekule_core::diagnostics::Issue| {
        let message = issue.message();
        message.starts_with("The alternate-location combination \"bad\" of ")
            && message.contains(" is not read. ")
    };
    assert!(result
        .report()
        .issues
        .iter()
        .any(|issue| rejected(issue) && issue.message().contains("two selected sites")));
    let source = with_conformations(DECLARED, "bad A\ngood A\ngood C\n");
    assert!(source
        .interpret()
        .unwrap()
        .report()
        .issues
        .iter()
        .any(rejected));
}

#[test]
fn mmcif_altloc_selection_does_not_change_first_source_model() {
    let source = document("1 C CA GLY X 1 1 . A 0.1 0 0 0 7\n2 C CA GLY X 1 1 . . 1 0 0 0 2\n3 C CA ALA X 1 1 . B 0.9 0 0 0 7");
    let result = source
        .interpret_with(&StructureInterpretOptions {
            model_selection: ModelSelection::First,
            ..StructureInterpretOptions::default()
        })
        .unwrap();
    assert_eq!(result.provenance().selected_model(), Some("7"));
    let other = source
        .interpret_with(&StructureInterpretOptions {
            model_selection: ModelSelection::Select("2".into()),
            ..StructureInterpretOptions::default()
        })
        .unwrap();
    assert!(other
        .report()
        .issues
        .iter()
        .any(|issue| issue.message() == "Coordinate model \"7\" with 2 atom sites is not read."));
}

/// Three glycines whose backbones all have alternatives A and B, B 3 Å
/// from A. Each residue alone prefers A, B, A by occupancy.
fn alternating_backbone() -> String {
    let mut rows = String::new();
    let mut id = 1;
    for (residue, occupancy_a) in [(1, 0.6), (2, 0.4), (3, 0.6)] {
        for (atom, element, offset) in [("N", "N", 0.0), ("CA", "C", 1.46), ("C", "C", 2.98)] {
            let x = f64::from(residue - 1) * 4.31 + offset;
            for (label, occupancy, y) in [("A", occupancy_a, 0.0), ("B", 1.0 - occupancy_a, 3.0)] {
                rows.push_str(&format!(
                    "ATOM {id} {element} {atom} GLY A {residue} {residue} . {label} {occupancy} {x} {y} 0 1\n"
                ));
                id += 1;
            }
        }
    }
    rows
}

#[test]
fn mmcif_altloc_one_label_along_a_backbone_keeps_the_chain_whole() {
    // `ATOM` records are of a polymer.
    let source = parse_with(
        &format!(
            "data_backbone\nloop_\n_atom_site.group_PDB\n_atom_site.id\n\
_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n\
_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.auth_seq_id\n\
_atom_site.pdbx_PDB_ins_code\n_atom_site.label_alt_id\n_atom_site.occupancy\n\
_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
_atom_site.pdbx_PDB_model_num\n{}",
            alternating_backbone()
        ),
        &Default::default(),
    )
    .unwrap();
    let result = source.interpret().unwrap();
    // The mean occupancy of A over the run is the highest.
    assert_eq!(choices(&result), [vec!["A"], vec!["A"], vec!["A"]]);
    assert_eq!(result.structure().topology().molecules().len(), 1);
    // A residue the selection names is left to it, and its neighbours are
    // chosen without it.
    let residues = source.blocks()[0].alternate_locations().unwrap();
    let mut selection = AltLocSelection::default();
    selection
        .overrides
        .insert(residues[1].residue.clone(), "B".into());
    let overridden = selected(&source, selection).unwrap();
    assert_eq!(choices(&overridden), [vec!["A"], vec!["B"], vec!["A"]]);
}

/// Two polymer residues whose labels agree overall, while the atoms that
/// link them carry one label each: the carbonyl carbon under A alone, and
/// the next amide nitrogen under B alone.
fn backbone_with_link_atoms_under_one_label() -> String {
    let mut rows = String::new();
    let mut id = 1;
    let mut row = |id: &mut i32,
                   residue: i32,
                   atom: &str,
                   element: &str,
                   offset: f64,
                   label: &str,
                   occupancy: f64| {
        let x = f64::from(residue - 1) * 4.31 + offset;
        let y = if label == "A" { 0.0 } else { 0.2 };
        rows.push_str(&format!(
            "ATOM {id} {element} {atom} GLY A {residue} {residue} . {label} {occupancy} {x} {y} 0 1\n"
        ));
        *id += 1;
    };
    // The first residue keeps its carbonyl carbon under A alone, so A is
    // the more complete label there.
    row(&mut id, 1, "N", "N", 0.0, "A", 0.6);
    row(&mut id, 1, "N", "N", 0.0, "B", 0.4);
    row(&mut id, 1, "CA", "C", 1.46, "A", 0.6);
    row(&mut id, 1, "CA", "C", 1.46, "B", 0.4);
    row(&mut id, 1, "C", "C", 2.98, "A", 0.6);
    // The second keeps its amide nitrogen under B alone, so B is the more
    // complete label there.
    row(&mut id, 2, "N", "N", 0.0, "B", 0.6);
    row(&mut id, 2, "CA", "C", 1.46, "A", 0.4);
    row(&mut id, 2, "CA", "C", 1.46, "B", 0.6);
    row(&mut id, 2, "C", "C", 2.98, "A", 0.4);
    row(&mut id, 2, "C", "C", 2.98, "B", 0.6);
    rows
}

#[test]
fn mmcif_altloc_link_atoms_under_different_labels_are_chosen_apart() {
    let source = parse_with(
        &format!(
            "data_backbone\nloop_\n_atom_site.group_PDB\n_atom_site.id\n\
_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n\
_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.auth_seq_id\n\
_atom_site.pdbx_PDB_ins_code\n_atom_site.label_alt_id\n_atom_site.occupancy\n\
_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
_atom_site.pdbx_PDB_model_num\n{}",
            backbone_with_link_atoms_under_one_label()
        ),
        &Default::default(),
    )
    .unwrap();
    let result = source.interpret().unwrap();
    // Each residue keeps the label that holds its link atom. Forcing one
    // label along the run would drop either the carbon or the nitrogen.
    assert_eq!(choices(&result), [vec!["A"], vec!["B"]]);
    assert_eq!(result.structure().topology().atom_count(), 6);
}
