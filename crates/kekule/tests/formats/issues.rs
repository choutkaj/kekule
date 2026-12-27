//! What a report issue names: its severity, its source line, and the residues
//! and atoms of the result it concerns.

use crate::support::issue_containing;
use kekule::diagnostics::{Severity, SourceLocation};
use kekule::macromolecular::{ModelSelection, StructureInterpretOptions};
use kekule::topology::TopologyAtomIndex;
use kekule::{mmcif, smiles};

// Synthetic coordinate examples are focused unit regressions, not benchmarks.
const ALTERNATES: &str = "data_alternates
loop_
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.label_alt_id
_atom_site.occupancy
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
1 C C1 LIG X 42 142 . A 0.9 0 0 0 1
2 C C1 LIG X 42 142 . B 0.1 2.4 2.4 0 1
3 O O1 LIG X 42 142 . A 0.9 1.2 0 0 1
4 O O1 LIG X 42 142 . B 0.1 2.4 1.2 0 1
5 N N1 LIG X 42 142 . . 1.0 2.4 0 0 1
6 C C1 LIG X 42 142 . A 0.9 0 0 0 2
7 O O1 LIG X 42 142 . A 0.9 1.2 0 0 2
8 N N1 LIG X 42 142 . . 1.0 2.4 0 0 2
9 C C1 LIG X 42 142 . A 0.9 0 0 0 3
10 O O1 LIG X 42 142 . A 0.9 1.2 0 0 3
11 N N1 LIG X 42 142 . . 1.0 2.4 0 0 3
";

#[test]
fn rows_left_out_are_one_issue_each_naming_their_residues() {
    let result = mmcif::parse_str(ALTERNATES, Default::default())
        .unwrap()
        .interpret(StructureInterpretOptions::default().with_model_selection(ModelSelection::First))
        .unwrap();
    let issues = result.report().issues();
    let [residue] = result
        .topology()
        .residues()
        .map(|residue| residue.id())
        .collect::<Vec<_>>()[..]
    else {
        panic!("one residue");
    };
    // The rows of alternate location B, from line 18.
    let alternates = issue_containing(issues, "of other alternate locations");
    assert_eq!(
        alternates.message(),
        "2 atom sites of other alternate locations in 1 residue are not read."
    );
    assert_eq!(alternates.severity(), Severity::Note);
    assert_eq!(alternates.location(), Some(SourceLocation::at_line(18)));
    assert_eq!(alternates.residues(), [residue]);
    assert!(alternates.atoms().is_empty());
    // Models 2 and 3.
    let models = issue_containing(issues, "coordinate models");
    assert_eq!(models.message(), "2 other coordinate models are not read.");
    assert_eq!(models.severity(), Severity::Note);
}

#[test]
fn smiles_issues_name_atoms_of_the_whole_record() {
    // Two methyls make atom 5 no stereocenter; it is the second atom of the
    // second component and the fifth of the record.
    let interpretation = smiles::parse_str("CCO.C[C@H](C)CC", Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    let [first, second] = interpretation.components() else {
        panic!("two components");
    };
    assert!(first.report().issues().is_empty());
    let [issue] = second.report().issues() else {
        panic!("one issue: {:?}", second.report().issues());
    };
    assert_eq!(
        issue.message(),
        "The chirality mark on atom 5 is not read. The atom is no stereocenter."
    );
    assert_eq!(issue.severity(), Severity::Note);
    assert_eq!(issue.location(), Some(SourceLocation::at_column(1, 6)));
    assert_eq!(issue.atoms(), [TopologyAtomIndex::new(4)]);
    assert!(issue.residues().is_empty());
    // In the record's topology, the marked atom bonds three carbons.
    let topology = interpretation.into_topology().unwrap();
    let marked = topology.atom_at(TopologyAtomIndex::new(4)).unwrap();
    assert_eq!(marked.neighbors().count(), 3);
}
