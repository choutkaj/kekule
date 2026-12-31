//! Residues that are alternatives as a whole: a ligand, ion or water whose
//! atoms all carry one alternate-location label, modelled at the place of
//! atoms of another label.
//!
//! The inhibitor and the sulfate are an excerpt of entry 4BD0 (see
//! `fixtures/pdb/provenance.toml`).

use kekule_io::formats::*;
use kekule_io::mmcif::{self, MmcifDocument};
use kekule_io::pdb;

use crate::support::{fixture, has_issue};

/// Serine 70 of 4BD0 with the inhibitor bound to it (label `A`, occupancy
/// 0.67) and the sulfate modelled at the same place (label `B`, 0.33).
fn site() -> pdb::PdbDocument {
    let text = std::fs::read_to_string(fixture("pdb/excerpts/4BD0-site.pdb")).unwrap();
    pdb::parse_str(&text, Default::default()).unwrap()
}

fn read(document: &pdb::PdbDocument, policy: AltLocPolicy) -> StructureInterpretation {
    document
        .interpret(StructureInterpretOptions {
            altloc_policy: policy,
            ..StructureInterpretOptions::default()
        })
        .unwrap()
}

fn components(result: &StructureInterpretation) -> Vec<String> {
    let mut names = result
        .structure()
        .topology()
        .residues()
        .map(|residue| residue.name().to_owned())
        .collect::<Vec<_>>();
    names.dedup();
    names
}

/// Each residue left out as another's alternative: its component and label,
/// then the component and label kept at its place, as its decision states
/// them. Its issue names the same, as
/// `<residue> (component "SO4") has only alternate location "B" and is not
/// read. Alternate location "A" of <residue> (component "BZB") is kept at its
/// place.`
fn left_out(result: &StructureInterpretation) -> Vec<[String; 4]> {
    let decided = result
        .report()
        .alternate_locations
        .iter()
        .filter_map(|decision| match &decision.reason {
            AltLocSelectionReason::ResidueOmitted {
                kept_component_id,
                kept_label,
                ..
            } => {
                assert_eq!(decision.available_labels.len(), 1);
                Some([
                    decision.component_id.to_owned(),
                    decision.available_labels[0].clone(),
                    kept_component_id.clone(),
                    kept_label.clone(),
                ])
            }
            _ => None,
        })
        .collect::<Vec<_>>();
    assert_eq!(decided, left_out_issues(result));
    decided
}

/// [`left_out`] as the issues' messages name it.
fn left_out_issues(result: &StructureInterpretation) -> Vec<[String; 4]> {
    let quoted = |text: &str, after: &str| -> String {
        let (_, rest) = text.split_once(after).unwrap();
        rest.split_once('"').unwrap().0.to_owned()
    };
    result
        .report()
        .issues
        .iter()
        .map(|issue| issue.message())
        .filter(|message| message.contains(" and is not read. Alternate location "))
        .map(|message| {
            let (omitted, kept) = message.split_once(" is not read. ").unwrap();
            assert!(kept.ends_with(") is kept at its place."), "{message}");
            [
                quoted(omitted, "(component \""),
                quoted(omitted, "has only alternate location \""),
                quoted(kept, "(component \""),
                quoted(kept, "Alternate location \""),
            ]
        })
        .collect()
}

fn strings<const N: usize>(names: [&str; N]) -> [String; N] {
    names.map(str::to_owned)
}

#[test]
fn a_sulfate_at_the_place_of_a_more_occupied_inhibitor_is_left_out() {
    let result = read(&site(), AltLocPolicy::HighestOccupancy);
    assert_eq!(components(&result), ["SER", "BZB"]);
    assert_eq!(left_out(&result), [strings(["SO4", "B", "BZB", "A"])]);
    // The report says which rows were left out, and the kept atoms say
    // which label they had.
    let decisions = &result.report().alternate_locations;
    let sulfate = decisions
        .iter()
        .find(|decision| decision.component_id == "SO4")
        .unwrap();
    let inhibitor = decisions
        .iter()
        .find(|decision| decision.component_id == "BZB")
        .unwrap();
    assert_eq!(
        sulfate.reason,
        AltLocSelectionReason::ResidueOmitted {
            kept: inhibitor.residue.clone(),
            kept_component_id: "BZB".to_owned(),
            kept_label: "A".to_owned(),
        }
    );
    assert_eq!(inhibitor.selected_labels, ["A"]);
    assert_eq!(sulfate.available_labels, ["B"]);
    assert!(sulfate.selected_labels.is_empty());
    assert_eq!(sulfate.omitted_source_lines.len(), 5);
    let labels = result
        .provenance()
        .atoms()
        .iter()
        .flatten()
        .filter(|atom| atom.component_id() == "BZB")
        .map(|atom| atom.selected_alternate_location())
        .collect::<Vec<_>>();
    assert_eq!(labels, [Some("A"); 12]);
}

#[test]
fn the_preferred_label_decides_which_residue_stays() {
    let result = read(&site(), AltLocPolicy::PreferLabel("B".into()));
    assert_eq!(components(&result), ["SER", "SO4"]);
    assert_eq!(left_out(&result), [strings(["BZB", "A", "SO4", "B"])]);
}

#[test]
fn a_selection_can_keep_every_residue() {
    let kept = AltLocSelection {
        overlapping_residues_kept: true,
        ..AltLocSelection::default()
    };
    let result = read(&site(), AltLocPolicy::Configured(kept));
    assert_eq!(components(&result), ["SER", "BZB", "SO4"]);
    assert_eq!(left_out(&result), Vec::<[String; 4]>::new());
}

#[test]
fn an_override_reads_the_residue_it_names_and_the_other_gives_way() {
    let document = site();
    let sulfate = document
        .alternate_locations()
        .unwrap()
        .into_iter()
        .find(|residue| residue.labels == ["B"])
        .unwrap();
    let mut selection = AltLocSelection::default();
    selection
        .overrides
        .insert(sulfate.residue.clone(), "B".into());
    let result = read(&document, AltLocPolicy::Configured(selection));
    assert_eq!(components(&result), ["SER", "SO4"]);
    assert_eq!(left_out(&result), [strings(["BZB", "A", "SO4", "B"])]);
}

fn rows(rows: &str) -> MmcifDocument {
    mmcif::parse_str(
        &format!(
            "data_alternatives\nloop_\n\
_atom_site.group_PDB\n\
_atom_site.id\n\
_atom_site.type_symbol\n\
_atom_site.label_atom_id\n\
_atom_site.label_comp_id\n\
_atom_site.label_asym_id\n\
_atom_site.auth_seq_id\n\
_atom_site.label_alt_id\n\
_atom_site.occupancy\n\
_atom_site.Cartn_x\n\
_atom_site.Cartn_y\n\
_atom_site.Cartn_z\n{rows}\n"
        ),
        Default::default(),
    )
    .unwrap()
}

fn interpret(document: &MmcifDocument, policy: AltLocPolicy) -> StructureInterpretation {
    document
        .interpret(StructureInterpretOptions {
            altloc_policy: policy,
            ..StructureInterpretOptions::default()
        })
        .unwrap()
}

// Synthetic coordinates: focused regressions of one rule each.

/// A serine side chain in two conformations, and a water with label `B`
/// where the hydroxyl of conformation `A` is.
const WATER_AT_A_SIDE_CHAIN: &str = "\
ATOM 1 C CA SER A 1 . 1.0 0 0 0
ATOM 2 C CB SER A 1 . 1.0 1.5 0 0
ATOM 3 O OG SER A 1 A 0.6 2.2 1.2 0
ATOM 4 O OG SER A 1 B 0.4 2.2 -1.2 0
HETATM 5 O O HOH W 101 B 0.4 2.6 1.6 0";

#[test]
fn a_water_at_the_place_of_a_kept_side_chain_conformation_is_left_out() {
    let document = rows(WATER_AT_A_SIDE_CHAIN);
    let result = interpret(&document, AltLocPolicy::HighestOccupancy);
    assert_eq!(result.structure().atom_count(), 3);
    assert_eq!(left_out(&result), [strings(["HOH", "B", "SER", "A"])]);
    // With the other conformation the water has its place.
    let other = interpret(&document, AltLocPolicy::PreferLabel("B".into()));
    assert_eq!(other.structure().atom_count(), 4);
    assert_eq!(left_out(&other), Vec::<[String; 4]>::new());
}

#[test]
fn of_two_waters_at_one_place_the_more_occupied_stays() {
    let document = rows(
        "HETATM 1 O O HOH W 101 A 0.3 0 0 0\n\
         HETATM 2 O O HOH W 102 B 0.7 0.9 0 0\n\
         HETATM 3 O O HOH W 103 B 0.7 5.0 0 0",
    );
    let result = interpret(&document, AltLocPolicy::HighestOccupancy);
    assert_eq!(result.structure().atom_count(), 2);
    assert_eq!(left_out(&result), [strings(["HOH", "A", "HOH", "B"])]);
    // Equal occupancies keep the first label, which no issue reports.
    let tied = rows(
        "HETATM 1 O O HOH W 101 A 0.5 0 0 0\n\
         HETATM 2 O O HOH W 102 B 0.5 0.9 0 0",
    );
    let result = interpret(&tied, AltLocPolicy::HighestOccupancy);
    assert_eq!(left_out(&result), [strings(["HOH", "B", "HOH", "A"])]);
    assert!(!has_issue(&result.report().issues, "equal occupancy"));
}

#[test]
fn waters_without_labels_are_both_read_however_near() {
    let document = rows(
        "HETATM 1 O O HOH W 101 . 0.5 0 0 0\n\
         HETATM 2 O O HOH W 102 . 0.5 0.9 0 0",
    );
    let result = interpret(&document, AltLocPolicy::HighestOccupancy);
    assert_eq!(result.structure().atom_count(), 2);
    assert!(!has_issue(
        &result.report().issues,
        "and is not read. Alternate location "
    ));
}

#[test]
fn a_water_bound_to_the_hydrogen_of_a_kept_conformation_is_read() {
    // The hydroxyl hydrogen of conformation `A` lies 1.7 Å from the water
    // it binds, the oxygens 2.7 Å apart: hydrogens take no place.
    let document = rows(
        "ATOM 1 C CA SER A 1 . 1.0 0 0 0\n\
         ATOM 2 C CB SER A 1 . 1.0 1.5 0 0\n\
         ATOM 3 O OG SER A 1 A 0.6 2.2 1.2 0\n\
         ATOM 4 H HG SER A 1 A 0.6 2.2 2.16 0\n\
         ATOM 5 O OG SER A 1 B 0.4 2.2 -1.2 0\n\
         HETATM 6 O O HOH W 101 B 0.4 2.2 3.9 0",
    );
    let result = interpret(&document, AltLocPolicy::HighestOccupancy);
    assert_eq!(result.structure().atom_count(), 5);
    assert_eq!(left_out(&result), Vec::<[String; 4]>::new());
}

#[test]
fn a_labelled_residue_with_a_place_of_its_own_is_read() {
    // A hydrogen bond's distance from the kept conformation is no overlap.
    let document = rows(&WATER_AT_A_SIDE_CHAIN.replace("2.6 1.6 0", "2.2 3.9 0"));
    let result = interpret(&document, AltLocPolicy::HighestOccupancy);
    assert_eq!(result.structure().atom_count(), 4);
    assert_eq!(left_out(&result), Vec::<[String; 4]>::new());
}

#[test]
fn a_polymer_residue_with_one_label_is_read_beside_its_neighbours_alternative() {
    // The nitrogen of the next residue has one label and lies at bonding
    // distance from the carbonyl carbon of the other.
    let document = rows(
        "ATOM 1 C CA GLY A 1 . 1.0 0 0 0\n\
         ATOM 2 C C GLY A 1 A 0.5 1.5 0 0\n\
         ATOM 3 C C GLY A 1 B 0.5 1.5 0.4 0\n\
         ATOM 4 N N ALA A 2 B 0.5 2.8 0.4 0\n\
         ATOM 5 C CA ALA A 2 B 0.5 3.6 1.6 0",
    );
    let result = interpret(&document, AltLocPolicy::HighestOccupancy);
    assert_eq!(result.structure().atom_count(), 4);
    assert_eq!(left_out(&result), Vec::<[String; 4]>::new());
}
