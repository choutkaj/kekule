//! Represented molecular identity: what equality compares, what perception
//! may add without changing it, and the stereo that identity outputs read.

use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_chem::stereo::cip::{assign_cip_descriptors, CipSkipped, CipSkippedReason};
use kekule_chem::stereo::cleanup::cleanup_stereo;
use kekule_chem::tautomers::{canonical_tautomer, enumerate_tautomers};
use kekule_core::stereo::StereoElementId;
use kekule_core::topology::Rewrite;
use kekule_core::topology::{AtomIndex, AtomSelection, Topology};

fn one_smiles(input: &str) -> Topology {
    let topology = smiles::read(input).expect("SMILES interprets");
    assert_eq!(topology.molecule_count(), 1);
    topology
}

#[test]
fn perception_is_reconstructible_and_not_part_of_represented_equality() {
    let represented = one_smiles("c1ccccc1");
    let perceived = represented.clone();
    let exported = Perception::perceive(&perceived).expect("benzene perceives");
    assert_ne!(exported, Perception::empty(&perceived));
    assert_eq!(perceived, represented);
    assert_eq!(
        Perception::perceive(&perceived).expect("benzene perceives again"),
        exported
    );
}

#[test]
fn represented_equality_ignores_adjacency_history_but_not_bond_chemistry() {
    let molecule = kekule_chem::smiles::read("CCC").unwrap();
    let atoms = molecule.atom_indices().collect::<Vec<_>>();
    let bond = molecule.bond_indices().next().unwrap();
    let mut editor = molecule.edit();
    editor.set_bond_endpoints(bond, atoms[0], atoms[2]).unwrap();
    assert_ne!(editor.clone().finish().unwrap().0, molecule);
    editor.set_bond_endpoints(bond, atoms[0], atoms[1]).unwrap();
    let (rewired, _) = editor.finish().unwrap();
    assert!(molecule.atoms().eq(rewired.atoms()));
    assert!(molecule.bonds().eq(rewired.bonds()));
    assert_ne!(
        molecule
            .incident_bonds(atoms[1])
            .unwrap()
            .map(|(id, _)| id)
            .collect::<Vec<_>>(),
        rewired
            .incident_bonds(atoms[1])
            .unwrap()
            .map(|(id, _)| id)
            .collect::<Vec<_>>()
    );
    assert_eq!(molecule, rewired);
}

/// The canonical SMILES of `topology` under its default perception.
fn canonical_smiles(topology: &Topology) -> String {
    let perception = Perception::perceive(topology).expect("the molecule perceives");
    smiles::write((topology, &perception)).expect("canonical SMILES writes")
}

/// 2-Butanol cut to 2-propanol: the subset keeps the stereo of a center that
/// two methyls make nonstereogenic, which cleanup removes.
fn cut_center() -> (Topology, Topology) {
    let butanol = one_smiles("C[C@@H](CC)O");
    let kept = [0, 1, 2, 4].map(AtomIndex::new);
    let selection = AtomSelection::from_atoms(butanol.clone(), kept).unwrap();
    let (cut, _) = butanol.subset(&selection).unwrap();
    assert_eq!(cut.stereo_elements().count(), 1);
    let Rewrite {
        topology: cleaned,
        report,
        ..
    } = cleanup_stereo(&cut).unwrap();
    assert_eq!(report.removed_elements, [StereoElementId::new(0)]);
    (cut, cleaned)
}

#[test]
fn canonical_smiles_reads_only_stereo_that_is_chemistry() {
    let (cut, cleaned) = cut_center();
    assert_eq!(canonical_smiles(&cut), "CC(C)O");
    assert_eq!(canonical_smiles(&cleaned), "CC(C)O");
    // A stereogenic one stays.
    assert_eq!(canonical_smiles(&one_smiles("C[C@@H](CC)O")), "CC[C@H](C)O");
}

/// CIP labels every stated configuration it can rank, the ones cleanup
/// would remove included; a center that a cut leaves with two equal
/// substituents is not one, with or without cleanup.
#[test]
fn cip_labels_no_center_a_cut_made_nonstereogenic() {
    let (cut, cleaned) = cut_center();
    let mut perception = Perception::perceive(&cut).unwrap();
    let report = assign_cip_descriptors(&cut, &mut perception).unwrap();
    assert!(report.assigned.is_empty());
    assert_eq!(
        report.skipped,
        [CipSkipped {
            element: StereoElementId::new(0),
            reason: CipSkippedReason::NotStereogenic,
        }]
    );
    assert_eq!(perception.cip().unwrap().cip_descriptors().count(), 0);
    let mut perception = Perception::perceive(&cleaned).unwrap();
    let report = assign_cip_descriptors(&cleaned, &mut perception).unwrap();
    assert!(report.assigned.is_empty() && report.skipped.is_empty());
}

#[test]
fn tautomers_leave_out_stereo_that_is_not_chemistry() {
    let (cut, cleaned) = cut_center();
    let from_cut = canonical_tautomer(&cut).unwrap();
    let from_cleaned = canonical_tautomer(&cleaned).unwrap();
    assert_eq!(from_cut.tautomer.topology, from_cleaned.tautomer.topology);
    assert_eq!(from_cut.tautomer.topology.stereo_elements().count(), 0);
    assert_eq!(
        from_cut.tautomer.canonical_smiles,
        from_cleaned.tautomer.canonical_smiles
    );
    // The input's element is reported as one no tautomer carries.
    assert_eq!(
        from_cut.cleared_stereo,
        [cut.stereo_element(StereoElementId::new(0)).unwrap().clone()]
    );
    assert!(from_cleaned.cleared_stereo.is_empty());
    let set = enumerate_tautomers(&cut).unwrap();
    assert_eq!(set.cleared_stereo(), from_cut.cleared_stereo);
}
