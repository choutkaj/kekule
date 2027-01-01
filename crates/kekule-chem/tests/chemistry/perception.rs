//! Ring membership and aromaticity of read molecules, and default perception,
//! which changes only perception state, never the represented molecule.

use kekule_chem::perception::aromaticity::AromaticityOptions;
use kekule_chem::perception::rings::RingPerceptionOptions;
use kekule_chem::perception::{aromaticity as aromaticity_api, rings as rings_api, Perception};
use kekule_core::math::Point3;
use kekule_core::molecule::BondOrder;
use kekule_core::properties::PropertyValue;
use kekule_core::stereo::{StereoGroup, StereoGroupKind};
use kekule_core::topology::{AtomIndex, BondIndex, Topology};

use crate::support::{
    perceive, read_smiles, represented_molecule_snapshot, ring_molecule, test_positions,
    tetrahedral_marked_graph,
};

fn aromatic_atom(perception: &Perception, atom: AtomIndex) -> bool {
    perception
        .aromaticity()
        .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
        == Some(true)
}

fn aromatic_bond(perception: &Perception, bond: BondIndex) -> bool {
    perception
        .aromaticity()
        .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
        == Some(true)
}

fn fully_perceived_aromatic_stereo_fixture() -> (Topology, Perception) {
    let molecule = read_smiles("c1ccccc1[C@H](F)Cl").expect("aromatic stereo fixture should parse");
    let mut perception = perceive(&molecule).expect("default perception should succeed");
    let report = kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
        .expect("CIP assignment should succeed");
    assert!(!report.assigned.is_empty());
    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
    assert!(perception.cip().is_some());
    (molecule, perception)
}

#[test]
fn ring_membership_reperception_preserves_valence_and_clears_downstream_sections() {
    let (molecule, mut perception) = fully_perceived_aromatic_stereo_fixture();
    let valence = perception.valence().expect("installed valence").clone();

    rings_api::perceive_rings(
        &molecule,
        &mut perception,
        &RingPerceptionOptions::membership_only(),
    )
    .expect("membership perception cannot fail");
    let membership = perception
        .rings()
        .map(|rings| rings.membership())
        .expect("rings installed")
        .clone();

    assert_eq!(perception.valence(), Some(&valence));
    let rings = perception.rings().expect("membership installed");
    assert_eq!(rings.membership(), &membership);
    assert!(rings.basis().is_none());
    assert!(perception.aromaticity().is_none());
    assert!(perception.cip().is_none());
}

#[test]
fn ring_basis_reperception_preserves_valence_and_clears_downstream_sections() {
    let (molecule, mut perception) = fully_perceived_aromatic_stereo_fixture();
    let valence = perception.valence().expect("installed valence").clone();

    rings_api::perceive_rings(
        &molecule,
        &mut perception,
        &RingPerceptionOptions::default(),
    )
    .expect("ring basis perception should succeed");
    let ring_set = perception
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("rings installed")
        .clone();

    assert_eq!(perception.valence(), Some(&valence));
    assert_eq!(
        perception.rings().and_then(|rings| rings.ring_set()),
        Some(&ring_set)
    );
    let basis = perception.rings().and_then(|rings| rings.basis()).unwrap();
    assert!(!basis.used_depth_first_fallback());
    assert!(perception.aromaticity().is_none());
    assert!(perception.cip().is_none());
}

#[test]
fn aromaticity_marks_benzene_like_ring() {
    let (mol, atoms, bonds) = ring_molecule(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );

    let mut perception = Perception::empty(&mol);
    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("benzene should be supported");

    assert!(perception.aromaticity().is_some());
    assert!(atoms.iter().all(|atom| aromatic_atom(&perception, *atom)));
    assert!(bonds.iter().all(|bond| aromatic_bond(&perception, *bond)));
}

#[test]
fn perceive_does_not_infer_or_materialize_coordinate_stereo() {
    let (graph, _center, _carriers, _) = tetrahedral_marked_graph();
    let positions = test_positions(vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 1.0),
        Point3::new(1.0, -1.0, -1.0),
        Point3::new(-1.0, 1.0, -1.0),
        Point3::new(-1.0, -1.0, 1.0),
    ]);
    let molecule = graph.finish().expect("coordinate fixture publishes").0;

    Perception::of(&molecule).expect("ordinary workflow should succeed");

    assert!(molecule.stereo_elements().next().is_none());
    assert_eq!(
        kekule_chem::stereo::coordinates::infer_coordinate_stereo(
            &molecule,
            &positions,
            &Default::default()
        )
        .expect("separate coordinate inference")
        .elements
        .len(),
        1
    );
}

#[test]
fn aromaticity_evaluates_larger_simple_rings_like_rdkit() {
    let alternating_ten = [
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
    ];
    let (ten_member, ten_atoms, ten_bonds) = ring_molecule(&["C"; 10], &alternating_ten);

    let mut ten_member_perception = Perception::empty(&ten_member);
    aromaticity_api::perceive_aromaticity(
        &ten_member,
        &mut ten_member_perception,
        &AromaticityOptions::default(),
    )
    .expect("10 pi-electron annulene-like ring should be supported");

    assert!(ten_atoms
        .iter()
        .all(|atom| aromatic_atom(&ten_member_perception, *atom)));
    assert!(ten_bonds
        .iter()
        .all(|bond| aromatic_bond(&ten_member_perception, *bond)));

    let alternating_twelve = [
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
    ];
    let (twelve_member, twelve_atoms, twelve_bonds) =
        ring_molecule(&["C"; 12], &alternating_twelve);

    let mut twelve_member_perception = Perception::empty(&twelve_member);
    aromaticity_api::perceive_aromaticity(
        &twelve_member,
        &mut twelve_member_perception,
        &AromaticityOptions::default(),
    )
    .expect("12 pi-electron annulene-like ring should be supported");

    assert!(twelve_atoms
        .iter()
        .all(|atom| !aromatic_atom(&twelve_member_perception, *atom)));
    assert!(twelve_bonds
        .iter()
        .all(|bond| !aromatic_bond(&twelve_member_perception, *bond)));
}

#[test]
fn aromaticity_leaves_cyclohexane_and_cyclobutadiene_non_aromatic() {
    let (cyclohexane, atoms, bonds) =
        ring_molecule(&["C", "C", "C", "C", "C", "C"], &[BondOrder::Single; 6]);
    let mut cyclohexane_perception = Perception::empty(&cyclohexane);
    aromaticity_api::perceive_aromaticity(
        &cyclohexane,
        &mut cyclohexane_perception,
        &AromaticityOptions::default(),
    )
    .expect("cyclohexane should be supported");
    assert!(atoms
        .iter()
        .all(|atom| !aromatic_atom(&cyclohexane_perception, *atom)));
    assert!(bonds
        .iter()
        .all(|bond| !aromatic_bond(&cyclohexane_perception, *bond)));

    let (cyclobutadiene, atoms, bonds) = ring_molecule(
        &["C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    let mut cyclobutadiene_perception = Perception::empty(&cyclobutadiene);
    aromaticity_api::perceive_aromaticity(
        &cyclobutadiene,
        &mut cyclobutadiene_perception,
        &AromaticityOptions::default(),
    )
    .expect("cyclobutadiene should be supported");
    assert!(atoms
        .iter()
        .all(|atom| !aromatic_atom(&cyclobutadiene_perception, *atom)));
    assert!(bonds
        .iter()
        .all(|bond| !aromatic_bond(&cyclobutadiene_perception, *bond)));
}

#[test]
fn aromaticity_supports_heteroaromatic_ring() {
    let (furan_like, atoms, bonds) = ring_molecule(
        &["O", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );

    let mut furan_like_perception = Perception::empty(&furan_like);
    aromaticity_api::perceive_aromaticity(
        &furan_like,
        &mut furan_like_perception,
        &AromaticityOptions::default(),
    )
    .expect("furan-like ring should be supported");

    assert!(atoms
        .iter()
        .all(|atom| aromatic_atom(&furan_like_perception, *atom)));
    assert!(bonds
        .iter()
        .all(|bond| aromatic_bond(&furan_like_perception, *bond)));
}

#[test]
fn aromaticity_supports_phosphorus_lone_pair_donor_ring() {
    let (phosphole_like, atoms, bonds) = ring_molecule(
        &["P", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );

    let mut phosphole_like_perception = Perception::empty(&phosphole_like);
    aromaticity_api::perceive_aromaticity(
        &phosphole_like,
        &mut phosphole_like_perception,
        &AromaticityOptions::default(),
    )
    .expect("phosphole-like ring should be supported");

    assert!(atoms
        .iter()
        .all(|atom| aromatic_atom(&phosphole_like_perception, *atom)));
    assert!(bonds
        .iter()
        .all(|bond| aromatic_bond(&phosphole_like_perception, *bond)));
}

#[test]
fn aromaticity_rejects_neutral_saturated_carbon_in_conjugated_ring() {
    let (mol, atoms, bonds) = ring_molecule(
        &["C", "C", "C", "C", "C"],
        &[
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );

    let mut perception = Perception::empty(&mol);
    aromaticity_api::perceive_aromaticity(&mol, &mut perception, &AromaticityOptions::default())
        .expect("cyclopentadiene should be supported");

    assert!(atoms.iter().all(|atom| !aromatic_atom(&perception, *atom)));
    assert!(bonds.iter().all(|bond| !aromatic_bond(&perception, *bond)));
}

#[test]
fn discrete_chemical_perception_changes_only_perception_state() {
    let mut molecule =
        read_smiles("F[C@](Cl)(Br)c1cc[nH]c1").expect("heteroaromatic stereo fixture should parse");

    let atom_ids = molecule.atom_indices().collect::<Vec<_>>();
    let annotated_atom = atom_ids[0];
    let annotated_bond = molecule.bond_indices().next().expect("fixture bond");
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            String::from("perception_purity_fixture"),
            PropertyValue::String("molecule property".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .atoms_mut()
        .set_value(
            String::from("atom_note"),
            annotated_atom,
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    molecule
        .properties_mut()
        .bonds_mut()
        .set_value(
            String::from("bond_note"),
            annotated_bond,
            Some(PropertyValue::Int(7)),
        )
        .unwrap();

    let stereo_element = molecule
        .stereo_element_ids()
        .next()
        .expect("direct SMILES stereo element");
    crate::support::edit(&mut molecule, |editor| {
        editor
            .add_stereo_group(StereoGroup {
                kind: StereoGroupKind::Absolute,
                members: vec![stereo_element],
            })
            .expect("valid absolute stereo group");
    });

    let represented_before = represented_molecule_snapshot(&molecule);

    let perception = Perception::of(&molecule).expect("default perception");

    assert_eq!(represented_molecule_snapshot(&molecule), represented_before);
    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
    assert_eq!(molecule.stereo_elements().count(), 1);
    assert_eq!(molecule.stereo_groups().count(), 1);
}
