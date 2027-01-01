//! What the perception steps compute and keep.

use kekule_chem::perception::aromaticity::AromaticityOptions;
use kekule_chem::perception::{aromaticity as aromaticity_api, Perception};
use kekule_core::math::Point3;
use kekule_core::molecule::BondOrder;
use kekule_core::topology::Rewrite;

use crate::support::{carbon, element_atom, read_smiles};

#[test]
fn default_perception_does_not_assign_coordinate_only_stereo() {
    let mut mol = kekule_core::topology::TopologyEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let left_carrier = mol
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    let right_carrier = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    mol.add_bond(left, right, BondOrder::Double).expect("bond");
    mol.add_bond(left, left_carrier, BondOrder::Single)
        .expect("left carrier");
    mol.add_bond(right, right_carrier, BondOrder::Single)
        .expect("right carrier");
    let positions = kekule_core::structure::Positions::from_angstrom(vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(1.0, -1.0, 0.0),
    ])
    .unwrap();
    let molecule = mol.finish().expect("valid molecule").0;

    Perception::perceive(&molecule)
        .expect("coordinate-only molecule should perceive discrete chemistry");

    assert_eq!(molecule.stereo_elements().count(), 0);

    let inferred = kekule_chem::stereo::coordinates::infer_coordinate_stereo(
        &molecule,
        &positions,
        &Default::default(),
    )
    .expect("direct coordinate inference should succeed");
    assert_eq!(inferred.elements.len(), 1);
    assert_eq!(molecule.stereo_elements().count(), 0);

    let Rewrite {
        topology: molecule,
        report: materialized,
        ..
    } = kekule_chem::stereo::coordinates::materialize_coordinate_stereo(
        &molecule,
        &positions,
        &Default::default(),
    )
    .expect("explicit coordinate materialization should succeed");
    assert_eq!(materialized.created_elements.len(), 1);
    assert_eq!(molecule.stereo_elements().count(), 1);
}

#[test]
fn direct_aromaticity_perception_accepts_localized_aromatic_input() {
    let molecule = read_smiles("c1ccccc1").expect("aromatic representation localizes");
    let mut perception = Perception::empty(&molecule);

    aromaticity_api::perceive_aromaticity(
        &molecule,
        &mut perception,
        &AromaticityOptions::default(),
    )
    .expect("localized aromatic representation should be perceived");

    assert!(molecule.bond_indices().all(|bond| perception
        .aromaticity()
        .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
        == Some(true)));
}
