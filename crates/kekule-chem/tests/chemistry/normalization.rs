//! Normalization of charge-separated and hypervalent groups.

use kekule_chem::perception::aromaticity::AromaticityOptions;
use kekule_chem::perception::{aromaticity as aromaticity_api, valence as valence_api, Perception};
use kekule_core::math::Point3;
use kekule_core::properties::{PropertyKey, PropertyValue};
use kekule_core::topology::AtomIndex;

use crate::support::read_smiles;

#[test]
fn aromaticity_perception_preserves_complete_primary_representation() {
    let mut molecule =
        read_smiles("C1=CC=CC=C1[C@H](F)C/C=C/Cl").expect("localized stereo fixture should parse");
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("source").unwrap(),
            PropertyValue::String("fixture".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .atoms_mut()
        .set_value(
            PropertyKey::new("label").unwrap(),
            AtomIndex::new(0),
            Some(PropertyValue::Int(7)),
        )
        .unwrap();
    let first_bond = molecule.bond_indices().next().expect("first bond");
    molecule
        .properties_mut()
        .bonds_mut()
        .set_value(
            PropertyKey::new("source").unwrap(),
            first_bond,
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    let positions = kekule_core::structure::Positions::from_angstrom(
        molecule
            .atom_indices()
            .map(|atom_id| Point3::new(atom_id.index() as f64, 0.0, 0.0))
            .collect::<Vec<_>>(),
    )
    .expect("valid positions");
    assert!(molecule.stereo_elements().next().is_some());
    assert_eq!(positions.len(), molecule.atom_count());
    let mut perception = Perception::empty(&molecule);
    valence_api::perceive_valence(&molecule, &mut perception, &Default::default())
        .expect("valence perception");

    let represented_before = molecule.clone();
    aromaticity_api::perceive_aromaticity(
        &molecule,
        &mut perception,
        &AromaticityOptions::default(),
    )
    .expect("aromaticity perception");
    let represented_after = molecule.clone();

    assert_eq!(represented_after, represented_before);
    assert!(perception.aromaticity().is_some());
}
