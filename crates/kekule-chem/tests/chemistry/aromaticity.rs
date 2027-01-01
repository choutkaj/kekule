//! Aromaticity of localized inputs: hydrogens assigned before aromaticity is
//! perceived, and a represented molecule that perception leaves unchanged.

use crate::support::read_smiles;
use kekule_chem::perception::aromaticity::{perceive_aromaticity, AromaticityOptions};
use kekule_chem::perception::valence::perceive_valence;
use kekule_chem::perception::Perception;
use kekule_chem::perception::{aromaticity as aromaticity_api, valence as valence_api};
use kekule_core::math::Point3;
use kekule_core::properties::PropertyValue;
use kekule_core::topology::AtomIndex;

#[test]
fn canonical_localized_dye_assigns_nitrogen_hydrogens_before_aromaticity() {
    let input = "N2c1c(Nc3c2c6c(OS(=O)(=O)[O-])c7c(cccc7)c(OS(=O)(=O)[O-])c6cc3Cl)c4c(OS(=O)(=O)[O-])c5c(cccc5)c(OS(=O)(=O)[O-])c4cc1Cl";
    let molecule = read_smiles(input).expect("dye parses");
    let mut perception = Perception::empty(&molecule);
    let valence = perceive_valence(&molecule, &mut perception, &Default::default());
    assert!(valence.is_ok(), "{valence:#?}");
    let valence_nitrogens = molecule
        .atoms()
        .filter(|(_, atom)| atom.element().symbol() == "N")
        .map(|(atom_id, _)| perception.implicit_hydrogens(atom_id))
        .collect::<Vec<_>>();
    assert_eq!(valence_nitrogens, vec![Some(1), Some(1)]);
    assert!(perception.aromaticity().is_none());
    perceive_aromaticity(&molecule, &mut perception, &AromaticityOptions::default())
        .expect("aromaticity");

    let nitrogens = molecule
        .atoms()
        .filter(|(_, atom)| atom.element().symbol() == "N")
        .map(|(atom_id, _)| {
            (
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(atom_id)),
                perception.implicit_hydrogens(atom_id),
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(
        nitrogens,
        vec![(Some(false), Some(1)), (Some(false), Some(1))]
    );
}

#[test]
fn aromaticity_perception_preserves_complete_primary_representation() {
    let mut molecule =
        read_smiles("C1=CC=CC=C1[C@H](F)C/C=C/Cl").expect("localized stereo fixture should parse");
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            String::from("source"),
            PropertyValue::String("fixture".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .atoms_mut()
        .set_value(
            String::from("label"),
            AtomIndex::new(0),
            Some(PropertyValue::Int(7)),
        )
        .unwrap();
    let first_bond = molecule.bond_ids().next().expect("first bond");
    molecule
        .properties_mut()
        .bonds_mut()
        .set_value(
            String::from("source"),
            first_bond,
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    let positions = kekule_core::structure::Positions::from_angstrom(
        molecule
            .atom_ids()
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
