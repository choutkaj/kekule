//! Aromaticity of localized inputs: hydrogens assigned before aromaticity is
//! perceived.

use crate::support::read_smiles;
use kekule_chem::perception::aromaticity::{perceive_aromaticity, AromaticityOptions};
use kekule_chem::perception::valence::perceive_valence;
use kekule_chem::perception::Perception;

#[test]
fn canonical_localized_dye_assigns_nitrogen_hydrogens_before_aromaticity() {
    let input = "N2c1c(Nc3c2c6c(OS(=O)(=O)[O-])c7c(cccc7)c(OS(=O)(=O)[O-])c6cc3Cl)c4c(OS(=O)(=O)[O-])c5c(cccc5)c(OS(=O)(=O)[O-])c4cc1Cl";
    let molecule = read_smiles(input).expect("dye parses");
    let mut perception = Perception::empty(&molecule);
    let valence = perceive_valence(&molecule, &mut perception, Default::default());
    assert!(valence.is_ok(), "{valence:#?}");
    let valence_nitrogens = molecule
        .atoms()
        .filter(|(_, atom)| atom.element().symbol() == "N")
        .map(|(atom_id, _)| perception.implicit_hydrogens(&molecule, atom_id))
        .collect::<Vec<_>>();
    assert_eq!(valence_nitrogens, vec![Some(1), Some(1)]);
    assert!(perception.aromaticity().is_none());
    perceive_aromaticity(&molecule, &mut perception, AromaticityOptions::default())
        .expect("aromaticity");

    let nitrogens = molecule
        .atoms()
        .filter(|(_, atom)| atom.element().symbol() == "N")
        .map(|(atom_id, _)| {
            (
                perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(atom_id)),
                perception.implicit_hydrogens(&molecule, atom_id),
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(
        nitrogens,
        vec![(Some(false), Some(1)), (Some(false), Some(1))]
    );
}
