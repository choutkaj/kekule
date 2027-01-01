//! Aromaticity of localized inputs: hydrogens assigned before aromaticity is
//! perceived.

use crate::support::read_smiles;
use kekule_chem::perception::aromaticity::{perceive_aromaticity, AromaticityOptions};
use kekule_chem::perception::valence::perceive_valence;
use kekule_chem::perception::Perception;
use kekule_core::molecule::Element;
use kekule_core::molecule::{Atom, BondOrder};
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
fn zero_bond_contributes_to_rdkit_unsaturation_degree() {
    let mut molecule = crate::support::read_smiles("C1=C=CC=C1").expect("cyclic allene");
    let (helium, zero) = crate::support::edit(&mut molecule, |editor| {
        let helium = editor
            .add_atom(Atom::new(Element::from_symbol("He").unwrap()))
            .unwrap();
        let zero = editor
            .add_bond_unpruned(AtomIndex::new(1), helium, BondOrder::Zero)
            .unwrap();
        (helium, zero)
    });
    let perception = Perception::perceive(&molecule).expect("zero bond model");

    // RDKit's raw graph degree includes the zero-order bond. The resulting
    // explicit-valence-minus-degree is one, so the two double bonds do not
    // trigger the multiple-unsaturation exclusion and donate two electrons.
    for atom in molecule.atom_indices() {
        assert_eq!(
            perception
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(atom)),
            Some(atom != helium)
        );
    }
    for bond in molecule.bond_indices() {
        assert_eq!(
            perception
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(bond)),
            Some(bond != zero)
        );
    }
}
