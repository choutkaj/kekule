use super::*;
use crate::perception::rings::perceive_rings;
use crate::perception::rings::RingPerceptionOptions;
use crate::perception::valence::perceive_valence;
use crate::perception::Perceived;
use crate::perception::Perception;
use kekule_core::molecule::Element;

#[test]
fn huckel_electron_count_does_not_narrow_large_candidate_systems() {
    let donors = vec![AromaticElectronDonorType::One; 130];

    assert_eq!(huckel_electron_count_for_donors(&donors), Some(130));
}

#[test]
fn neutral_carbon_radical_can_complete_an_aromatic_sextet() {
    let mut molecule =
        crate::test_fixtures::read_smiles("C1=CC(=CC=[C]1)N").expect("aminophenyl radical parses");
    crate::test_fixtures::edit(&mut molecule, |editor| {
        editor
            .atom_mut(AtomIndex::new(5))
            .expect("source-selected radical carbon")
            .set_radical(AtomRadical::new(1, Some(2)));
    });
    let mut perception = Perception::empty(&molecule);
    let valence = perceive_valence(&molecule, &mut perception, &Default::default());
    assert!(valence.is_ok(), "{valence:#?}");
    perceive_rings(
        &molecule,
        &mut perception,
        &RingPerceptionOptions::default(),
    )
    .expect("ring perception");
    let radical = molecule
        .atoms()
        .find_map(|(id, atom)| atom.radical().is_some().then_some(id))
        .expect("radical carbon");
    let radical_atom = molecule.atom(radical).expect("radical atom");
    let donor = rdkit_localized_atom_donor_type(
        Perceived::new(&molecule, &perception).unwrap(),
        radical,
        radical_atom,
    );
    assert_eq!(donor, AromaticElectronDonorType::One);
    assert!(atom_is_rdkit_aromatic_candidate_for_donor(
        Perceived::new(&molecule, &perception).unwrap(),
        radical,
        radical_atom,
        donor,
    ));

    perceive_aromaticity(&molecule, &mut perception, &AromaticityOptions::default())
        .expect("aromaticity perception");

    assert_eq!(
        molecule
            .atoms()
            .filter(|(atom_id, atom)| {
                atom.element().symbol() == "C"
                    && perception
                        .aromaticity()
                        .map(|aromaticity| aromaticity.atom_is_aromatic(*atom_id))
                        == Some(true)
            })
            .count(),
        6
    );
}

#[test]
fn zero_electron_carbon_with_exocyclic_multiple_bond_is_vacant() {
    let mut molecule = crate::test_fixtures::read_smiles("C1(=O)C=CC=CC=C1").expect("tropone");
    crate::test_fixtures::edit(&mut molecule, |editor| {
        editor
            .atom_mut(AtomIndex::new(0))
            .unwrap()
            .set_radical(AtomRadical::new(1, Some(2)));
    });
    let mut perception = Perception::empty(&molecule);
    perceive_rings(
        &molecule,
        &mut perception,
        &RingPerceptionOptions::default(),
    )
    .expect("rings");
    let atom = molecule.atom(AtomIndex::new(0)).unwrap();
    assert_eq!(
        count_rdkit_like_atom_pi_electrons(
            Perceived::new(&molecule, &perception).unwrap(),
            AtomIndex::new(0),
            atom
        ),
        Some(0)
    );
    assert_eq!(
        rdkit_localized_atom_donor_type(
            Perceived::new(&molecule, &perception).unwrap(),
            AtomIndex::new(0),
            atom
        ),
        AromaticElectronDonorType::Vacant
    );

    // Matches Kekulize(clearAromaticFlags=True), setting atom zero's
    // radical count to one, then SetAromaticity in RDKit 2026.03.3.
    perceive_aromaticity(&molecule, &mut perception, &AromaticityOptions::default())
        .expect("aromaticity");
    for atom in molecule.atom_indices() {
        assert_eq!(
            perception
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(atom)),
            Some(atom.index() != 1)
        );
    }
    for (bond_id, bond) in molecule.bonds() {
        let (left, right) = bond.endpoints();
        assert_eq!(
            perception
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(bond_id)),
            Some(left.index() != 1 && right.index() != 1)
        );
    }
}

#[test]
fn zero_bond_contributes_to_rdkit_unsaturation_degree() {
    let mut molecule = crate::test_fixtures::read_smiles("C1=C=CC=C1").expect("cyclic allene");
    let (helium, zero) = crate::test_fixtures::edit(&mut molecule, |editor| {
        let helium = editor
            .add_atom(Atom::new(Element::from_symbol("He").unwrap()))
            .unwrap();
        let zero = editor
            .add_bond_unpruned(AtomIndex::new(1), helium, BondOrder::Zero)
            .unwrap();
        (helium, zero)
    });
    let perception = Perception::of(&molecule).expect("zero bond model");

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

mod fused;
