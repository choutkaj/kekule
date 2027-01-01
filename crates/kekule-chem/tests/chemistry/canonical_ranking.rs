//! Canonical atom ranks across spellings and atom orders.

use kekule_chem::descriptors;
use kekule_core::topology::AtomIndex;

use crate::support::{perceive, read_smiles};

#[test]
fn canonical_ranking_groups_symmetric_atoms() {
    let molecule = read_smiles("CC(C)C").expect("isobutane parses");
    let perception = perceive(&molecule).expect("isobutane perceives");

    let ranking = descriptors::canonical_atom_ranking(&molecule, &perception).unwrap();

    assert_eq!(ranking.rank_count(), 2);
    assert_eq!(
        ranking.rank_of(AtomIndex::new(0)),
        ranking.rank_of(AtomIndex::new(2))
    );
    assert_eq!(
        ranking.rank_of(AtomIndex::new(0)),
        ranking.rank_of(AtomIndex::new(3))
    );
    assert_ne!(
        ranking.rank_of(AtomIndex::new(0)),
        ranking.rank_of(AtomIndex::new(1))
    );
}

#[test]
fn canonical_ranking_uses_isotope_hydrogens_and_atom_maps() {
    let molecule = read_smiles("[13CH3:7][CH3]").expect("mapped isotope molecule parses");
    let perception = perceive(&molecule).expect("mapped isotope molecule perceives");

    let ranking = descriptors::canonical_atom_ranking(&molecule, &perception).unwrap();

    assert_ne!(
        ranking.rank_of(AtomIndex::new(0)),
        ranking.rank_of(AtomIndex::new(1))
    );
}

#[test]
fn canonical_ranking_propagates_chemical_equivalence_across_hydrogen_spellings() {
    for source in ["[CH3]CC", "C[CH2]C", "CC[CH3]"] {
        let molecule = read_smiles(source).expect("propane parses");
        let perception = perceive(&molecule).expect("propane perceives");
        let ranking = descriptors::canonical_atom_ranking(&molecule, &perception).unwrap();
        assert_eq!(ranking.rank_count(), 2, "{source}");
        assert_eq!(
            ranking.rank_of(AtomIndex::new(0)),
            ranking.rank_of(AtomIndex::new(2)),
            "{source}"
        );
    }
    let molecule = read_smiles("[CH2]CC").expect("different hydrogen count parses");
    let perception = perceive(&molecule).expect("different hydrogen count perceives");
    let ranking = descriptors::canonical_atom_ranking(&molecule, &perception).unwrap();
    assert_eq!(ranking.rank_count(), 3);
}

#[test]
fn canonical_ranking_ignores_kekule_choice_for_perceived_aromatic_bonds() {
    let molecule = read_smiles("c1ccc2ccccc2c1").expect("naphthalene parses");
    let perception = perceive(&molecule).expect("naphthalene perceives");

    let ranking = descriptors::canonical_atom_ranking(&molecule, &perception).unwrap();

    assert_eq!(ranking.rank_count(), 3);
}
