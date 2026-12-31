//! Rotatable bonds: the resonance restriction and invariance under
//! materialized hydrogens and tombstoned slots.

use kekule_chem::descriptors::{self, RotatableBondOptions};
use kekule_chem::perception::Perception;
use kekule_core::topology::{AtomIndex, BondIndex};

use crate::support::read_smiles;

fn detected(smiles: &str) -> Vec<BondIndex> {
    detected_with_options(smiles, RotatableBondOptions::STRICT)
}

fn detected_with_options(smiles: &str, options: RotatableBondOptions) -> Vec<BondIndex> {
    let molecule = read_smiles(smiles).expect("rotatable-bond test SMILES should interpret");
    descriptors::rotatable_bonds(&molecule, options)
        .unwrap()
        .bond_ids()
        .to_vec()
}

#[test]
fn resonance_restriction_does_not_require_a_neutral_double_bond_partner() {
    for smiles in [
        "CC(=N)OC",
        "CC(=[NH2+])OC",
        "CC(=[N-])OC",
        "CC(=[NH2+])SC",
        "CC(=[NH2+])NC",
    ] {
        let mut molecule = read_smiles(smiles).expect("valid imidate or amidine");
        let axis = molecule
            .bond_between(AtomIndex::new(1), AtomIndex::new(3))
            .expect("valid atoms");
        for materialize in [false, true] {
            if materialize {
                let perception = Perception::of(&molecule).expect("valid valence");
                kekule_chem::hydrogens::add_hydrogens(
                    &mut molecule,
                    &perception,
                    Default::default(),
                )
                .expect("materialize hydrogens");
            }
            assert!(
                descriptors::rotatable_bonds(&molecule, RotatableBondOptions::STRICT)
                    .unwrap()
                    .is_empty(),
                "{smiles}, materialized hydrogens: {materialize}"
            );
            assert!(descriptors::rotatable_bonds(
                &molecule,
                RotatableBondOptions {
                    include_resonance_restricted_bonds: true,
                    ..RotatableBondOptions::STRICT
                }
            )
            .unwrap()
            .contains(axis));
        }
    }
    // The restriction does not extend to the following alkyl bond.
    for smiles in ["CC(=[NH2+])OCC", "CC(=[NH2+])SCC"] {
        assert_eq!(detected(smiles), vec![BondIndex::new(3)]);
    }
}

#[test]
fn detection_is_hydrogen_invariant_and_survives_tombstoned_slots() {
    let mut molecule = read_smiles("CCOCC").expect("ether should interpret");
    let expected = detected("CCOCC");
    assert_eq!(expected, vec![BondIndex::new(1), BondIndex::new(2)]);

    let perception = Perception::of(&molecule).expect("ether should perceive");
    kekule_chem::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default())
        .expect("ether hydrogens should materialize");
    assert_eq!(
        descriptors::rotatable_bonds(&molecule, RotatableBondOptions::STRICT)
            .unwrap()
            .bond_ids(),
        expected
    );

    let perception = Perception::of(&molecule).expect("materialized ether should reperceive");
    kekule_chem::hydrogens::remove_hydrogens(&mut molecule, &perception)
        .expect("ether hydrogens should collapse");
    assert_eq!(
        descriptors::rotatable_bonds(&molecule, RotatableBondOptions::STRICT)
            .unwrap()
            .bond_ids(),
        expected
    );
}
