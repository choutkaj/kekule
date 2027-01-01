use crate::descriptors;
use crate::test_fixtures::{carbon, read_smiles};
use kekule_core::topology::BondIndex;

use crate::descriptors::RotatableBondOptions;

fn detected(smiles: &str) -> Vec<BondIndex> {
    detected_with_options(smiles, RotatableBondOptions::STRICT)
}

fn detected_with_options(smiles: &str, options: RotatableBondOptions) -> Vec<BondIndex> {
    let molecule = read_smiles(smiles).expect("rotatable-bond test SMILES should interpret");
    descriptors::rotatable_bonds_with(&molecule, &options)
        .unwrap()
        .bond_indices()
        .to_vec()
}

#[test]
fn rdkit_strict_handles_empty_single_and_linear_molecules() {
    let empty = kekule_core::topology::TopologyEditor::new();
    let empty = empty.into_unchecked();
    assert!(
        descriptors::rotatable_bonds_with(&empty, &RotatableBondOptions::STRICT)
            .unwrap()
            .is_empty()
    );

    let mut builder = kekule_core::topology::TopologyEditor::new();
    builder.add_atom(carbon()).expect("single carbon");
    let single = builder.finish().expect("single atom is connected").0;
    assert!(
        descriptors::rotatable_bonds_with(&single, &RotatableBondOptions::STRICT)
            .unwrap()
            .is_empty()
    );

    assert!(detected("CC").is_empty());
    assert!(detected("CCC").is_empty());
    assert_eq!(detected("CCCC"), vec![BondIndex::new(1)]);
}

#[test]
fn rings_are_excluded_but_strict_ring_linkages_are_retained() {
    assert!(detected("C1CCCCC1").is_empty());
    assert_eq!(detected("C1CCCCC1-C1CCCCC1").len(), 1);
    assert_eq!(detected("c1ccccc1-c1ccccc1").len(), 1);
}

#[test]
fn strict_resonance_exclusions_keep_only_unrestricted_neighboring_axes() {
    assert!(detected("CC(=O)NC").is_empty());
    assert!(detected("CC(=O)OC").is_empty());
    assert!(detected("CC(=S)SC").is_empty());
    assert_eq!(detected("CC(=O)OCC"), vec![BondIndex::new(3)]);
    assert_eq!(detected("CC(=O)NCC"), vec![BondIndex::new(3)]);
    assert!(detected("CC(=[NH2+])NC").is_empty());
}

#[test]
fn resonance_exclusions_use_aromaticity_not_local_conjugation() {
    assert_eq!(detected("CCSC1=NC=C[N+]1(C)C"), vec![BondIndex::new(1)]);
    for source in ["CC(=O)Nc1ncc[se]1", "CC(=O)Nc1nccs1"] {
        assert_eq!(detected(source), vec![BondIndex::new(3)], "{source}");
    }
}

#[test]
fn strict_terminal_triple_and_symmetric_group_exclusions_are_applied() {
    assert!(detected("CCC#N").is_empty());
    assert!(detected("FC(F)(F)CC").is_empty());
    assert!(detected("ClC(Cl)(Cl)CC").is_empty());
    assert!(detected("BrC(Br)(Br)CC").is_empty());
    assert!(detected("CC(C)(C)CC").is_empty());
    assert_eq!(detected("CC(C)CC").len(), 1);
}

#[test]
fn general_enables_every_optional_category() {
    assert_eq!(
        RotatableBondOptions::GENERAL,
        RotatableBondOptions {
            include_terminal_bonds: true,
            include_resonance_restricted_bonds: true,
            include_symmetric_bonds: true,
            include_ring_bonds: true,
            ..RotatableBondOptions::default()
        }
    );
    assert_eq!(
        detected_with_options("CC", RotatableBondOptions::GENERAL),
        vec![BondIndex::new(0)]
    );
    assert_eq!(
        detected_with_options("CC(=O)NC", RotatableBondOptions::GENERAL),
        vec![BondIndex::new(0), BondIndex::new(2), BondIndex::new(3)]
    );
    assert_eq!(
        detected_with_options("C1CCCCC1", RotatableBondOptions::GENERAL),
        (0..6).map(BondIndex::new).collect::<Vec<_>>()
    );
}

#[test]
fn each_option_independently_relaxes_strict_detection() {
    assert_eq!(
        detected_with_options(
            "CC",
            RotatableBondOptions {
                include_terminal_bonds: true,
                ..RotatableBondOptions::STRICT
            },
        ),
        vec![BondIndex::new(0)]
    );
    assert_eq!(
        detected_with_options(
            "CC(=O)NC",
            RotatableBondOptions {
                include_resonance_restricted_bonds: true,
                ..RotatableBondOptions::STRICT
            },
        ),
        vec![BondIndex::new(2)]
    );
    assert_eq!(
        detected_with_options(
            "FC(F)(F)CC",
            RotatableBondOptions {
                include_symmetric_bonds: true,
                ..RotatableBondOptions::STRICT
            },
        ),
        vec![BondIndex::new(3)]
    );
    assert_eq!(
        detected_with_options(
            "C1CCCCC1",
            RotatableBondOptions {
                include_ring_bonds: true,
                ..RotatableBondOptions::STRICT
            },
        ),
        (0..6).map(BondIndex::new).collect::<Vec<_>>()
    );
}
