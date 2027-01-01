//! Checks of stated stereo elements.

use kekule_chem::stereo::cleanup::StereoCandidate;
use kekule_core::stereo::StereoCarrier;
use kekule_core::topology::AtomIndex;

use crate::support::{perceive, read_smiles};

#[test]
fn stereo_candidates_use_normalized_and_perceived_hydrogen_state_without_cip_assignment() {
    let molecule = read_smiles("CC(F)(Cl)Br").expect("smiles should parse");

    kekule_core::topology::validate_represented_stereo(&molecule)
        .expect("stored stereo should be valid");
    let candidates = kekule_chem::stereo::cleanup::detect_stereo_candidates(&molecule).unwrap();

    assert!(candidates.iter().any(|candidate| matches!(
        candidate,
        StereoCandidate::Tetrahedral { center, carriers }
            if *center == AtomIndex::new(1)
                && carriers.len() == 4
                && !carriers.contains(&StereoCarrier::ImplicitHydrogen)
    )));
    assert!(molecule.stereo_elements().next().is_none());
}

#[test]
fn stereo_candidates_exclude_repeated_hydrogen_ligands_but_preserve_isotopes() {
    for (input, expected) in [
        ("C(F)Cl", 0),
        ("[H]C([H])(F)Cl", 0),
        ("[H]C(F)Cl", 0),
        ("[2H]C([2H])(F)Cl", 0),
        ("[H]C([2H])(F)Cl", 1),
        ("[2H]C([3H])(F)Cl", 1),
        ("C=CF", 0),
        ("[H]C([H])=CF", 0),
        ("[H]C([2H])=CF", 1),
    ] {
        let molecule = read_smiles(input).unwrap();
        assert_eq!(
            kekule_chem::stereo::cleanup::detect_stereo_candidates(&molecule)
                .unwrap()
                .len(),
            expected,
            "{input}"
        );
    }
}

#[test]
fn stereo_candidates_include_pyramidal_pnictogens_and_tetracoordinate_multiple_bonds() {
    for (input, expected, virtual_h, lone_pair) in [
        ("P(C)(CC)CCC", true, false, true),
        ("[PH](C)CC", true, true, true),
        ("[As](C)(CC)CCC", true, false, true),
        ("[AsH](C)CC", true, true, true),
        ("P(=O)(C)(CC)CCC", true, false, false),
        ("S(=O)(C)CC", true, false, true),
        ("[S+](C)(CC)CCC", true, false, true),
        ("[S](C)(CC)CCC", false, false, false),
        ("[Se](C)(CC)CCC", false, false, false),
        ("S(=O)(=O)(C)CC", false, false, false),
    ] {
        let molecule = read_smiles(input).unwrap();
        let candidates = kekule_chem::stereo::cleanup::detect_stereo_candidates(&molecule).unwrap();
        let carriers = candidates.iter().find_map(|candidate| match candidate {
            StereoCandidate::Tetrahedral { center, carriers } if *center == AtomIndex::new(0) => {
                Some(carriers)
            }
            _ => None,
        });
        assert_eq!(carriers.is_some(), expected, "{input}");
        if let Some(carriers) = carriers {
            assert_eq!(carriers.len(), 4);
            assert_eq!(
                carriers.contains(&StereoCarrier::ImplicitHydrogen),
                virtual_h,
                "{input}"
            );
            assert_eq!(
                carriers.contains(&StereoCarrier::ImplicitLonePair),
                lone_pair,
                "{input}"
            );
        }
    }
}

#[test]
fn terminal_ligand_equivalence_is_hydrogen_representation_invariant() {
    for (input, expected) in [
        ("C(C)(C)(F)Cl", 0),
        ("C(F)(F)(Cl)Br", 0),
        ("C(C)([13CH3])(F)Cl", 1),
        ("C(C)(C[2H])(F)Cl", 1),
        ("C([C@]([H])([2H])[3H])([C@@]([H])([2H])[3H])(F)Cl", 3),
        ("C([CH3:1])([CH3:2])(F)Cl", 0),
        ("CC(C)=C(F)Cl", 0),
        ("CC([13CH3])=C(F)Cl", 1),
        ("CC=N", 1),
        ("CC=[NH]", 1),
        ("CC=O", 0),
        ("CP(=O)(C)CC", 0),
    ] {
        let mut molecule = read_smiles(input).unwrap();
        let before = molecule.clone();
        assert_eq!(
            kekule_chem::stereo::cleanup::detect_stereo_candidates(&molecule)
                .unwrap()
                .len(),
            expected,
            "{input}"
        );
        assert_eq!(molecule, before, "candidate detection must be read-only");
        let perception = perceive(&molecule).unwrap();
        kekule_chem::hydrogens::add_hydrogens(&mut molecule, &perception).unwrap();
        assert_eq!(
            kekule_chem::stereo::cleanup::detect_stereo_candidates(&molecule)
                .unwrap()
                .len(),
            expected,
            "expanded {input}"
        );
    }
}
