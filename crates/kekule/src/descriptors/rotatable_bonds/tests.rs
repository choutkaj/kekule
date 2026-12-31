use crate::descriptors;
use crate::test_fixtures::{carbon, element_atom, read_smiles};
use crate::topology::{AtomIndex, BondIndex};
use crate::{molecule::BondOrder, perception::Perception};

use crate::descriptors::RotatableBondOptions;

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
fn rdkit_strict_handles_empty_single_and_linear_molecules() {
    let empty = crate::topology::TopologyEditor::new();
    let empty = empty.into_unchecked();
    assert!(
        descriptors::rotatable_bonds(&empty, RotatableBondOptions::STRICT)
            .unwrap()
            .is_empty()
    );

    let mut builder = crate::topology::TopologyEditor::new();
    builder.add_atom(carbon()).expect("single carbon");
    let single = builder.finish().expect("single atom is connected").0;
    assert!(
        descriptors::rotatable_bonds(&single, RotatableBondOptions::STRICT)
            .unwrap()
            .is_empty()
    );

    assert!(detected("CC").is_empty());
    assert!(detected("CCC").is_empty());
    assert_eq!(detected("CCCC"), vec![BondIndex::new(1)]);
}

#[test]
fn result_is_self_describing_ordered_and_searchable() {
    let molecule = read_smiles("CCCCCC").expect("hexane should interpret");
    let result = descriptors::rotatable_bonds(&molecule, RotatableBondOptions::STRICT).unwrap();

    assert_eq!(result.options(), RotatableBondOptions::STRICT);
    assert_eq!(
        result.bond_ids(),
        &[BondIndex::new(1), BondIndex::new(2), BondIndex::new(3),]
    );
    assert_eq!(result.len(), 3);
    assert!(!result.is_empty());
    assert!(result.contains(BondIndex::new(2)));
    assert!(!result.contains(BondIndex::new(0)));
    assert!(!result.contains(BondIndex::new(999)));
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
                crate::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default())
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
fn localized_aromatic_ring_bonds_do_not_create_false_resonance_exclusions() {
    let molecule = read_smiles("CC1=NC(=NC(=N1)NC(C)C)NCC(C)C").expect("valid aminopyrimidine");
    let graph = molecule;
    let expected_endpoints = [(3, 11), (5, 7), (7, 8), (11, 12), (12, 13)];
    let mut expected = expected_endpoints.map(|(left, right)| {
        graph
            .bond_between(AtomIndex::new(left), AtomIndex::new(right))
            .expect("valid atom IDs")
    });
    expected.sort_unstable();

    assert_eq!(
        descriptors::rotatable_bonds(&graph, RotatableBondOptions::STRICT)
            .unwrap()
            .bond_ids(),
        &expected
    );
}

#[test]
fn localized_five_member_aromatic_rings_do_not_hide_exocyclic_axes() {
    let molecule = read_smiles("CCN1C=CN=C1[N+](=O)[O-]").expect("valid nitroimidazole");
    let graph = molecule;
    let mut expected = [(1, 2), (6, 7)].map(|(left, right)| {
        graph
            .bond_between(AtomIndex::new(left), AtomIndex::new(right))
            .expect("valid atom IDs")
    });
    expected.sort_unstable();

    assert_eq!(
        descriptors::rotatable_bonds(&graph, RotatableBondOptions::STRICT)
            .unwrap()
            .bond_ids(),
        &expected
    );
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
fn unsupported_focus_bond_orders_are_never_rotatable() {
    for order in [
        BondOrder::Zero,
        BondOrder::Double,
        BondOrder::Triple,
        BondOrder::Quadruple,
        BondOrder::Dative,
    ] {
        let mut builder = crate::topology::TopologyEditor::new();
        let atoms = (0..4)
            .map(|index| {
                // Sulfur accommodates the high represented valence when the
                // focus is quadruple; carbon would fail strict perception.
                let atom = if matches!(index, 1 | 2) {
                    element_atom("S")
                } else {
                    carbon()
                };
                builder.add_atom(atom).expect("chain atom")
            })
            .collect::<Vec<_>>();
        builder
            .add_bond(atoms[0], atoms[1], BondOrder::Single)
            .expect("left terminal bond");
        builder
            .add_bond(atoms[1], atoms[2], order)
            .expect("focus bond");
        builder
            .add_bond(atoms[2], atoms[3], BondOrder::Single)
            .expect("right terminal bond");
        let molecule = builder.finish().expect("chain should be connected").0;

        assert!(
            descriptors::rotatable_bonds(&molecule, RotatableBondOptions::STRICT)
                .unwrap()
                .is_empty(),
            "{order:?} focus bond should not be rotatable"
        );
    }
}

#[test]
fn detection_is_hydrogen_invariant_and_survives_tombstoned_slots() {
    let mut molecule = read_smiles("CCOCC").expect("ether should interpret");
    let expected = detected("CCOCC");
    assert_eq!(expected, vec![BondIndex::new(1), BondIndex::new(2)]);

    let perception = Perception::of(&molecule).expect("ether should perceive");
    crate::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default())
        .expect("ether hydrogens should materialize");
    assert_eq!(
        descriptors::rotatable_bonds(&molecule, RotatableBondOptions::STRICT)
            .unwrap()
            .bond_ids(),
        expected
    );

    let perception = Perception::of(&molecule).expect("materialized ether should reperceive");
    crate::hydrogens::remove_hydrogens(&mut molecule, &perception)
        .expect("ether hydrogens should collapse");
    assert_eq!(
        descriptors::rotatable_bonds(&molecule, RotatableBondOptions::STRICT)
            .unwrap()
            .bond_ids(),
        expected
    );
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

#[test]
fn resonance_filter_also_applies_when_ring_bonds_are_enabled() {
    let molecule = read_smiles("O=C1NCCC1").expect("lactam should interpret");
    let amide = molecule
        .bond_between(AtomIndex::new(1), AtomIndex::new(2))
        .expect("valid atom IDs");
    let rings_without_restricted = descriptors::rotatable_bonds(
        &molecule,
        RotatableBondOptions {
            include_ring_bonds: true,
            ..RotatableBondOptions::STRICT
        },
    )
    .unwrap();

    assert!(!rings_without_restricted.contains(amide));
    assert!(
        descriptors::rotatable_bonds(&molecule, RotatableBondOptions::GENERAL)
            .unwrap()
            .contains(amide)
    );
}

#[test]
fn general_still_excludes_hydrogen_axes_and_unsupported_orders() {
    let molecule = read_smiles("[H]C").expect("methane fragment should interpret");
    assert!(
        descriptors::rotatable_bonds(&molecule, RotatableBondOptions::GENERAL)
            .unwrap()
            .is_empty()
    );

    let molecule = read_smiles("CC#N").expect("acetonitrile should interpret");
    assert!(
        descriptors::rotatable_bonds(&molecule, RotatableBondOptions::GENERAL)
            .unwrap()
            .is_empty()
    );
}
