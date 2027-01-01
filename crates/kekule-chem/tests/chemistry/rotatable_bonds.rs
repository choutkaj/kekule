//! Rotatable bonds: the resonance restriction and invariance under
//! materialized hydrogens and tombstoned slots.

use kekule_chem::descriptors::{self, RotatableBondOptions};
use kekule_chem::perception::Perception;
use kekule_core::topology::{AtomIndex, BondIndex};

use crate::support::read_smiles;
use kekule_core::molecule::BondOrder;
use kekule_core::molecule::{Atom, Element};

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
                let perception = Perception::perceive(&molecule).expect("valid valence");
                molecule = kekule_chem::hydrogens::add_hydrogens(&molecule, &perception)
                    .expect("materialize hydrogens")
                    .topology;
            }
            assert!(
                descriptors::rotatable_bonds_with(&molecule, &RotatableBondOptions::STRICT)
                    .unwrap()
                    .is_empty(),
                "{smiles}, materialized hydrogens: {materialize}"
            );
            assert!(descriptors::rotatable_bonds_with(
                &molecule,
                &RotatableBondOptions {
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

    let perception = Perception::perceive(&molecule).expect("ether should perceive");
    molecule = kekule_chem::hydrogens::add_hydrogens(&molecule, &perception)
        .expect("ether hydrogens should materialize")
        .topology;
    assert_eq!(
        descriptors::rotatable_bonds_with(&molecule, &RotatableBondOptions::STRICT)
            .unwrap()
            .bond_indices(),
        expected
    );

    let perception = Perception::perceive(&molecule).expect("materialized ether should reperceive");
    molecule = kekule_chem::hydrogens::remove_hydrogens(&molecule, &perception)
        .expect("ether hydrogens should collapse")
        .topology;
    assert_eq!(
        descriptors::rotatable_bonds_with(&molecule, &RotatableBondOptions::STRICT)
            .unwrap()
            .bond_indices(),
        expected
    );
}

fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

fn element_atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).expect("test element should be available"))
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
        let mut builder = kekule_core::topology::TopologyEditor::new();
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
            descriptors::rotatable_bonds_with(&molecule, &RotatableBondOptions::STRICT)
                .unwrap()
                .is_empty(),
            "{order:?} focus bond should not be rotatable"
        );
    }
}

#[test]
fn rotatable_bonds_of_one_molecule_are_its_share_of_the_topology() {
    let mixture = read_smiles("CCCC.CC(=O)OCC").unwrap();
    let whole = descriptors::rotatable_bonds(&mixture).unwrap();
    let mut shares = Vec::new();
    for molecule in mixture.molecules() {
        let share = descriptors::rotatable_bonds(molecule).unwrap();
        assert!(share
            .bond_indices()
            .iter()
            .all(|bond| molecule.bond_indices().contains(bond)));
        shares.extend_from_slice(share.bond_indices());
    }
    assert_eq!(shares, whole.bond_indices());
    let butane = mixture.molecules().next().unwrap();
    assert_eq!(descriptors::rotatable_bonds(butane).unwrap().len(), 1);
}
