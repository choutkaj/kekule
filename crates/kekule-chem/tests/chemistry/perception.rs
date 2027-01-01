//! Default perception: it changes only perception state, never the
//! represented molecule.

use crate::support::read_smiles;
use kekule_chem::perception::Perception;
use kekule_core::molecule::{AtomRadical, BondOrder, Element, ImplicitHydrogens};
use kekule_core::properties::PropertyValue;
use kekule_core::stereo::{StereoElementKind, StereoGroup, StereoGroupId, StereoGroupKind};
use kekule_core::topology::{AtomIndex, BondIndex, Topology};

#[derive(Debug, Clone, PartialEq)]
struct RepresentedAtomSnapshot {
    element: Element,
    isotope: Option<u16>,
    formal_charge: i8,
    radical: Option<AtomRadical>,
    hydrogens: ImplicitHydrogens,
    atom_map: Option<u32>,
}

#[derive(Debug, Clone, PartialEq)]
struct RepresentedBondSnapshot {
    a: AtomIndex,
    b: AtomIndex,
    order: BondOrder,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct RepresentedStereoElementSnapshot {
    kind: StereoElementKind,
    group: Option<StereoGroupId>,
}

/// Complete represented chemistry, excluding only `Perception`.
#[derive(Debug, Clone, PartialEq)]
struct RepresentedMoleculeSnapshot {
    atoms: Vec<Option<RepresentedAtomSnapshot>>,
    bonds: Vec<Option<RepresentedBondSnapshot>>,
    adjacency: Vec<Vec<BondIndex>>,
    stereo_elements: Vec<Option<RepresentedStereoElementSnapshot>>,
    stereo_groups: Vec<Option<StereoGroup>>,
}

fn represented_molecule_snapshot(molecule: &Topology) -> RepresentedMoleculeSnapshot {
    RepresentedMoleculeSnapshot {
        atoms: molecule
            .atoms()
            .map(|(_, atom)| {
                Some(RepresentedAtomSnapshot {
                    element: atom.element(),
                    isotope: atom.isotope().map(std::num::NonZero::get),
                    formal_charge: atom.formal_charge(),
                    radical: atom.radical(),
                    hydrogens: atom.hydrogens(),
                    atom_map: atom.atom_map().map(std::num::NonZero::get),
                })
            })
            .collect(),
        bonds: molecule
            .bonds()
            .map(|(_, bond)| {
                Some(RepresentedBondSnapshot {
                    a: bond.a(),
                    b: bond.b(),
                    order: bond.order(),
                })
            })
            .collect(),
        adjacency: molecule
            .atom_ids()
            .map(|atom| {
                molecule
                    .incident_bonds(atom)
                    .expect("live atom")
                    .map(|(id, _)| id)
                    .collect()
            })
            .collect(),
        stereo_elements: molecule
            .stereo_elements()
            .map(|(_, element)| {
                Some(RepresentedStereoElementSnapshot {
                    kind: element.kind.clone(),
                    group: element.group(),
                })
            })
            .collect(),
        stereo_groups: molecule
            .stereo_groups()
            .map(|(_, group)| Some(group.clone()))
            .collect(),
    }
}

#[test]
fn discrete_chemical_perception_changes_only_perception_state() {
    let mut molecule =
        read_smiles("F[C@](Cl)(Br)c1cc[nH]c1").expect("heteroaromatic stereo fixture should parse");

    let atom_ids = molecule.atom_ids().collect::<Vec<_>>();
    let annotated_atom = atom_ids[0];
    let annotated_bond = molecule.bond_ids().next().expect("fixture bond");
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            String::from("perception_purity_fixture"),
            PropertyValue::String("molecule property".to_owned()),
        )
        .unwrap();
    molecule
        .properties_mut()
        .atoms_mut()
        .set_value(
            String::from("atom_note"),
            annotated_atom,
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    molecule
        .properties_mut()
        .bonds_mut()
        .set_value(
            String::from("bond_note"),
            annotated_bond,
            Some(PropertyValue::Int(7)),
        )
        .unwrap();

    let stereo_element = molecule
        .stereo_element_ids()
        .next()
        .expect("direct SMILES stereo element");
    crate::support::edit(&mut molecule, |editor| {
        editor
            .add_stereo_group(StereoGroup {
                kind: StereoGroupKind::Absolute,
                members: vec![stereo_element],
            })
            .expect("valid absolute stereo group");
    });

    let represented_before = represented_molecule_snapshot(&molecule);

    let perception = Perception::of(&molecule).expect("default perception");

    assert_eq!(represented_molecule_snapshot(&molecule), represented_before);
    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
    assert_eq!(molecule.stereo_elements().count(), 1);
    assert_eq!(molecule.stereo_groups().count(), 1);
}
