//! UFF atom labels, from the core's RDKit-like hybridization.
//!
//! Labels follow `getAtomLabel` and `addAtomChargeFlags` in RDKit
//! Release_2026_03_3 `Code/GraphMol/ForceFieldHelpers/UFF/AtomTyper.cpp`;
//! see THIRD_PARTY.md. Hybridization is
//! [`HybridizationModel::RdkitLike`], which reads a dative bond's metal as
//! its acceptor, as preparation requires.
use kekule::molecule::{AtomId, Molecule};
use kekule::perception::hybridization::{
    atom_hybridizations, AtomHybridizations, Hybridization, HybridizationModel,
};

use crate::preparation::{bond_valence, Prepared};

/// The hybridization digit of a UFF label: 0 for s, and 7 for more than six
/// orbitals.
pub(crate) const fn digit(hybridization: Hybridization) -> i32 {
    match hybridization {
        Hybridization::S => 0,
        Hybridization::Sp => 1,
        Hybridization::Sp2 => 2,
        Hybridization::Sp3 => 3,
        Hybridization::Sp3d => 5,
        Hybridization::Sp3d2 => 6,
        Hybridization::Unspecified => 7,
        // Only a variant added to the core after this crate: no digit to
        // read, as for unspecified.
        _ => 7,
    }
}

/// The per-atom chemistry typing reads, indexed by atom ID.
#[derive(Debug)]
pub(crate) struct AtomChemistry {
    pub(crate) hybridization: AtomHybridizations,
    pub(crate) labels: Vec<String>,
}

impl AtomChemistry {
    pub(crate) fn new(prepared: &Prepared) -> Self {
        let molecule = &prepared.molecule;
        // Preparation rejects dative bonds without exactly one metal.
        let hybridization = atom_hybridizations(molecule, HybridizationModel::RdkitLike).expect(
            "prepared molecules are perceived, with explicit hydrogens and dative bonds to metals",
        );
        let labels = molecule
            .atom_ids()
            .map(|atom| label(prepared, atom, hybridization.as_slice()[atom.index()]))
            .collect();
        Self {
            hybridization,
            labels,
        }
    }
}

fn atomic_number(molecule: &Molecule, atom: AtomId) -> u8 {
    molecule
        .atom(atom)
        .expect("atom IDs come from this molecule")
        .element()
        .atomic_number()
}

/// RDKit's `getTotalValence`: implicit hydrogens are absent after preparation.
fn total_valence(prepared: &Prepared, atom: AtomId) -> i32 {
    i32::try_from(bond_valence(&prepared.molecule, &prepared.acceptors, atom))
        .expect("an atom's valence fits in i32")
}

fn has_conjugated_bond(molecule: &Molecule, atom: AtomId) -> bool {
    let conjugation = molecule
        .perception()
        .conjugation()
        .expect("prepared molecules have perceived conjugation");
    molecule
        .incident_bonds(atom)
        .expect("atom IDs come from this molecule")
        .any(|(bond, _)| conjugation.bond_is_conjugated(bond))
}

/// RDKit's `getAtomLabel`, with `addAtomChargeFlags` tolerating charge
/// mismatches as `getAtomLabel` asks it to.
fn label(prepared: &Prepared, atom: AtomId, hybridization: Hybridization) -> String {
    let molecule = &prepared.molecule;
    let number = atomic_number(molecule, atom);
    let element = molecule
        .atom(atom)
        .expect("atom IDs come from this molecule")
        .element();
    let mut key = element.symbol().to_owned();
    if key.len() == 1 {
        key.push('_');
    }
    // Alkali metals, hydrogen and halogens take no hybridization.
    if number != 0
        && !matches!(
            number,
            1 | 3 | 11 | 19 | 37 | 55 | 87 | 9 | 17 | 35 | 53 | 85
        )
    {
        match number {
            12 | 13 | 14 | 15 | 50 | 51 | 52 | 81 | 82 | 83 | 84 => key.push('3'),
            80 => key.push('1'),
            _ => match hybridization {
                Hybridization::Sp => key.push('1'),
                Hybridization::Sp2 => {
                    let aromatic = molecule
                        .perception()
                        .aromaticity()
                        .expect("prepared molecules have perceived aromaticity")
                        .atom_is_aromatic(atom);
                    if (aromatic || has_conjugated_bond(molecule, atom))
                        && matches!(number, 6 | 7 | 8 | 16)
                    {
                        key.push('R');
                    } else {
                        key.push('2');
                    }
                }
                Hybridization::Sp3 => key.push('3'),
                Hybridization::Sp3d => key.push('5'),
                Hybridization::Sp3d2 => key.push('6'),
                Hybridization::S | Hybridization::Unspecified => {}
                // Only a variant added to the core after this crate: no
                // digit, as for unspecified.
                _ => {}
            },
        }
    }
    let valence = total_valence(prepared, atom);
    let charge_flag = match number {
        29 | 47 => "+1",
        4 | 20 | 25 | 26 | 28 | 46 | 78 | 12 | 30 | 34 | 48 | 52 | 80 | 84 => "+2",
        21 | 24 | 27 | 79 | 89 | 96..=103 | 31 | 33 | 49 | 51 | 81 | 82 | 83 => "+3",
        2 | 18 | 22 | 36 | 54 | 90..=95 => "+4",
        23 | 41 | 43 | 73 => "+5",
        42 => "+6",
        15 => match valence {
            3 => "+3",
            _ => "+5",
        },
        16 if hybridization != Hybridization::Sp2 => match valence {
            2 => "+2",
            4 => "+4",
            _ => "+6",
        },
        75 => {
            match key.as_str() {
                "Re6" => key.push_str("+5"),
                "Re3" => key.push_str("+7"),
                _ => {}
            }
            ""
        }
        57..=71 => "+3",
        _ => "",
    };
    key.push_str(charge_flag);
    key
}
