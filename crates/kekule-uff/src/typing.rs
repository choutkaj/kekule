//! RDKit-compatible hybridization and UFF atom labels.
//!
//! Hybridization follows `setHybridization` in RDKit Release_2026_03_3
//! `Code/GraphMol/ConjugHybrid.cpp`, and labels follow `getAtomLabel` and
//! `addAtomChargeFlags` in `Code/GraphMol/ForceFieldHelpers/UFF/AtomTyper.cpp`;
//! see THIRD_PARTY.md. Chiral tags, which RDKit lets override the hybridization
//! of some centers, are not read.
use kekule::molecule::{AtomId, BondOrder, Molecule};

use crate::preparation::{bond_valence, Prepared};

/// An atom's hybridization as RDKit assigns it. RDKit's `SP2D` arises only
/// from square-planar chiral tags, which are not read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Hybridization {
    Unspecified,
    S,
    Sp,
    Sp2,
    Sp3,
    Sp3d,
    Sp3d2,
}

impl Hybridization {
    /// The hybridization digit of a UFF label: 0 for s, and 7 for more than
    /// six orbitals.
    pub(crate) const fn digit(self) -> i32 {
        match self {
            Self::S => 0,
            Self::Sp => 1,
            Self::Sp2 => 2,
            Self::Sp3 => 3,
            Self::Sp3d => 5,
            Self::Sp3d2 => 6,
            Self::Unspecified => 7,
        }
    }
}

/// Valence-shell electron counts by atomic number, from RDKit's
/// `atomic_data.cpp`.
const OUTER_ELECTRONS: [u8; 119] = [
    0, 1, 2, 1, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 2,
    3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 3, 4, 5,
    6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 4, 5, 6, 7, 8, 9, 10, 11, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4,
    3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2,
];

/// The per-atom chemistry typing reads, indexed by atom ID.
#[derive(Debug)]
pub(crate) struct AtomChemistry {
    pub(crate) hybridization: Vec<Hybridization>,
    pub(crate) labels: Vec<String>,
}

impl AtomChemistry {
    pub(crate) fn new(prepared: &Prepared) -> Self {
        let molecule = &prepared.molecule;
        let hybridization: Vec<Hybridization> = molecule
            .atom_ids()
            .map(|atom| hybridization(prepared, atom))
            .collect();
        let labels = molecule
            .atom_ids()
            .map(|atom| label(prepared, atom, hybridization[atom.index()]))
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

/// The atom's neighbors; with hydrogens explicit this is RDKit's total degree.
fn degree(molecule: &Molecule, atom: AtomId) -> usize {
    molecule
        .neighbors(atom)
        .expect("atom IDs come from this molecule")
        .len()
}

/// RDKit's `getTotalValence`: implicit hydrogens are absent after preparation.
fn total_valence(prepared: &Prepared, atom: AtomId) -> i32 {
    i32::try_from(bond_valence(&prepared.molecule, &prepared.acceptors, atom))
        .expect("an atom's valence fits in i32")
}

pub(crate) fn has_conjugated_bond(molecule: &Molecule, atom: AtomId) -> bool {
    let conjugation = molecule
        .perception()
        .conjugation()
        .expect("prepared molecules have perceived conjugation");
    molecule
        .incident_bonds(atom)
        .expect("atom IDs come from this molecule")
        .any(|(bond, _)| conjugation.bond_is_conjugated(bond))
}

/// RDKit's `numBondsPlusLonePairs`.
fn bonds_plus_lone_pairs(prepared: &Prepared, atom: AtomId) -> i32 {
    let molecule = &prepared.molecule;
    let donated = molecule
        .incident_bonds(atom)
        .expect("atom IDs come from this molecule")
        .filter(|(id, bond)| {
            bond.order() == BondOrder::Dative && prepared.acceptors[id.index()] != Some(atom)
        })
        .count();
    let degree = i32::try_from(degree(molecule, atom) - donated).expect("degree fits in i32");
    let number = atomic_number(molecule, atom);
    if number <= 1 {
        return degree;
    }
    let data = molecule
        .atom(atom)
        .expect("atom IDs come from this molecule");
    let outer = i32::from(OUTER_ELECTRONS[usize::from(number)]);
    let valence = total_valence(prepared, atom);
    let charge = i32::from(data.formal_charge());
    let free = outer - (valence + charge);
    if valence + outer - charge < 8 {
        let radicals = i32::from(data.radical().map_or(0, |r| r.electron_count()));
        degree + (free - radicals) / 2 + radicals
    } else {
        degree + free / 2
    }
}

fn hybridization(prepared: &Prepared, atom: AtomId) -> Hybridization {
    let molecule = &prepared.molecule;
    let number = atomic_number(molecule, atom);
    if number == 0 {
        return Hybridization::Unspecified;
    }
    let orbitals = if number < 89 {
        bonds_plus_lone_pairs(prepared, atom)
    } else {
        i32::try_from(degree(molecule, atom)).expect("degree fits in i32")
    };
    match orbitals {
        0 | 1 => Hybridization::S,
        2 => Hybridization::Sp,
        3 => Hybridization::Sp2,
        4 => {
            if degree(molecule, atom) > 3 || !has_conjugated_bond(molecule, atom) {
                Hybridization::Sp3
            } else {
                Hybridization::Sp2
            }
        }
        5 => Hybridization::Sp3d,
        6 => Hybridization::Sp3d2,
        _ => Hybridization::Unspecified,
    }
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
                Hybridization::S | Hybridization::Unspecified => {}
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
