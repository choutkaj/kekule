//! UFF atom labels, from the core's RDKit-like hybridization.
//!
//! Labels follow `getAtomLabel` and `addAtomChargeFlags` in RDKit
//! Release_2026_03_3 `Code/GraphMol/ForceFieldHelpers/UFF/AtomTyper.cpp`;
//! see THIRD_PARTY.md. Hybridization is
//! [`HybridizationModel::RdkitLike`], which reads a dative bond's metal as
//! its acceptor, as preparation requires.
use kekule_chem::perception::hybridization::{
    atom_hybridizations, AtomHybridizations, Hybridization,
};
use kekule_chem::perception::{prepare, PreparationPolicy};
use kekule_chem::perception::{Perceived, Perception};
use kekule_core::molecule::BondOrder;
use kekule_core::topology::{AtomIndex, Molecule, Topology};

use crate::{ForceFieldError, ForceFieldErrorKind};

/// Why a bond cannot be parameterized.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum UnsupportedBond {
    /// A zero-order bond, which UFF has no bond-stretch term for.
    ZeroOrder,
    /// A dative bond that does not join exactly one metal, so its acceptor is
    /// unknown.
    DativeWithoutMetal,
    /// A bond order this version of the crate does not know, from a newer
    /// `kekule`.
    UnknownOrder,
}

impl UnsupportedBond {
    /// The failure for the bond between `a` and `b` of `molecule`.
    fn error(self, molecule: usize, [a, b]: [AtomIndex; 2]) -> ForceFieldError {
        let (i, j) = (a.index(), b.index());
        let message = match self {
            Self::ZeroOrder => {
                format!("The bond between atoms {i} and {j} of molecule {molecule} has order zero.")
            }
            Self::DativeWithoutMetal => format!(
                "The dative bond between atoms {i} and {j} of molecule {molecule} does not join \
                 exactly one metal."
            ),
            Self::UnknownOrder => format!(
                "The bond between atoms {i} and {j} of molecule {molecule} has an unsupported order."
            ),
        };
        ForceFieldError::new(ForceFieldErrorKind::UnsupportedBond(self), message)
            .of_molecule(molecule)
            .with_atoms([a, b])
    }
}

/// A perceived copy of one molecule, whose atom and bond `k` are the
/// molecule's atom and bond `k`, and the acceptor of each dative bond.
#[derive(Debug)]
pub(crate) struct Prepared {
    pub(crate) molecule: Topology,
    pub(crate) perception: Perception,
    /// For each copy bond, the acceptor atom when the bond is dative.
    pub(crate) acceptors: Vec<Option<AtomIndex>>,
    /// The source topology's atom for each copy atom, which failures name.
    pub(crate) atoms: Vec<AtomIndex>,
    /// The source molecule's position in its topology.
    pub(crate) index: usize,
}

impl Prepared {
    /// The copy with its perception.
    pub(crate) fn perceived(&self) -> Perceived<'_> {
        Perceived::new(&self.molecule, &self.perception).expect("the perception is of this copy")
    }

    /// The copy of `source` that typing reads, prepared with
    /// [`kekule::perception::prepare`](kekule_chem::perception::prepare) as
    /// RDKit's sanitization normalizes it, except that a nitrogen is
    /// charge-separated once.
    pub(crate) fn new(source: Molecule<'_>) -> Result<Self, ForceFieldError> {
        let acceptors = dative_acceptors(source)?;
        let (molecule, perception) =
            prepare(source, PreparationPolicy::default()).map_err(|error| {
                let molecule = source.index();
                ForceFieldError::chemistry(format!("Cannot prepare molecule {molecule}."), error)
                    .of_molecule(molecule)
            })?;
        Ok(Self {
            molecule,
            perception,
            acceptors,
            atoms: source.atom_indices().to_vec(),
            index: source.index(),
        })
    }
}

/// Rejects zero-order bonds, dative bonds that do not join exactly one metal
/// and bond orders this crate does not know, and names the metal acceptor of
/// each dative bond.
fn dative_acceptors(source: Molecule<'_>) -> Result<Vec<Option<AtomIndex>>, ForceFieldError> {
    let topology = source.topology();
    let molecule = source.index();
    let local = |atom| {
        let index = source
            .local_index(atom)
            .expect("bond endpoints are atoms of the molecule");
        AtomIndex::new(u32::try_from(index).expect("molecule atoms fit the atom index width"))
    };
    let mut acceptors = vec![None; source.bond_count()];
    for (k, &id) in source.bond_indices().iter().enumerate() {
        let bond = topology
            .bond(id)
            .expect("molecule bonds belong to its topology");
        let (a, b) = bond.endpoints();
        match bond.order() {
            BondOrder::Zero => return Err(UnsupportedBond::ZeroOrder.error(molecule, [a, b])),
            BondOrder::Dative => {
                let metal = |atom| {
                    topology
                        .atom(atom)
                        .expect("bond endpoints are atoms of the molecule")
                        .element()
                        .is_metal()
                };
                acceptors[k] = match (metal(a), metal(b)) {
                    (true, false) => Some(local(a)),
                    (false, true) => Some(local(b)),
                    _ => return Err(UnsupportedBond::DativeWithoutMetal.error(molecule, [a, b])),
                };
            }
            BondOrder::Single | BondOrder::Double | BondOrder::Triple | BondOrder::Quadruple => {}
        }
    }
    Ok(acceptors)
}

/// The valence an atom's bonds and declared hydrogens give it, as RDKit's
/// `calcExplicitValence` counts it: a bond counts its order, and a dative
/// bond one at its acceptor and zero at its donor.
pub(crate) fn bond_valence(
    molecule: &Topology,
    acceptors: &[Option<AtomIndex>],
    atom: AtomIndex,
) -> usize {
    let bonds: usize = molecule
        .incident_bonds(atom)
        .expect("atom indices come from this topology")
        .map(|(id, bond)| match bond.order() {
            BondOrder::Dative => usize::from(acceptors[id.index()] == Some(atom)),
            order => usize::from(order.valence()),
        })
        .sum();
    let declared = molecule
        .atom(atom)
        .expect("atom indices come from this topology")
        .hydrogens()
        .fixed_count()
        .map_or(0, usize::from);
    bonds + declared
}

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
    }
}

/// The per-atom chemistry typing reads, indexed by copy atom.
#[derive(Debug)]
pub(crate) struct AtomChemistry {
    pub(crate) hybridization: AtomHybridizations,
    pub(crate) labels: Vec<String>,
}

impl AtomChemistry {
    pub(crate) fn new(prepared: &Prepared) -> Self {
        let molecule = prepared.perceived();
        // Preparation rejects dative bonds without exactly one metal.
        let hybridization = atom_hybridizations(molecule.topology(), molecule.perception()).expect(
            "prepared molecules are perceived, with explicit hydrogens and dative bonds to metals",
        );
        let labels = molecule
            .atom_indices()
            .map(|atom| label(prepared, atom, hybridization.as_slice()[atom.index()]))
            .collect();
        Self {
            hybridization,
            labels,
        }
    }
}

fn atomic_number(molecule: &Topology, atom: AtomIndex) -> u8 {
    molecule
        .atom(atom)
        .expect("atom indices come from this topology")
        .element()
        .atomic_number()
}

/// RDKit's `getTotalValence`: implicit hydrogens are absent after preparation.
fn total_valence(prepared: &Prepared, atom: AtomIndex) -> i32 {
    i32::try_from(bond_valence(&prepared.molecule, &prepared.acceptors, atom))
        .expect("an atom's valence fits in i32")
}

fn has_conjugated_bond(molecule: Perceived<'_>, atom: AtomIndex) -> bool {
    let conjugation = molecule
        .perception()
        .conjugation()
        .expect("prepared molecules have perceived conjugation");
    molecule
        .incident_bonds(atom)
        .expect("atom indices come from this topology")
        .any(|(bond, _)| conjugation.bond_is_conjugated(bond))
}

/// RDKit's `getAtomLabel`, with `addAtomChargeFlags` tolerating charge
/// mismatches as `getAtomLabel` asks it to.
fn label(prepared: &Prepared, atom: AtomIndex, hybridization: Hybridization) -> String {
    let molecule = prepared.perceived();
    let number = atomic_number(&molecule, atom);
    let element = molecule
        .atom(atom)
        .expect("atom indices come from this topology")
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
                        .atom_is_aromatic(atom)
                        .expect("prepared molecules have perceived aromaticity");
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

#[cfg(test)]
mod tests;
