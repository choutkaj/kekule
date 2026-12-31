//! Duplicate atoms in mancude rings (IUPAC 2013, P-92.1.4.4).
//!
//! A duplicate atom of a ring double bond in a fully conjugated ring takes the
//! mean of the atomic numbers it would have with the double bond at each
//! possible position, so a ranking does not depend on the drawn Kekulé
//! structure. The typing follows the CIP Validation Suite authors' perception
//! (centres): ring atoms with one ring double bond (`=CH-`, `=N-`, `=[N+]<`,
//! `-[O+]=` and its heavier chalcogens) or a delocalized ring charge
//! (`-[CH-]-`, `-[N-]-`, `-[CH+]-`) form parts after chain atoms are pruned.
//! An atom in a part averages its in-part neighbours. In a part with a charged
//! ring atom (cyclopentadienide, tropylium) every atom shares one average: the
//! drawn pi-bond atomic numbers over the part's atoms, and every atom, the
//! charged one too, gets one duplicate.
//!
//! An exocyclic double bond (a ring C=O, C=N or C=C) is not part of the ring's
//! conjugation: its atom is not mancude and its duplicate keeps the real atomic
//! number.

use crate::perception::Perceived;
use crate::perception::RingMembership;
use kekule_core::molecule::Bond;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Topology;

use super::{cip_bond_order, AtomicNumberFraction};
use crate::perception::rings::compute_ring_membership;
use crate::stereo::cleanup::atom_hydrogen_count;

/// How a ring atom's bond duplicates rank, when it belongs to a mancude part.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct MancudeAtom {
    /// Averaged atomic number of each of the atom's bond duplicates.
    pub(super) duplicate_atomic_number: AtomicNumberFraction,
    /// The atom carries the part's delocalized charge and has no double bond
    /// in the drawn structure; it gets one duplicate, standing for this
    /// neighbour.
    pub(super) charged_duplicate_of: Option<AtomIndex>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MancudeAtomType {
    /// `=CH-`
    Cv4D3,
    /// `=N-`
    Nv3D2,
    /// `=[N+]<`
    Nv4D3Plus,
    /// `-[N-]-`
    Nv2D2Minus,
    /// `-[CH-]-`
    Cv3D3Minus,
    /// `-[CH+]-`
    Cv3D3Plus,
    /// `-[O+]=`, `-[S+]=`, `-[Se+]=`, `-[Te+]=`
    Ov3D2Plus,
    Other,
}

impl MancudeAtomType {
    fn is_mancude(self) -> bool {
        self != Self::Other
    }

    /// A delocalized ring charge without a double bond of its own.
    fn is_charged_sp2(self) -> bool {
        matches!(self, Self::Cv3D3Minus | Self::Nv2D2Minus | Self::Cv3D3Plus)
    }
}

/// The mancude duplicate data of every atom slot; `None` outside mancude parts.
pub(super) fn cip_mancude_atoms(mol: Perceived<'_>) -> Vec<Option<MancudeAtom>> {
    let ring_membership = mol
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .cloned()
        .unwrap_or_else(|| compute_ring_membership(&mol));
    let mut types = seed_types(mol, &ring_membership);
    relax_types(&mol, &ring_membership, &mut types);
    let parts = parts(&mol, &types, &ring_membership);
    mancude_atoms(&mol, &types, &parts, &ring_membership)
}

fn seed_types(mol: Perceived<'_>, ring_membership: &RingMembership) -> Vec<MancudeAtomType> {
    let mut types = vec![MancudeAtomType::Other; mol.atom_count()];
    for (atom_id, atom) in mol.atoms() {
        let mut bond_types = u32::from(atom_hydrogen_count(mol, atom_id));
        let mut in_ring = false;
        if let Some(incident) = mol.incident_bonds(atom_id) {
            for (bond_id, bond) in incident {
                bond_types += match cip_bond_order(bond.order()) {
                    1 => 0x0000_0001,
                    2 => 0x0000_0100,
                    _ => 0x0100_0000,
                };
                if ring_membership.bond_in_ring(bond_id) {
                    in_ring = true;
                }
            }
        }
        if !in_ring {
            continue;
        }
        types[atom_id.index()] = match (
            atom.element().atomic_number(),
            atom.formal_charge(),
            bond_types,
        ) {
            (6 | 14 | 32, 0, 0x0102) => MancudeAtomType::Cv4D3,
            (6 | 14 | 32, -1, 0x0003) => MancudeAtomType::Cv3D3Minus,
            (6 | 14 | 32, 1, 0x0003) => MancudeAtomType::Cv3D3Plus,
            (7 | 15 | 33, 0, 0x0101) => MancudeAtomType::Nv3D2,
            (7 | 15 | 33, -1, 0x0002) => MancudeAtomType::Nv2D2Minus,
            (7 | 15 | 33, 1, 0x0102) => MancudeAtomType::Nv4D3Plus,
            (8 | 16 | 34 | 52, 1, 0x0101) => MancudeAtomType::Ov3D2Plus,
            _ => MancudeAtomType::Other,
        };
    }
    types
}

/// Removes atoms that cannot share a ring's conjugation: an atom whose double
/// bond leaves the typed ring atoms, and chain atoms with at most one typed
/// ring neighbour, until both hold for every remaining atom.
fn relax_types(mol: &Topology, ring_membership: &RingMembership, types: &mut [MancudeAtomType]) {
    remove_atoms_with_outside_double_bonds(mol, ring_membership, types);
    loop {
        remove_chain_atoms(mol, ring_membership, types);
        if !remove_atoms_with_outside_double_bonds(mol, ring_membership, types) {
            break;
        }
    }
}

/// Untypes atoms whose double bond is not a ring bond to a typed atom, such as
/// a ring carbonyl carbon. Returns whether any atom changed.
fn remove_atoms_with_outside_double_bonds(
    mol: &Topology,
    ring_membership: &RingMembership,
    types: &mut [MancudeAtomType],
) -> bool {
    let mut changed = false;
    for (atom_id, _) in mol.atoms() {
        if !types[atom_id.index()].is_mancude() {
            continue;
        }
        let outside = mol
            .incident_bonds(atom_id)
            .into_iter()
            .flatten()
            .any(|(bond_id, bond)| {
                cip_bond_order(bond.order()) > 1
                    && (!ring_membership.bond_in_ring(bond_id)
                        || !types[bond
                            .other_atom(atom_id)
                            .expect("the bond joins the atom")
                            .index()]
                        .is_mancude())
            });
        if outside {
            types[atom_id.index()] = MancudeAtomType::Other;
            changed = true;
        }
    }
    changed
}

fn remove_chain_atoms(
    mol: &Topology,
    ring_membership: &RingMembership,
    types: &mut [MancudeAtomType],
) {
    let mut counts = vec![0usize; mol.atom_count()];
    let mut queue = Vec::new();
    for (atom_id, _) in mol.atoms() {
        if !types[atom_id.index()].is_mancude() {
            continue;
        }
        for (bond_id, bond) in mol.incident_bonds(atom_id).into_iter().flatten() {
            if ring_membership.bond_in_ring(bond_id)
                && types[bond
                    .other_atom(atom_id)
                    .expect("the bond joins the atom")
                    .index()]
                .is_mancude()
            {
                counts[atom_id.index()] += 1;
            }
        }
        if counts[atom_id.index()] <= 1 {
            queue.push(atom_id);
        }
    }

    let mut position = 0usize;
    while position < queue.len() {
        let atom_id = queue[position];
        position += 1;
        if !types[atom_id.index()].is_mancude() {
            continue;
        }
        types[atom_id.index()] = MancudeAtomType::Other;
        for (bond_id, bond) in mol.incident_bonds(atom_id).into_iter().flatten() {
            let neighbor = bond.other_atom(atom_id).expect("the bond joins the atom");
            if !ring_membership.bond_in_ring(bond_id) || !types[neighbor.index()].is_mancude() {
                continue;
            }
            counts[neighbor.index()] = counts[neighbor.index()].saturating_sub(1);
            if counts[neighbor.index()] == 1 {
                queue.push(neighbor);
            }
        }
    }
}

/// Numbers the ring-bonded components of typed atoms from 1; 0 is no part.
fn parts(
    mol: &Topology,
    types: &[MancudeAtomType],
    ring_membership: &RingMembership,
) -> Vec<usize> {
    let mut parts = vec![0usize; mol.atom_count()];
    let mut part = 0usize;
    for (atom_id, _) in mol.atoms() {
        if parts[atom_id.index()] != 0 || !types[atom_id.index()].is_mancude() {
            continue;
        }
        part += 1;
        parts[atom_id.index()] = part;
        let mut stack = vec![atom_id];
        while let Some(current) = stack.pop() {
            for (_, neighbor) in part_neighbors(mol, current, ring_membership) {
                if parts[neighbor.index()] == 0 && types[neighbor.index()].is_mancude() {
                    parts[neighbor.index()] = part;
                    stack.push(neighbor);
                }
            }
        }
    }
    parts
}

fn part_neighbors<'a>(
    mol: &'a Topology,
    atom_id: AtomIndex,
    ring_membership: &'a RingMembership,
) -> impl Iterator<Item = (&'a Bond, AtomIndex)> + 'a {
    mol.incident_bonds(atom_id)
        .into_iter()
        .flatten()
        .filter(|(bond_id, _)| ring_membership.bond_in_ring(*bond_id))
        .map(move |(_, bond)| {
            (
                bond,
                bond.other_atom(atom_id).expect("the bond joins the atom"),
            )
        })
}

fn mancude_atoms(
    mol: &Topology,
    types: &[MancudeAtomType],
    parts: &[usize],
    ring_membership: &RingMembership,
) -> Vec<Option<MancudeAtom>> {
    let mut atoms = vec![None; mol.atom_count()];
    let mut charged_parts = Vec::<usize>::new();
    for (atom_id, _) in mol.atoms() {
        let part = parts[atom_id.index()];
        if part == 0 {
            continue;
        }
        let atom_type = types[atom_id.index()];
        if atom_type.is_charged_sp2() && !charged_parts.contains(&part) {
            charged_parts.push(part);
        }
        let mut numerator = 0u32;
        let mut denominator = 0u32;
        let mut first_neighbor = None;
        for (_, neighbor) in part_neighbors(mol, atom_id, ring_membership) {
            if parts[neighbor.index()] != part {
                continue;
            }
            if let Some(atom) = mol.atom(neighbor) {
                numerator += u32::from(atom.element().atomic_number());
                denominator += 1;
                first_neighbor.get_or_insert(neighbor);
            }
        }
        atoms[atom_id.index()] = Some(MancudeAtom {
            duplicate_atomic_number: AtomicNumberFraction::new(numerator, denominator),
            charged_duplicate_of: first_neighbor.filter(|_| atom_type.is_charged_sp2()),
        });
    }

    // A delocalized ring ion: the drawn pi-bond duplicates (counted from both
    // ends) are shared by all of its atoms.
    for part in charged_parts {
        let mut numerator = 0u32;
        let mut denominator = 0u32;
        for (atom_id, _) in mol.atoms() {
            if parts[atom_id.index()] != part {
                continue;
            }
            denominator += 1;
            for (bond, neighbor) in part_neighbors(mol, atom_id, ring_membership) {
                let bond_order = cip_bond_order(bond.order());
                if bond_order > 1 && parts[neighbor.index()] == part {
                    if let Some(neighbor_atom) = mol.atom(neighbor) {
                        numerator += u32::from(bond_order - 1)
                            * u32::from(neighbor_atom.element().atomic_number());
                    }
                }
            }
        }
        let average = AtomicNumberFraction::new(numerator, denominator);
        for (atom_id, _) in mol.atoms() {
            if parts[atom_id.index()] == part {
                if let Some(atom) = atoms[atom_id.index()].as_mut() {
                    atom.duplicate_atomic_number = average;
                }
            }
        }
    }
    atoms
}

#[cfg(test)]
mod tests;
