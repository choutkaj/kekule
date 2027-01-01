//! Closed-shell nitrogen inversion eligibility under the RDKit-like convention,
//! and hydrogen exchange at protonated amines. This is a discrete stereo
//! model, not a prediction of an inversion barrier.
use super::*;
use crate::perception::aromaticity::count_rdkit_like_atom_pi_electrons;
use crate::perception::Perceived;
use kekule_core::molecule::valence_model::{rdkit_default_valence, rdkit_outer_electrons};
use kekule_core::stereo::StereoCarrier;

pub(super) fn classified(mol: &Topology, center: AtomIndex) -> bool {
    let atom = mol.atom(center).expect("live stereo center");
    atom.element().symbol() == "N"
        && atom.formal_charge() == 0
        && atom.radical().is_none()
        && mol
            .incident_bonds(center)
            .expect("live center")
            .all(|(_, bond)| {
                matches!(
                    bond.order(),
                    BondOrder::Single | BondOrder::Double | BondOrder::Triple
                )
            })
}

pub(super) fn lone_pair_is_stereogenic(mol: Perceived<'_>, center: AtomIndex) -> bool {
    classified(&mol, center) && inversion_is_blocked(mol, center)
}

/// A protonated amine (`R3NH+`, any hydrogen isotope) loses its configuration
/// by deprotonation, inversion and reprotonation, so it keeps one only where
/// the neutral amine's inversion is blocked.
pub(super) fn exchanges_hydrogen(
    mol: Perceived<'_>,
    center: AtomIndex,
    carriers: &[StereoCarrier],
) -> bool {
    let atom = mol.atom(center).expect("live stereo center");
    atom.element().symbol() == "N"
        && atom.formal_charge() == 1
        && atom.radical().is_none()
        && carriers.iter().any(|carrier| match carrier {
            StereoCarrier::ImplicitHydrogen => true,
            StereoCarrier::Atom(id) => mol
                .atom(*id)
                .is_some_and(|ligand| ligand.element().symbol() == "H"),
            StereoCarrier::ImplicitLonePair => false,
        })
        && !inversion_is_blocked(mol, center)
}

/// Whether the cage or ring around a nitrogen with single, non-aromatic bonds
/// keeps it pyramidal. The bridgehead of a small cage cannot flatten whatever
/// its neighbors, as in Tröger's base or 2-quinuclidone. Elsewhere a
/// conjugated neighbor lets the nitrogen flatten and invert: in a
/// three-membered ring, and at a bridgehead whose rings are large enough to
/// let it flatten, such as a lactam nitrogen of a ring fused into a
/// macrocycle.
fn inversion_is_blocked(mol: Perceived<'_>, center: AtomIndex) -> bool {
    if mol
        .incident_bonds(center)
        .expect("live center")
        .any(|(id, bond)| {
            bond.order() != BondOrder::Single
                || mol
                    .perception()
                    .aromaticity()
                    .map(|aromaticity| aromaticity.bond_is_aromatic(id))
                    == Some(true)
        })
    {
        return false;
    }
    let bridgehead = bridgehead(mol, center);
    if bridgehead && in_small_cage(mol, center) {
        return true;
    }
    if mol
        .neighbors(center)
        .expect("live center")
        .any(|neighbor| conjugated_neighbor(mol, center, neighbor))
    {
        return false;
    }
    // A three-membered ring can be identified directly, independently of any
    // selected ring basis. Hydrogen storage does not change ligand geometry.
    let neighbors: Vec<_> = mol.neighbors(center).expect("live center").collect();
    bridgehead
        || neighbors.iter().enumerate().any(|(i, &a)| {
            neighbors[i + 1..].iter().any(|&b| {
                mol.bond_between(a, b).is_some_and(|id| {
                    !matches!(
                        mol.bond(id).expect("live bond").order(),
                        BondOrder::Zero | BondOrder::Dative
                    )
                })
            })
        })
}

/// Whether `center` and another bridgehead form a small cage, whose rings
/// keep both pyramidal; see [`symmetry::cage_pair`].
fn in_small_cage(mol: Perceived<'_>, center: AtomIndex) -> bool {
    let membership = mol
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .expect("prepared ring membership");
    mol.atom_indices().any(|other| {
        other != center
            && mol
                .incident_bonds(other)
                .expect("live atom")
                .filter(|(id, _)| membership.bond_in_ring(*id))
                .count()
                >= 3
            && symmetry::cage_pair(&mol, center, other)
    })
}

fn degree(mol: Perceived<'_>, atom: AtomIndex) -> usize {
    mol.neighbors(atom).expect("live atom").count() + usize::from(atom_hydrogen_count(mol, atom))
}

fn conjugation_donor(mol: Perceived<'_>, id: AtomIndex) -> bool {
    let atom = mol.atom(id).expect("live atom");
    let valence = kekule_core::molecule::valence_model::explicit_valence(&mol, id)
        + usize::from(atom_hydrogen_count(mol, id));
    if atom.formal_charge() == 0
        && rdkit_default_valence(atom).is_some_and(|minimum| valence > usize::from(minimum))
    {
        return false;
    }
    let outer = rdkit_outer_electrons(atom);
    (atom.element().atomic_number() <= 10
        || !matches!(outer, 5 | 6)
        || outer == 6 && degree(mol, id) < 2)
        && count_rdkit_like_atom_pi_electrons(mol, id, atom).is_some_and(|n| n > 0)
}

fn conjugated_neighbor(mol: Perceived<'_>, center: AtomIndex, neighbor: AtomIndex) -> bool {
    if !(2..=3).contains(&degree(mol, neighbor)) || !conjugation_donor(mol, neighbor) {
        return false;
    }
    mol.incident_bonds(neighbor)
        .expect("live neighbor")
        .any(|(id, bond)| {
            let other = bond.other_atom(neighbor).expect("the bond joins the atom");
            other != center
                && (matches!(bond.order(), BondOrder::Double | BondOrder::Triple)
                    || mol
                        .perception()
                        .aromaticity()
                        .map(|aromaticity| aromaticity.bond_is_aromatic(id))
                        == Some(true))
                && conjugation_donor(mol, other)
        })
}

fn bridgehead(mol: Perceived<'_>, center: AtomIndex) -> bool {
    let membership = mol
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .expect("prepared ring membership");
    if mol
        .incident_bonds(center)
        .expect("live center")
        .filter(|(id, _)| membership.bond_in_ring(*id))
        .count()
        < 3
    {
        return false;
    }
    let rings: Vec<_> = mol
        .perception()
        .rings()
        .and_then(|rings| rings.ring_set())
        .expect("prepared ring set")
        .rings()
        .iter()
        .filter(|ring| ring.atoms.contains(&center))
        .collect();
    // RDKit's bridgehead convention: every selected ring at the center must
    // overlap another such ring by at least two bonds. Three incident ring
    // bonds alone would also accept ordinary fused-ring junctions.
    !rings.is_empty()
        && rings.iter().enumerate().all(|(i, ring)| {
            rings.iter().enumerate().any(|(j, other)| {
                i != j
                    && ring
                        .bonds
                        .iter()
                        .filter(|bond| other.bonds.contains(bond))
                        .take(2)
                        .count()
                        == 2
            })
        })
}
