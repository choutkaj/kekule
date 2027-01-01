use crate::diagnostics::ChemistryError;
use crate::perception::Perceived;
use crate::perception::Perception;
use std::collections::{BTreeMap, VecDeque};

use crate::perception::rings::compute_ring_membership;

mod labeling;
mod refinement;

use kekule_core::molecule::{Atom, Bond, BondOrder};
use kekule_core::topology::Topology;
use kekule_core::topology::{AtomIndex, BondIndex};
pub(crate) use labeling::{canonical_labels, LabelStereo, LabelingGraph};
#[doc(hidden)]
pub use refinement::dense_ranks;
#[doc(hidden)]
pub use refinement::refine_infallibly;

/// Canonical symmetry classes of a molecule's atoms, from
/// [`canonical_atom_ranking`].
///
/// Ranks are dense from zero and ordered by graph invariants, so atoms share a
/// rank exactly when the ranking finds them equivalent. Ranks are independent
/// of atom order and IDs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CanonicalAtomRanking {
    ranks: Vec<(AtomIndex, u32)>,
}

impl CanonicalAtomRanking {
    /// Every atom with its rank, in ascending atom ID order.
    pub fn iter(&self) -> impl Iterator<Item = (AtomIndex, u32)> + '_ {
        self.ranks.iter().copied()
    }

    /// The rank of `atom`, or `None` when it was not in the ranked molecule.
    pub fn rank_of(&self, atom: AtomIndex) -> Option<u32> {
        self.ranks
            .iter()
            .find_map(|(id, rank)| (*id == atom).then_some(*rank))
    }

    /// The number of distinct ranks, that is, of equivalence classes.
    pub fn rank_count(&self) -> usize {
        self.ranks
            .iter()
            .map(|(_, rank)| *rank)
            .collect::<std::collections::BTreeSet<_>>()
            .len()
    }
}

/// Computes deterministic canonical equivalence classes without mutation.
///
/// Ranking is a graph-derived result and does not reorder or mutate a molecule.
/// Hydrogen comparison uses declared counts plus installed implicit counts;
/// equal totals are equivalent regardless of how the counts are stored.
/// Run valence perception first to include inferred hydrogens. Without it,
/// only declared hydrogens contribute. Source declarations remain unchanged.
///
/// # Errors
///
/// [`TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
/// when `perception` was computed for another topology.
pub fn canonical_atom_ranking(
    topology: &Topology,
    perception: &Perception,
) -> Result<CanonicalAtomRanking, ChemistryError> {
    let mol = Perceived::paired(topology, perception)?;
    let atoms = mol.atom_indices().collect::<Vec<_>>();
    let neighbors = bonded_neighbors(mol, &atoms);
    let mut ranks = ordinary_ranks(mol, &atoms, &neighbors);

    // Ordinary color refinement cannot distinguish every inequivalent atom in
    // highly symmetric fused and bridged ring systems. RDKit handles the same
    // limitation with a second, ring-topology-aware partition pass. Use a
    // rooted breadth-first signature of the cyclic subgraph here: level widths
    // capture global ring distances and revisit multiplicities capture where
    // paths reconverge. These are graph invariants, not atom-order tie breakers,
    // so genuinely symmetry-equivalent atoms retain the same rank.
    if should_refine_ring_topology(mol, &atoms, &ranks) {
        let ring_topology = ring_topology_signatures(&mol, &atoms);
        refine_infallibly(&mut ranks, |ranks| {
            (0..atoms.len())
                .map(|atom| {
                    (
                        ranks[atom],
                        &ring_topology[atoms[atom].index()],
                        environment(&neighbors[atom], ranks),
                    )
                })
                .collect()
        });
    }

    Ok(CanonicalAtomRanking {
        ranks: atoms
            .into_iter()
            .zip(ranks)
            .map(|(atom, rank)| (atom, u32::try_from(rank).expect("a rank fits in u32")))
            .collect(),
    })
}

/// Each of `atoms`' bonds as its bond code and the neighbor's position in
/// `atoms`.
fn bonded_neighbors(mol: Perceived<'_>, atoms: &[AtomIndex]) -> Vec<Vec<((u8, bool), usize)>> {
    let mut dense = vec![usize::MAX; mol.atom_count()];
    for (index, atom) in atoms.iter().enumerate() {
        dense[atom.index()] = index;
    }
    atoms
        .iter()
        .map(|atom| {
            mol.incident_bonds(*atom)
                .expect("atom_ids should only yield live atoms")
                .map(|(bond_id, bond)| {
                    (
                        bond_code(mol, bond_id, bond),
                        dense[bond
                            .other_atom(*atom)
                            .expect("the bond joins the atom")
                            .index()],
                    )
                })
                .collect()
        })
        .collect()
}

/// The ranks of `atoms`, in their order, refined from their own signatures
/// by their bonded neighbors.
fn ordinary_ranks(
    mol: Perceived<'_>,
    atoms: &[AtomIndex],
    neighbors: &[Vec<((u8, bool), usize)>],
) -> Vec<usize> {
    let mut ranks = dense_ranks(
        &atoms
            .iter()
            .zip(neighbors)
            .map(|(atom, bonds)| {
                let payload = mol
                    .atom(*atom)
                    .expect("atom_ids should only yield live atoms");
                atom_signature(mol, *atom, payload, bonds.len())
            })
            .collect::<Vec<_>>(),
    );
    refine_infallibly(&mut ranks, |ranks| {
        neighbors
            .iter()
            .enumerate()
            .map(|(atom, bonds)| (ranks[atom], environment(bonds, ranks)))
            .collect()
    });
    ranks
}

/// An atom's bonds as sorted (bond code, neighbor rank) pairs.
fn environment(bonds: &[((u8, bool), usize)], ranks: &[usize]) -> Vec<((u8, bool), usize)> {
    let mut environment = bonds
        .iter()
        .map(|&(bond, neighbor)| (bond, ranks[neighbor]))
        .collect::<Vec<_>>();
    environment.sort_unstable();
    environment
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct AtomSignature {
    atomic_number: u8,
    isotope: u16,
    formal_charge: i8,
    radical: Option<(u8, Option<u8>)>,
    implicit_hydrogens: usize,
    atom_map: u32,
    degree: usize,
}

fn atom_signature(
    mol: Perceived<'_>,
    atom_id: AtomIndex,
    atom: &Atom,
    degree: usize,
) -> AtomSignature {
    AtomSignature {
        atomic_number: atom.element().atomic_number(),
        isotope: atom.isotope().map_or(0, std::num::NonZero::get),
        formal_charge: atom.formal_charge(),
        radical: atom
            .radical()
            .map(|radical| (radical.electron_count(), radical.spin_multiplicity())),
        implicit_hydrogens: mol.implicit_hydrogens(atom_id).unwrap_or(0),
        atom_map: atom.atom_map().map_or(0, std::num::NonZero::get),
        degree,
    }
}

fn bond_code(mol: Perceived<'_>, bond_id: BondIndex, bond: &Bond) -> (u8, bool) {
    if mol
        .perception()
        .aromaticity()
        .map(|aromaticity| aromaticity.bond_is_aromatic(bond_id))
        == Some(true)
    {
        return (5, true);
    }
    let order = match bond.order() {
        BondOrder::Zero => 0,
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
        BondOrder::Dative => 6,
    };
    (order, false)
}

#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
struct RingTopologySignature {
    level_widths: Vec<usize>,
    revisit_multiplicities: Vec<Vec<usize>>,
}

/// `ranks` holds the rank of each of `atoms`, in their order.
fn should_refine_ring_topology(mol: Perceived<'_>, atoms: &[AtomIndex], ranks: &[usize]) -> bool {
    let membership = compute_ring_membership(&mol);
    let ring_atoms = (0..atoms.len())
        .filter(|&atom| membership.atom_in_ring(atoms[atom]))
        .collect::<Vec<_>>();
    if ring_atoms.is_empty() {
        return false;
    }

    let mut class_sizes = BTreeMap::<usize, usize>::new();
    for rank in ranks {
        *class_sizes.entry(*rank).or_default() += 1;
    }
    let symmetric_ring_atoms = ring_atoms
        .iter()
        .filter(|&&atom| class_sizes[&ranks[atom]] > 2)
        .count();
    if symmetric_ring_atoms * 2 <= ring_atoms.len() {
        return false;
    }

    // A supplied ring set is reused unless the depth-first fallback chose
    // it, so the ranking never depends on the caller's search bounds.
    let mut computed = None;
    let ring_set = if let Some(ring_set) = crate::perception::complete_ring_set(mol.perception()) {
        ring_set
    } else {
        let staged = computed.insert(Perception::empty(&mol));
        let options = crate::perception::rings::RingPerceptionOptions::for_molecule(&mol);
        if crate::perception::rings::perceive_rings(&mol, staged, &options).is_err() {
            return false;
        }
        staged
            .rings()
            .and_then(|rings| rings.ring_set())
            .expect("rings installed")
    };
    let mut ring_counts = vec![0usize; mol.atom_count()];
    for ring in ring_set.rings() {
        for atom in &ring.atoms {
            ring_counts[atom.index()] += 1;
        }
    }
    ring_atoms
        .iter()
        .any(|&atom| ring_counts[atoms[atom].index()] > 1 && class_sizes[&ranks[atom]] > 1)
}

fn ring_topology_signatures(mol: &Topology, atoms: &[AtomIndex]) -> Vec<RingTopologySignature> {
    let membership = compute_ring_membership(mol);
    let mut signatures = vec![RingTopologySignature::default(); mol.atom_count()];
    for &root in atoms {
        if membership.atom_in_ring(root) {
            signatures[root.index()] = ring_topology_signature(mol, root, &membership);
        }
    }
    signatures
}

fn ring_topology_signature(
    mol: &Topology,
    root: AtomIndex,
    membership: &crate::perception::RingMembership,
) -> RingTopologySignature {
    let mut signature = RingTopologySignature::default();
    let mut visited = vec![false; mol.atom_count()];
    let mut frontier = VecDeque::from([root]);
    visited[root.index()] = true;

    while !frontier.is_empty() {
        let current_level = frontier.drain(..).collect::<Vec<_>>();
        let mut current_flags = vec![false; mol.atom_count()];
        for atom in &current_level {
            current_flags[atom.index()] = true;
        }

        let mut next_level = Vec::<AtomIndex>::new();
        for atom in current_level {
            // Substituents are counted in the preceding level but ring
            // topology traversal stops when it leaves the cyclic subgraph.
            if !membership.atom_in_ring(atom) {
                continue;
            }
            for (_, bond) in mol.incident_bonds(atom).expect("ring atom should be live") {
                let neighbor = bond.other_atom(atom).expect("the bond joins the atom");
                if !visited[neighbor.index()] {
                    visited[neighbor.index()] = true;
                    next_level.push(neighbor);
                }
            }
        }

        let mut next_flags = vec![false; mol.atom_count()];
        for atom in &next_level {
            next_flags[atom.index()] = true;
        }
        let mut revisits = vec![0usize; mol.atom_count()];
        for atom in &next_level {
            for (_, bond) in mol
                .incident_bonds(*atom)
                .expect("ring-neighbor atom should be live")
            {
                let neighbor = bond.other_atom(*atom).expect("the bond joins the atom");
                if current_flags[neighbor.index()] || next_flags[neighbor.index()] {
                    revisits[neighbor.index()] += 1;
                }
            }
        }
        let mut revisit_multiplicities = revisits
            .into_iter()
            .filter(|count| *count != 0)
            .collect::<Vec<_>>();
        revisit_multiplicities.sort_unstable();

        signature.level_widths.push(next_level.len());
        signature
            .revisit_multiplicities
            .push(revisit_multiplicities);
        frontier.extend(next_level);
    }

    signature
}

#[cfg(test)]
mod tests;
