//! Whole-entity expansions over a dense atom bit mask, the one implementation
//! behind [`AtomSelection`](super::AtomSelection)'s expansions and the
//! selection language's `by` terms.

use crate::fixed_u32_id::FixedId;
use crate::topology::{AtomIndex, Topology};

/// The entity an expansion completes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[doc(hidden)]
pub enum Expansion {
    /// Every atom placed in a touched residue.
    Residues,
    /// Every atom placed in a residue of a touched chain.
    Chains,
    /// Every atom of a touched molecule (connected component).
    Molecules,
}

/// Adds to `mask`, laid out as
/// [`AtomSelection::to_mask`](super::AtomSelection::to_mask) over
/// `topology`, every atom of each entity at `level` that holds a set atom.
/// Set atoms stay set, including atoms outside every residue.
#[doc(hidden)]
pub fn expand_mask(topology: &Topology, mask: &mut [u64], level: Expansion) {
    match level {
        Expansion::Molecules => {
            let mut molecules = vec![false; topology.molecule_count()];
            for index in ones(mask) {
                let molecule = topology
                    .molecule_of(AtomIndex::from_index(index))
                    .expect("mask bits address topology atoms");
                molecules[molecule.index()] = true;
            }
            for molecule in topology.molecules() {
                if molecules[molecule.index()] {
                    for atom in molecule.atom_indices() {
                        set(mask, atom.index());
                    }
                }
            }
        }
        Expansion::Residues | Expansion::Chains => {
            let mut residues = vec![false; topology.residue_count()];
            let mut chains = vec![false; topology.chain_count()];
            for index in ones(mask) {
                if let Some(residue) = topology.residue_of(AtomIndex::from_index(index)) {
                    residues[residue.index().index()] = true;
                    chains[residue.chain().index().index()] = true;
                }
            }
            for residue in topology.residues() {
                let selected = match level {
                    Expansion::Residues => residues[residue.index().index()],
                    _ => chains[residue.chain().index().index()],
                };
                if selected {
                    for atom in residue.atom_indices() {
                        set(mask, atom.index());
                    }
                }
            }
        }
    }
}

fn set(mask: &mut [u64], index: usize) {
    mask[index / 64] |= 1 << (index % 64);
}

fn ones(mask: &[u64]) -> impl Iterator<Item = usize> + '_ {
    mask.iter().enumerate().flat_map(|(position, &word)| {
        let mut word = word;
        std::iter::from_fn(move || {
            (word != 0).then(|| {
                let bit = word.trailing_zeros() as usize;
                word &= word - 1;
                position * 64 + bit
            })
        })
    })
}
