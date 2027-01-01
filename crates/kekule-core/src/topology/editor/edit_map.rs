//! [`EditMap`], the index correspondence of one edit.
use crate::fixed_u32_id::FixedId;

use super::{AtomIndex, BondIndex, ChainIndex, ResidueIndex};
use crate::topology::Topology;

/// The correspondence from the indices of one topology to those of another
/// that an edit made from it.
///
/// [`TopologyEditor::finish`](super::TopologyEditor::finish) returns the map
/// from draft indices to published ones: draft index `i` of an atom is atom
/// `i` of the source topology for `i` below
/// [`Self::source_atom_count`], and an added atom above. A deleted atom maps
/// to `None`. Surviving atoms keep their order and added atoms follow them,
/// so the published atoms are the surviving source atoms, then the
/// surviving added ones. Bonds, residues, and chains map the same way.
/// [`TopologyEditor::append`](super::TopologyEditor::append),
/// [`Topology::subset`](crate::topology::Topology::subset), and
/// [`Molecule::to_topology`](crate::topology::Molecule::to_topology) return
/// maps of the same shape. An append map leads into the draft, so only the
/// appended atoms of its target have an old atom.
///
/// [`Geometry::remap`](crate::structure::Geometry::remap) carries
/// coordinates through a map.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EditMap {
    atoms: Vec<Option<AtomIndex>>,
    bonds: Vec<Option<BondIndex>>,
    chains: Vec<Option<ChainIndex>>,
    residues: Vec<Option<ResidueIndex>>,
    source_atoms: usize,
    /// The source's bonds, chains, and residues; entries past them are
    /// added ones.
    source_rest: [usize; 3],
    atom_count: usize,
}

/// A topology that an operation rewrote, with what it did.
#[derive(Debug, Clone)]
pub struct Rewrite<R> {
    /// The new topology. It carries no perception.
    pub topology: Topology,
    /// The input's indices in [`Self::topology`].
    pub edit_map: EditMap,
    /// What the operation did.
    pub report: R,
}

impl EditMap {
    /// A map of atoms and bonds into a target of `atom_count` atoms, whose
    /// first `source_atoms` atom entries are source atoms; hierarchy entries
    /// follow with [`Self::set_hierarchy`].
    pub(crate) fn new(
        atoms: Vec<Option<AtomIndex>>,
        bonds: Vec<Option<BondIndex>>,
        source_atoms: usize,
        atom_count: usize,
    ) -> Self {
        debug_assert!(atoms.iter().flatten().all(|atom| atom.index() < atom_count));
        Self {
            source_rest: [bonds.len(), 0, 0],
            atoms,
            bonds,
            chains: Vec::new(),
            residues: Vec::new(),
            source_atoms,
            atom_count,
        }
    }

    /// Records how many bonds, chains, and residues the source had, when
    /// the map lists added ones past them.
    pub(crate) fn set_source_counts(&mut self, bonds: usize, chains: usize, residues: usize) {
        self.source_rest = [bonds, chains, residues];
    }

    /// The map of a topology to itself.
    #[doc(hidden)]
    pub fn identity(atoms: usize, bonds: usize, chains: usize, residues: usize) -> Self {
        let mut map = Self::new(
            (0..atoms).map(|i| Some(AtomIndex::from_index(i))).collect(),
            (0..bonds).map(|i| Some(BondIndex::from_index(i))).collect(),
            atoms,
            atoms,
        );
        map.set_hierarchy((
            (0..chains)
                .map(|i| Some(ChainIndex::from_index(i)))
                .collect(),
            (0..residues)
                .map(|i| Some(ResidueIndex::from_index(i)))
                .collect(),
        ));
        map
    }

    /// This map followed by `next`, a map from this map's target: an entry
    /// either map drops is `None`.
    pub(crate) fn then(&self, next: &Self) -> Self {
        fn compose<T: Copy>(first: &[Option<T>], next: impl Fn(T) -> Option<T>) -> Vec<Option<T>> {
            first.iter().map(|entry| entry.and_then(&next)).collect()
        }
        let mut map = Self::new(
            compose(&self.atoms, |atom| next.atom(atom)),
            compose(&self.bonds, |bond| next.bond(bond)),
            self.source_atoms,
            next.atom_count,
        );
        map.set_hierarchy((
            compose(&self.chains, |chain| next.chain(chain)),
            compose(&self.residues, |residue| next.residue(residue)),
        ));
        map.source_rest = self.source_rest;
        map
    }

    pub(crate) fn set_hierarchy(
        &mut self,
        (chains, residues): (Vec<Option<ChainIndex>>, Vec<Option<ResidueIndex>>),
    ) {
        self.source_rest[1] = chains.len();
        self.source_rest[2] = residues.len();
        self.chains = chains;
        self.residues = residues;
    }

    /// The new index of atom `old`, or `None` when it was deleted or is out
    /// of range.
    pub fn atom(&self, old: AtomIndex) -> Option<AtomIndex> {
        self.atoms.get(old.index()).copied().flatten()
    }

    /// The new index of bond `old`, or `None` when it was deleted or is out
    /// of range.
    pub fn bond(&self, old: BondIndex) -> Option<BondIndex> {
        self.bonds.get(old.index()).copied().flatten()
    }

    /// The new index of residue `old`, or `None` when it was deleted or is
    /// out of range.
    pub fn residue(&self, old: ResidueIndex) -> Option<ResidueIndex> {
        self.residues.get(old.index()).copied().flatten()
    }

    /// The new index of chain `old`, or `None` when it was deleted or is out
    /// of range.
    pub fn chain(&self, old: ChainIndex) -> Option<ChainIndex> {
        self.chains.get(old.index()).copied().flatten()
    }

    /// The new index of every old atom, in old order.
    pub fn atoms(&self) -> &[Option<AtomIndex>] {
        &self.atoms
    }

    /// The new index of every old bond, in old order.
    pub fn bonds(&self) -> &[Option<BondIndex>] {
        &self.bonds
    }

    /// The new index of every old residue, in old order.
    pub fn residues(&self) -> &[Option<ResidueIndex>] {
        &self.residues
    }

    /// The new index of every old chain, in old order.
    pub fn chains(&self) -> &[Option<ChainIndex>] {
        &self.chains
    }

    /// The number of atoms of the source topology; old indices from it on
    /// are added atoms.
    pub fn source_atom_count(&self) -> usize {
        self.source_atoms
    }

    /// The number of atoms of the target: the new topology, or the draft of
    /// an append.
    pub fn atom_count(&self) -> usize {
        self.atom_count
    }

    /// The old index of every new atom, in new order; `None` for a target
    /// atom no old atom maps to, such as a draft atom an append did not add.
    pub fn inverse_atoms(&self) -> Vec<Option<AtomIndex>> {
        let mut inverse = vec![None; self.atom_count];
        for (old, new) in self.atoms.iter().enumerate() {
            if let Some(new) = new {
                inverse[new.index()] = Some(AtomIndex::from_index(old));
            }
        }
        inverse
    }

    /// The number of added atoms that survive: the new atoms past the
    /// surviving source atoms.
    pub fn added_atom_count(&self) -> usize {
        self.atoms[self.source_atoms.min(self.atoms.len())..]
            .iter()
            .flatten()
            .count()
    }

    /// Whether every old atom, bond, residue, and chain keeps its index and
    /// none was added.
    pub fn is_identity(&self) -> bool {
        fn same<T: FixedId>(entries: &[Option<T>]) -> bool {
            entries
                .iter()
                .enumerate()
                .all(|(old, new)| new.is_some_and(|new| new.index() == old))
        }
        self.source_atoms == self.atoms.len()
            && self.source_rest == [self.bonds.len(), self.chains.len(), self.residues.len()]
            && same(&self.atoms)
            && same(&self.bonds)
            && same(&self.residues)
            && same(&self.chains)
    }
}
