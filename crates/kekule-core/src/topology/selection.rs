use crate::diagnostics::{Countable, EditError, EditErrorKind, LengthMismatch, TopologyMismatch};
use crate::fixed_u32_id::FixedId;
use std::ops::Range;
use std::sync::Arc;

use crate::molecule::Atom;

use super::{AtomIndex, BondIndex, ChainView, EditMap, Molecule, ResidueView, Topology};

mod bonds;
mod expand;
pub use bonds::{BondSelection, BondSelectionMode};
#[doc(hidden)]
pub use expand::expand_mask;
#[doc(hidden)]
pub use expand::Expansion;

/// A topology-bound, sorted, unique atom selection.
///
/// Empty selections retain their topology. Equality and set operations use
/// layout identity ([`Topology::shares_layout`]), not chemical equality, so
/// selections made before and after perception combine and compare equal.
/// Indices are interpreted in the bound layout and carry no provenance of their
/// own. Selections are static sets, not stored queries. See [`BondSelection`]
/// for independently selected bonds.
///
/// # Selection sources
///
/// | Source | Constructors |
/// | --- | --- |
/// | A condition on atoms, residues, chains, or molecules | [`Topology::select_atoms`], [`Topology::select_residues`], [`Topology::select_chains`], [`Topology::select_molecules`] |
/// | Selection-language text | `select::atoms` |
/// | Picking | [`Self::from_atoms`] |
/// | Atom order, such as a host's indices or bit mask | [`Self::from_sorted_indices`], [`Self::from_mask`] |
/// | All/none | [`Self::all`], [`Self::empty`] |
/// | Substructure matches | `substructure::selection_of_matches` |
/// | Cartesian distance in one structure | [`crate::structure::measure::within`] |
///
/// Residue, chain, and molecule conditions select the atoms of the entities
/// that meet them, not the entities. Implicit hydrogens are not atoms and
/// cannot be selected separately. Conditions can read charge, bond
/// environment, properties, or perceived chemistry through captured values,
/// without growing a separate query language. [`Self::filter`] restricts an
/// existing set.
///
/// ```
/// use kekule::molecule::Element;
/// use kekule::topology::MoleculeClass;
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// let topology = kekule::smiles::read("CCO.O")?;
/// let carbons = topology.select_atoms(|_, atom| atom.element() == Element::C);
/// let water = topology.select_molecules(|molecule| molecule.class() == MoleculeClass::Water);
/// assert_eq!(carbons.len(), 2);
/// assert_eq!(water.iter().collect::<Vec<_>>(), [kekule::topology::AtomIndex::new(3)]);
/// for molecule in carbons.molecules() {
///     assert_eq!(molecule.index(), 0);
/// }
/// # Ok(())
/// # }
/// ```
///
/// # Interactive selection
///
/// ```
/// use std::sync::Arc;
/// use kekule::{smiles, topology::{AtomIndex, AtomSelection, BondSelectionMode}};
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// let topology = smiles::read("CCO")?;
/// let mut selected = AtomSelection::empty(topology.clone());
/// selected.toggle(AtomIndex::new(0))?; // e.g. a picked atom
/// let neighborhood = selected.expand_bonded(1);
/// selected = selected.union(&neighborhood)?;
/// let highlighted_bonds = selected.to_bonds(BondSelectionMode::Internal);
/// assert_eq!(selected.len(), 2);
/// assert_eq!(highlighted_bonds.len(), 1);
/// let endpoints = highlighted_bonds.to_atoms();
/// assert_eq!(selected, endpoints);
/// # Ok(())
/// # }
/// ```
///
/// Union, difference, and symmetric difference add, remove, and toggle groups,
/// and [`Self::complement`] inverts. Atoms are kept in topology order, not in
/// the order they were picked. Testing membership takes logarithmic time;
/// changing one member and combining selections take linear time.
///
/// An edit gives a topology of another layout, which the selection does not
/// fit: [`Self::remap`] carries it through the edit's
/// [`EditMap`](super::EditMap). Changes of properties or coordinates keep the
/// layout, so selections remain usable. [`Topology::subset`] and structure or
/// set slicing consume atom selections as induced subsets.
#[derive(Debug, Clone)]
pub struct AtomSelection {
    topology: Arc<Topology>,
    indices: Vec<AtomIndex>,
}

impl PartialEq for AtomSelection {
    fn eq(&self, other: &Self) -> bool {
        self.topology.shares_layout(&other.topology) && self.indices == other.indices
    }
}

impl Eq for AtomSelection {}

impl AtomSelection {
    /// An empty selection bound to this topology.
    pub fn empty(topology: impl Into<Arc<Topology>>) -> Self {
        let topology = &topology.into();
        Self {
            topology: Arc::clone(topology),
            indices: Vec::new(),
        }
    }

    /// The number of selected atoms.
    pub fn len(&self) -> usize {
        self.indices.len()
    }

    /// Whether no atom is selected.
    pub fn is_empty(&self) -> bool {
        self.indices.is_empty()
    }

    /// Tests membership. Atoms outside the topology are not members.
    pub fn contains(&self, atom: AtomIndex) -> bool {
        self.indices.binary_search(&atom).is_ok()
    }

    fn check(&self, atom: AtomIndex) -> Result<AtomIndex, EditError> {
        if atom.index() < self.topology.atom_count() {
            Ok(atom)
        } else {
            Err(EditError::atom_not_in_topology(atom))
        }
    }

    /// Selects an atom; returns whether membership changed.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom)
    /// for an atom outside the topology; the selection is then unchanged.
    pub fn insert(&mut self, atom: AtomIndex) -> Result<bool, EditError> {
        let atom = self.check(atom)?;
        Ok(insert_index(&mut self.indices, atom))
    }

    /// Deselects an atom; returns whether membership changed.
    ///
    /// # Errors
    ///
    /// As [`Self::insert`].
    pub fn remove(&mut self, atom: AtomIndex) -> Result<bool, EditError> {
        let atom = self.check(atom)?;
        Ok(remove_index(&mut self.indices, atom))
    }

    /// Toggles an atom and returns whether it is now selected.
    ///
    /// # Errors
    ///
    /// As [`Self::insert`].
    pub fn toggle(&mut self, atom: AtomIndex) -> Result<bool, EditError> {
        let atom = self.check(atom)?;
        Ok(toggle_index(&mut self.indices, atom))
    }

    /// Removes all members while retaining the topology binding.
    pub fn clear(&mut self) {
        self.indices.clear();
    }

    /// Keeps selected atoms satisfying a predicate, preserving order.
    pub fn filter(&self, mut predicate: impl FnMut(&Topology, AtomIndex, &Atom) -> bool) -> Self {
        let indices = self
            .indices
            .iter()
            .copied()
            .filter(|&index| {
                let atom = self
                    .topology
                    .atom(index)
                    .expect("selected atoms are in the topology");
                predicate(&self.topology, index, atom)
            })
            .collect();
        Self {
            topology: Arc::clone(&self.topology),
            indices,
        }
    }

    /// Inverts membership within this exact topology.
    pub fn complement(&self) -> Self {
        Self::all(Arc::clone(&self.topology))
            .difference(self)
            .expect("same snapshot")
    }

    /// The atoms in exactly one of the two selections, as for toggling a picked
    /// group.
    ///
    /// # Errors
    ///
    /// As [`Self::union`].
    pub fn symmetric_difference(&self, other: &Self) -> Result<Self, EditError> {
        self.combine(other, true, false, true)
    }

    /// Whether every selected atom is also selected in `other`.
    ///
    /// # Errors
    ///
    /// As [`Self::union`].
    pub fn is_subset(&self, other: &Self) -> Result<bool, EditError> {
        self.ensure_compatible(&other.topology)?;
        Ok(self.indices.iter().all(|index| other.contains(*index)))
    }

    /// Whether the selections share no atoms.
    ///
    /// # Errors
    ///
    /// As [`Self::union`].
    pub fn is_disjoint(&self, other: &Self) -> Result<bool, EditError> {
        self.ensure_compatible(&other.topology)?;
        Ok(self.indices.iter().all(|index| !other.contains(*index)))
    }

    /// The atoms in either selection.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::TopologyMismatch`](crate::diagnostics::EditErrorKind::TopologyMismatch)
    /// when the selections belong to different topology layouts, even when one
    /// is empty.
    pub fn union(&self, other: &Self) -> Result<Self, EditError> {
        self.combine(other, true, true, true)
    }

    /// The atoms in both selections.
    ///
    /// # Errors
    ///
    /// As [`Self::union`].
    pub fn intersection(&self, other: &Self) -> Result<Self, EditError> {
        self.combine(other, false, true, false)
    }

    /// The atoms in this selection that are not in `other`.
    ///
    /// # Errors
    ///
    /// As [`Self::union`].
    pub fn difference(&self, other: &Self) -> Result<Self, EditError> {
        self.combine(other, true, false, false)
    }

    fn combine(
        &self,
        other: &Self,
        left_only: bool,
        both: bool,
        right_only: bool,
    ) -> Result<Self, EditError> {
        self.ensure_compatible(&other.topology)?;
        Ok(Self {
            topology: Arc::clone(&self.topology),
            indices: combine_indices(&self.indices, &other.indices, left_only, both, right_only),
        })
    }

    /// Adds every atom in each touched residue. Selected atoms without a
    /// hierarchy assignment remain selected. This never removes an atom.
    pub fn expand_to_residues(&self) -> Self {
        self.expanded(Expansion::Residues)
    }

    /// Adds all atoms in each touched molecule (connected component).
    pub fn expand_to_molecules(&self) -> Self {
        self.expanded(Expansion::Molecules)
    }

    /// Adds all atoms in each touched chain, retaining atoms without hierarchy.
    /// Chain membership is independent of covalent connectedness.
    pub fn expand_to_chains(&self) -> Self {
        self.expanded(Expansion::Chains)
    }

    fn expanded(&self, level: Expansion) -> Self {
        let mut mask = self.to_mask();
        expand_mask(&self.topology, &mut mask, level);
        Self::from_mask(Arc::clone(&self.topology), &mask)
            .expect("an expanded mask covers the topology's atoms")
    }

    /// Adds atoms at most `steps` asserted bonds away from any selected atom.
    /// Zero steps returns the original set. Traversal follows bonds only and
    /// infers no spatial contacts; selected atoms are always retained.
    pub fn expand_bonded(&self, steps: usize) -> Self {
        let mut visited = vec![false; self.topology.atom_count()];
        let mut frontier = self.indices.clone();
        for index in &self.indices {
            visited[index.index()] = true;
        }
        for _ in 0..steps {
            if frontier.is_empty() {
                break;
            }
            let mut next = Vec::new();
            for atom in frontier {
                let neighbors = self
                    .topology
                    .neighbors(atom)
                    .expect("selected atoms are in the topology");
                for neighbor in neighbors {
                    if !visited[neighbor.index()] {
                        visited[neighbor.index()] = true;
                        next.push(neighbor);
                    }
                }
            }
            frontier = next;
        }
        Self {
            topology: Arc::clone(&self.topology),
            indices: visited
                .into_iter()
                .enumerate()
                .filter(|(_, selected)| *selected)
                .map(|(index, _)| AtomIndex::from_index(index))
                .collect(),
        }
    }

    /// Selects bonds according to explicit endpoint membership. This does not
    /// modify atom membership or perform a structural subset operation.
    pub fn to_bonds(&self, mode: BondSelectionMode) -> BondSelection {
        BondSelection::from_predicate(Arc::clone(&self.topology), |_, _, bond| {
            let a = self.contains(bond.a());
            let b = self.contains(bond.b());
            match mode {
                BondSelectionMode::Internal => a && b,
                BondSelectionMode::Incident => a || b,
                BondSelectionMode::Boundary => a != b,
            }
        })
    }

    /// Selects every atom, sharing this exact topology.
    ///
    /// This is infallible because the topology has already validated its layout.
    pub fn all(topology: impl Into<Arc<Topology>>) -> Self {
        let topology = &topology.into();
        Self {
            topology: Arc::clone(topology),
            indices: (0..topology.atom_count())
                .map(AtomIndex::from_index)
                .collect(),
        }
    }

    /// Selects the given atoms; order and duplicates are ignored.
    ///
    /// Use [`Self::from_sorted_indices`] when the atoms are already sorted
    /// and unique, or [`Self::from_mask`] for a bit mask.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom)
    /// when an atom is not in `topology`.
    pub fn from_atoms(
        topology: impl Into<Arc<Topology>>,
        atoms: impl IntoIterator<Item = AtomIndex>,
    ) -> Result<Self, EditError> {
        let topology = topology.into();
        let count = topology.atom_count();
        let mut indices = atoms
            .into_iter()
            .map(|atom| {
                if atom.index() < count {
                    Ok(atom)
                } else {
                    Err(EditError::atom_not_in_topology(atom))
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        indices.sort_unstable();
        indices.dedup();
        Ok(Self { topology, indices })
    }

    /// Selects atoms that are already strictly increasing, keeping the vector
    /// as the selection's storage.
    ///
    /// The atoms are checked in one pass without sorting, so a host that walks
    /// atom order (for example a selection language resolver) pays time linear
    /// in the selection and no further allocation.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::UnsortedAtom`](crate::diagnostics::EditErrorKind::UnsortedAtom)
    /// at the first atom that is not greater than the one before it, and
    /// otherwise
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom)
    /// at the first atom that is not in the topology.
    pub fn from_sorted_indices(
        topology: impl Into<Arc<Topology>>,
        indices: Vec<AtomIndex>,
    ) -> Result<Self, EditError> {
        let topology = topology.into();
        // A branch-free pass vectorizes; the failing index is found only on error.
        let increasing = indices
            .windows(2)
            .fold(true, |increasing, pair| increasing & (pair[0] < pair[1]));
        if !increasing {
            let pair = indices
                .windows(2)
                .find(|pair| pair[0] >= pair[1])
                .expect("an index is out of order");
            return Err(EditError::unsorted_atom(pair[1]));
        }
        let count = topology.atom_count();
        if indices.last().is_some_and(|last| last.index() >= count) {
            let first = indices.partition_point(|index| index.index() < count);
            return Err(EditError::atom_not_in_topology(indices[first]));
        }
        Ok(Self { topology, indices })
    }

    /// Selects the atoms whose bits are set in a mask over dense atom order.
    ///
    /// Bit `i % 64` of word `i / 64` (least significant bit first) selects atom
    /// `i`. The mask has exactly `atom_count.div_ceil(64)` words, and the bits
    /// past the last atom in its final word are clear. [`Self::to_mask`]
    /// produces this layout.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::AtomMaskLength`](crate::diagnostics::EditErrorKind::AtomMaskLength)
    /// when the mask has a different number of words, or
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom)
    /// at the first set bit past the last atom.
    pub fn from_mask(topology: impl Into<Arc<Topology>>, mask: &[u64]) -> Result<Self, EditError> {
        let topology = topology.into();
        let count = topology.atom_count();
        let expected = count.div_ceil(64);
        if mask.len() != expected {
            return Err(EditError::atom_mask_length(expected, mask.len()));
        }
        let tail = count % 64;
        if let Some(&last) = mask.last().filter(|_| tail != 0) {
            let padding = last >> tail;
            if padding != 0 {
                let index = count + padding.trailing_zeros() as usize;
                let index = u32::try_from(index).unwrap_or(u32::MAX);
                return Err(EditError::atom_not_in_topology(AtomIndex::new(index)));
            }
        }
        let selected = mask.iter().map(|word| word.count_ones() as usize).sum();
        let mut indices = Vec::with_capacity(selected);
        for (position, &word) in mask.iter().enumerate() {
            // Every set bit is an atom, so its word's base fits in u32.
            let base = (position * 64) as u32;
            if word == u64::MAX {
                indices.extend((base..base + 64).map(AtomIndex::new));
                continue;
            }
            let mut word = word;
            while word != 0 {
                indices.push(AtomIndex::new(base + word.trailing_zeros()));
                word &= word - 1;
            }
        }
        Ok(Self { topology, indices })
    }

    /// The selection as a bit mask over atom order, in the layout
    /// [`Self::from_mask`] accepts.
    pub fn to_mask(&self) -> Vec<u64> {
        let mut mask = vec![0; self.topology.atom_count().div_ceil(64)];
        // Bits gather in a register and are stored once per word.
        let (mut position, mut word) = (0, 0u64);
        for index in &self.indices {
            let index = index.index();
            if index / 64 != position {
                mask[position] = word;
                (position, word) = (index / 64, 0);
            }
            word |= 1 << (index % 64);
        }
        if word != 0 {
            mask[position] = word;
        }
        mask
    }

    /// The selection as maximal runs of consecutive atoms, in order.
    pub fn ranges(&self) -> impl Iterator<Item = Range<usize>> + '_ {
        let mut indices = self.indices.iter().map(|index| index.index()).peekable();
        std::iter::from_fn(move || {
            let start = indices.next()?;
            let mut end = start + 1;
            while indices.next_if_eq(&end).is_some() {
                end += 1;
            }
            Some(start..end)
        })
    }

    /// Checks that `topology` shares this selection's layout
    /// ([`Topology::shares_layout`]), so its indices address the same atoms.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::TopologyMismatch`](crate::diagnostics::EditErrorKind::TopologyMismatch)
    /// when the layouts differ.
    pub fn ensure_compatible(&self, topology: &Topology) -> Result<(), EditError> {
        if !self.topology.shares_layout(topology) {
            return Err(EditError::topology_mismatch(TopologyMismatch::Selection));
        }
        Ok(())
    }

    /// The topology this selection is bound to.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// The same topology as a shared handle, without copying it.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// The selected atoms, sorted and unique.
    pub fn indices(&self) -> &[AtomIndex] {
        &self.indices
    }

    /// The selected atoms, in topology order; `&selection` iterates the same.
    pub fn iter(&self) -> std::iter::Copied<std::slice::Iter<'_, AtomIndex>> {
        self.indices.iter().copied()
    }

    /// The residues with a selected atom, in residue order.
    pub fn residues(&self) -> impl Iterator<Item = ResidueView<'_>> + '_ {
        let mut residues = self
            .iter()
            .filter_map(|atom| self.topology.residue_of(atom))
            .map(|residue| residue.index())
            .collect::<Vec<_>>();
        residues.sort_unstable();
        residues.dedup();
        residues
            .into_iter()
            .map(|residue| self.topology.residue(residue).expect("a topology residue"))
    }

    /// The molecules with a selected atom, in molecule order.
    pub fn molecules(&self) -> impl Iterator<Item = Molecule<'_>> + '_ {
        let mut molecules = self
            .iter()
            .filter_map(|atom| self.topology.molecule_of(atom))
            .map(|molecule| molecule.index())
            .collect::<Vec<_>>();
        molecules.sort_unstable();
        molecules.dedup();
        molecules.into_iter().map(|molecule| {
            self.topology
                .molecule(molecule)
                .expect("a topology molecule")
        })
    }

    /// This selection carried through an edit of its topology: the surviving
    /// atoms at their new indices in `edited`, the topology the edit made.
    /// Removed atoms drop out, and added atoms are not selected.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch)
    /// when `map` does not start from this selection's atoms or does not
    /// end at `edited`'s.
    pub fn remap(
        &self,
        map: &EditMap,
        edited: impl Into<Arc<Topology>>,
    ) -> Result<Self, EditError> {
        let edited = edited.into();
        if map.source_atom_count() != self.topology.atom_count() {
            return Err(EditError::length_mismatch(LengthMismatch::new(
                Countable::Atom,
                self.topology.atom_count(),
                map.source_atom_count(),
            )));
        }
        if map.atom_count() != edited.atom_count() {
            return Err(EditError::length_mismatch(LengthMismatch::new(
                Countable::Atom,
                edited.atom_count(),
                map.atom_count(),
            )));
        }
        let atoms = self
            .iter()
            .filter_map(|atom| map.atom(atom))
            .collect::<Vec<_>>();
        Self::from_atoms(edited, atoms)
    }
}

impl<'a> IntoIterator for &'a AtomSelection {
    type Item = AtomIndex;
    type IntoIter = std::iter::Copied<std::slice::Iter<'a, AtomIndex>>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

/// Selections by conditions on atoms and on the residues, chains, and
/// molecules that hold them, bound to this topology's layout.
impl Topology {
    /// The atoms that meet `condition`, which sees each atom's index and atom.
    pub fn select_atoms(
        &self,
        mut condition: impl FnMut(AtomIndex, &Atom) -> bool,
    ) -> AtomSelection {
        let indices = self
            .atoms()
            .filter(|&(index, atom)| condition(index, atom))
            .map(|(index, _)| index)
            .collect();
        AtomSelection {
            topology: Arc::new(self.clone()),
            indices,
        }
    }

    /// The atoms of the residues that meet `condition`.
    pub fn select_residues(
        &self,
        mut condition: impl FnMut(ResidueView<'_>) -> bool,
    ) -> AtomSelection {
        let atoms = self
            .residues()
            .filter(|&residue| condition(residue))
            .flat_map(|residue| residue.atom_indices().iter().copied())
            .collect::<Vec<_>>();
        AtomSelection::from_atoms(self, atoms).expect("the topology's own atoms")
    }

    /// The atoms of the chains that meet `condition`.
    pub fn select_chains(&self, mut condition: impl FnMut(ChainView<'_>) -> bool) -> AtomSelection {
        let atoms = self
            .chains()
            .filter(|&chain| condition(chain))
            .flat_map(|chain| chain.residues())
            .flat_map(|residue| residue.atom_indices().iter().copied())
            .collect::<Vec<_>>();
        AtomSelection::from_atoms(self, atoms).expect("the topology's own atoms")
    }

    /// The atoms of the molecules (connected components) that meet
    /// `condition`.
    pub fn select_molecules(
        &self,
        mut condition: impl FnMut(Molecule<'_>) -> bool,
    ) -> AtomSelection {
        let mut selected = vec![false; self.molecule_count()];
        for molecule in self.molecules() {
            selected[molecule.index()] = condition(molecule);
        }
        let indices = self
            .atom_indices()
            .filter(|&atom| {
                let molecule = self
                    .molecule_of(atom)
                    .expect("topology atoms have molecules");
                selected[molecule.index()]
            })
            .collect();
        AtomSelection {
            topology: Arc::new(self.clone()),
            indices,
        }
    }
}

/// An atom or bond selection references something outside its topology.
impl EditError {
    /// A molecule is not in the topology.
    #[doc(hidden)]
    pub fn molecule_not_in_topology(index: usize) -> Self {
        Self::new(
            EditErrorKind::MissingMolecule(index),
            format!("Molecule {index} is not in the topology."),
        )
    }

    /// An atom is not in the topology.
    #[doc(hidden)]
    pub fn atom_not_in_topology(atom: AtomIndex) -> Self {
        Self::new(
            EditErrorKind::MissingAtom(atom),
            format!("Atom {} is not in the topology.", atom.index()),
        )
    }

    /// A bond is not in the topology.
    pub(crate) fn bond_not_in_topology(bond: BondIndex) -> Self {
        Self::new(
            EditErrorKind::MissingBond(bond),
            format!("Bond {} is not in the topology.", bond.index()),
        )
    }

    /// An atom is not greater than the one before it, in input that must be
    /// strictly increasing.
    pub(crate) fn unsorted_atom(atom: AtomIndex) -> Self {
        Self::new(
            EditErrorKind::UnsortedAtom(atom),
            format!(
                "Atom {} is out of order or repeated in the selection.",
                atom.index()
            ),
        )
    }

    /// An atom mask does not have one bit per atom, rounded up to whole
    /// words.
    pub(crate) fn atom_mask_length(expected: usize, actual: usize) -> Self {
        Self::new(
            EditErrorKind::AtomMaskLength { expected, actual },
            format!("The atom mask has {actual} words, but the topology needs {expected}."),
        )
    }
}

fn insert_index<T: Ord>(indices: &mut Vec<T>, index: T) -> bool {
    match indices.binary_search(&index) {
        Ok(_) => false,
        Err(position) => {
            indices.insert(position, index);
            true
        }
    }
}

fn remove_index<T: Ord>(indices: &mut Vec<T>, index: T) -> bool {
    match indices.binary_search(&index) {
        Ok(position) => {
            indices.remove(position);
            true
        }
        Err(_) => false,
    }
}

fn toggle_index<T: Ord>(indices: &mut Vec<T>, index: T) -> bool {
    match indices.binary_search(&index) {
        Ok(position) => {
            indices.remove(position);
            false
        }
        Err(position) => {
            indices.insert(position, index);
            true
        }
    }
}

fn combine_indices<T: Ord + Copy>(
    left: &[T],
    right: &[T],
    left_only: bool,
    both: bool,
    right_only: bool,
) -> Vec<T> {
    let mut left = left.iter().copied().peekable();
    let mut right = right.iter().copied().peekable();
    let mut indices = Vec::new();
    while let (Some(&a), Some(&b)) = (left.peek(), right.peek()) {
        match a.cmp(&b) {
            std::cmp::Ordering::Less => {
                left.next();
                if left_only {
                    indices.push(a);
                }
            }
            std::cmp::Ordering::Equal => {
                left.next();
                right.next();
                if both {
                    indices.push(a);
                }
            }
            std::cmp::Ordering::Greater => {
                right.next();
                if right_only {
                    indices.push(b);
                }
            }
        }
    }
    if left_only {
        indices.extend(left);
    }
    if right_only {
        indices.extend(right);
    }
    indices
}
