use crate::diagnostics::{EditError, EditErrorKind, TopologyMismatch};
use crate::fixed_u32_id::FixedId;
use crate::topology::HierarchyIdKind;
use std::collections::BTreeSet;
use std::ops::Range;
use std::sync::Arc;

use crate::molecule::{Atom, Element};

use super::{
    AtomIndex, BondIndex, ChainIndex, MoleculeClass, ResidueClass, ResidueIndex, Topology,
};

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
/// Indices are interpreted in the bound layout and carry no provenance of
/// their own. Selections are static sets, not stored queries.
/// See [`BondSelection`] for independently selected bonds.
///
/// # Selection sources
///
/// | Source | Constructors |
/// | --- | --- |
/// | Picking | [`Self::from_atoms`] |
/// | Atom order, such as a host's indices or bit mask | [`Self::from_sorted_indices`], [`Self::from_mask`] |
/// | All/none | [`Self::all`], [`Self::empty`] |
/// | Molecules | [`Self::for_molecules`] |
/// | Chemistry or custom properties | [`Self::for_elements`], [`Self::for_molecule_classes`], [`Self::from_predicate`] |
/// | Hierarchy | [`Self::for_chains`], [`Self::for_chain_label`], [`Self::for_residues`], [`Self::for_residue_classes`] |
/// | Exact names in separate namespaces | [`Self::for_label_atom_names`], [`Self::for_author_atom_names`] |
/// | Substructure matches | `substructure::selection_of_matches` |
/// | Cartesian distance in one structure | [`crate::structure::measure::within`] |
///
/// Hierarchy constructors return atom sets, not independently selected hierarchy
/// nodes. Implicit hydrogens are not atoms and cannot be selected separately.
/// Predicates can inspect charge, bond environment, properties or perceived
/// chemistry through the topology, without growing a separate query language.
/// [`Self::filter`] restricts an existing set.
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
/// Use union/difference/symmetric difference for add/remove/toggle group actions,
/// and [`Self::complement`] to invert. Selection order is topology atom order,
/// not click or query order. Keep an active pick separately when order matters.
/// Membership search is logarithmic in selection size; single-member mutations
/// may shift a linear number of indices. Set algebra merges sorted sets linearly.
///
/// Structural edits publish a different layout: keep selections with their
/// source and carry them over through the edit's
/// [`EditMap`](super::EditMap) explicitly. Perception, property, and
/// geometry-only changes keep the layout, so selections remain usable.
/// [`Topology::subset`] and structure or set slicing consume atom selections
/// as induced subsets.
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
    /// An empty selection bound to this exact snapshot.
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

    /// Selects an atom; returns whether membership changed. Atoms outside the
    /// topology fail and leave the selection unchanged.
    pub fn insert(&mut self, atom: AtomIndex) -> Result<bool, EditError> {
        let atom = self.check(atom)?;
        Ok(insert_index(&mut self.indices, atom))
    }

    /// Deselects an atom; returns whether membership changed. Atoms outside
    /// the topology fail and leave the selection unchanged.
    pub fn remove(&mut self, atom: AtomIndex) -> Result<bool, EditError> {
        let atom = self.check(atom)?;
        Ok(remove_index(&mut self.indices, atom))
    }

    /// Toggles an atom and returns its new selected state. Atoms outside the
    /// topology fail and leave the selection unchanged.
    pub fn toggle(&mut self, atom: AtomIndex) -> Result<bool, EditError> {
        let atom = self.check(atom)?;
        Ok(toggle_index(&mut self.indices, atom))
    }

    /// Removes all members while retaining the topology binding.
    pub fn clear(&mut self) {
        self.indices.clear();
    }

    /// Selects all atoms for which the predicate returns true, in order. The
    /// predicate sees the topology, so it can read hierarchy and properties;
    /// capture a perception to read rings, aromaticity or hydrogens.
    pub fn from_predicate(
        topology: impl Into<Arc<Topology>>,
        mut predicate: impl FnMut(&Topology, AtomIndex, &Atom) -> bool,
    ) -> Self {
        let topology = topology.into();
        let indices = topology
            .atoms()
            .filter(|&(index, atom)| predicate(&topology, index, atom))
            .map(|(index, _)| index)
            .collect();
        Self { topology, indices }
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

    /// Keeps atoms present in exactly one selection. Useful for toggling a
    /// picked group; even empty operands must share one layout.
    pub fn symmetric_difference(&self, other: &Self) -> Result<Self, EditError> {
        self.combine(other, true, false, true)
    }

    /// Tests whether every selected atom is selected in `other`.
    /// Snapshot compatibility is checked even for empty selections.
    pub fn is_subset(&self, other: &Self) -> Result<bool, EditError> {
        self.ensure_compatible(&other.topology)?;
        Ok(self.indices.iter().all(|index| other.contains(*index)))
    }

    /// Tests whether the selections share no atoms, after checking snapshots.
    pub fn is_disjoint(&self, other: &Self) -> Result<bool, EditError> {
        self.ensure_compatible(&other.topology)?;
        Ok(self.indices.iter().all(|index| !other.contains(*index)))
    }

    /// Combines two selections from the exact same topology snapshot.
    pub fn union(&self, other: &Self) -> Result<Self, EditError> {
        self.combine(other, true, true, true)
    }

    /// Keeps atoms present in both selections, in topology order.
    pub fn intersection(&self, other: &Self) -> Result<Self, EditError> {
        self.combine(other, false, true, false)
    }

    /// Keeps atoms in this selection that are absent from `other`.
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

    /// Selects atoms with one of these exact label names. Atoms without one
    /// do not match. Compose with residue-class selections for biological
    /// roles.
    pub fn for_label_atom_names<'a>(
        topology: impl Into<Arc<Topology>>,
        names: impl IntoIterator<Item = &'a str>,
    ) -> Self {
        let names = names.into_iter().collect::<BTreeSet<_>>();
        Self::from_predicate(topology, |topology, atom, _| {
            topology
                .label_atom_name(atom)
                .is_some_and(|name| names.contains(name))
        })
    }

    /// Selects atoms with one of these exact author names; never falls back
    /// to label names. Atoms without one do not match.
    pub fn for_author_atom_names<'a>(
        topology: impl Into<Arc<Topology>>,
        names: impl IntoIterator<Item = &'a str>,
    ) -> Self {
        let names = names.into_iter().collect::<BTreeSet<_>>();
        Self::from_predicate(topology, |topology, atom, _| {
            topology
                .author_atom_name(atom)
                .is_some_and(|name| names.contains(name))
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
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom) when an atom is not in `topology`.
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
    /// [`EditErrorKind::UnsortedAtom`](crate::diagnostics::EditErrorKind::UnsortedAtom) at the first atom that is not
    /// greater than the one before it, and otherwise
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom) at the first atom that is not in the
    /// topology.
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
    /// Bit `i % 64` of word `i / 64` (least significant bit first) selects
    /// atom `i`. The mask has exactly
    /// `atom_count.div_ceil(64)` words, and the bits past the last atom in
    /// its final word are clear. [`Self::to_mask`] produces this layout.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::AtomMaskLength`](crate::diagnostics::EditErrorKind::AtomMaskLength) when the mask has a different
    /// number of words, or [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom) at the first
    /// set bit past the last atom.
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

    /// Selects every atom of the given molecules, numbered as
    /// [`Topology::molecules`] yields them.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingMolecule`](crate::diagnostics::EditErrorKind::MissingMolecule) when a molecule is not in
    /// `topology`.
    pub fn for_molecules(
        topology: impl Into<Arc<Topology>>,
        molecules: impl IntoIterator<Item = usize>,
    ) -> Result<Self, EditError> {
        let topology = topology.into();
        let mut selected = vec![false; topology.molecule_count()];
        for molecule in molecules {
            *selected
                .get_mut(molecule)
                .ok_or_else(|| EditError::molecule_not_in_topology(molecule))? = true;
        }
        let indices = topology
            .atom_indices()
            .filter(|&atom| {
                let molecule = topology
                    .molecule_of(atom)
                    .expect("topology atoms have molecules");
                selected[molecule.index()]
            })
            .collect();
        Ok(Self { topology, indices })
    }

    /// Selects all atoms in molecules having one of `classes`.
    pub fn for_molecule_classes(
        topology: impl Into<Arc<Topology>>,
        classes: impl IntoIterator<Item = MoleculeClass>,
    ) -> Self {
        let topology = topology.into();
        let classes = classes.into_iter().collect::<BTreeSet<_>>();
        let molecules = topology
            .molecules()
            .filter(|molecule| classes.contains(&molecule.class()))
            .map(|molecule| molecule.index())
            .collect::<Vec<_>>();
        Self::for_molecules(Arc::clone(&topology), molecules).expect("the topology's own molecules")
    }

    /// Selects every atom whose element is one of `elements`.
    pub fn for_elements(
        topology: impl Into<Arc<Topology>>,
        elements: impl IntoIterator<Item = Element>,
    ) -> Self {
        let elements = elements.into_iter().collect::<BTreeSet<_>>();
        Self::from_predicate(topology, |_, _, atom| elements.contains(&atom.element))
    }

    /// Selects the atoms placed in the given residues.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingResidue`](crate::diagnostics::EditErrorKind::MissingResidue) when a residue is not in `topology`.
    pub fn for_residues(
        topology: impl Into<Arc<Topology>>,
        residues: impl IntoIterator<Item = ResidueIndex>,
    ) -> Result<Self, EditError> {
        let topology = topology.into();
        let mut atoms = Vec::new();
        for residue in residues {
            let view = topology
                .residue(residue)
                .ok_or_else(|| EditError::residue_not_in_topology(residue))?;
            atoms.extend_from_slice(view.atoms());
        }
        Self::from_atoms(topology, atoms)
    }

    /// Selects all atoms in residues having one of `classes`.
    pub fn for_residue_classes(
        topology: impl Into<Arc<Topology>>,
        classes: impl IntoIterator<Item = ResidueClass>,
    ) -> Self {
        let topology = topology.into();
        let classes = classes.into_iter().collect::<BTreeSet<_>>();
        let residues = topology
            .residues()
            .filter(|residue| classes.contains(&residue.class()))
            .map(|residue| residue.index())
            .collect::<Vec<_>>();
        Self::for_residues(Arc::clone(&topology), residues).expect("the topology's own residues")
    }

    /// Selects the atoms placed in the residues of the given chains.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingChain`](crate::diagnostics::EditErrorKind::MissingChain) when a chain is not in `topology`.
    pub fn for_chains(
        topology: impl Into<Arc<Topology>>,
        chains: impl IntoIterator<Item = ChainIndex>,
    ) -> Result<Self, EditError> {
        let topology = topology.into();
        let mut atoms = Vec::new();
        for chain in chains {
            let view = topology
                .chain(chain)
                .ok_or_else(|| EditError::chain_not_in_topology(chain))?;
            for residue in view.residues() {
                atoms.extend_from_slice(residue.atoms());
            }
        }
        Self::from_atoms(topology, atoms)
    }

    /// Selects the atoms of every chain whose label identifier equals `label`.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NotFound`](crate::diagnostics::EditErrorKind::NotFound) when no chain has
    /// this label.
    pub fn for_chain_label(
        topology: impl Into<Arc<Topology>>,
        label: &str,
    ) -> Result<Self, EditError> {
        let topology = topology.into();
        let chains = topology
            .chains()
            .filter(|chain| chain.label_id() == label)
            .map(|chain| chain.index())
            .collect::<Vec<_>>();
        if chains.is_empty() {
            return Err(EditError::hierarchy_not_found(
                HierarchyIdKind::Chain,
                label,
            ));
        }
        Self::for_chains(topology, chains)
    }

    /// Checks that `topology` shares this selection's layout
    /// ([`Topology::shares_layout`]), so its indices address the same atoms.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::TopologyMismatch`](crate::diagnostics::EditErrorKind::TopologyMismatch) when the layouts differ.
    pub fn ensure_compatible(&self, topology: &Topology) -> Result<(), EditError> {
        if !self.topology.shares_layout(topology) {
            return Err(EditError::topology_mismatch(TopologyMismatch::Selection));
        }
        Ok(())
    }

    /// The topology snapshot this selection is bound to.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// Clones the handle to the exact snapshot, without copying topology data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// The selected atoms, sorted and unique.
    pub fn indices(&self) -> &[AtomIndex] {
        &self.indices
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

    /// A chain is not in the topology's hierarchy.
    pub(crate) fn chain_not_in_topology(chain: ChainIndex) -> Self {
        Self::new(
            EditErrorKind::MissingChain(chain),
            format!("Chain {} is not in the topology.", chain.index()),
        )
    }

    /// A residue is not in the topology's hierarchy.
    pub(crate) fn residue_not_in_topology(residue: ResidueIndex) -> Self {
        Self::new(
            EditErrorKind::MissingResidue(residue),
            format!("Residue {} is not in the topology.", residue.index()),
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
