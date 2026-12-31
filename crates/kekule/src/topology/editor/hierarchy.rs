//! The hierarchy of a draft: chains, residues in chain order, and each
//! atom's residue and name, addressed by draft index.
use std::sync::Arc;

use super::{AtomIndex, ChainIndex, EditMap, ResidueIndex, TopologyEditor};
use crate::diagnostics::{Countable, EditError};
use crate::fixed_u32_id::{checked_id, FixedId};
use crate::topology::graph::Marks;
use crate::topology::hierarchy::{AtomNames, ChainLabels, Hierarchy, ResidueLabels, ResidueRecord};

/// Draft rows, with the ones the draft deleted marked.
#[derive(Debug, Clone)]
pub(crate) struct DraftRows<T> {
    rows: Vec<T>,
    removed: Marks,
}

impl<T> Default for DraftRows<T> {
    fn default() -> Self {
        Self::new(Vec::new())
    }
}

/// Drafts with the same live rows in the same places are equal, whatever
/// their deleted rows held.
impl<T: PartialEq> PartialEq for DraftRows<T> {
    fn eq(&self, other: &Self) -> bool {
        self.rows.len() == other.rows.len()
            && self.removed == other.removed
            && self.live().eq(other.live())
    }
}

impl<T> DraftRows<T> {
    fn new(rows: Vec<T>) -> Self {
        Self {
            rows,
            removed: Marks::default(),
        }
    }

    /// Rows, deleted ones included.
    fn len(&self) -> usize {
        self.rows.len()
    }

    fn push(&mut self, row: T) {
        self.rows.push(row);
    }

    fn get(&self, index: usize) -> Option<&T> {
        (!self.removed.contains(index))
            .then(|| self.rows.get(index))
            .flatten()
    }

    fn get_mut(&mut self, index: usize) -> Option<&mut T> {
        (!self.removed.contains(index))
            .then(|| self.rows.get_mut(index))
            .flatten()
    }

    /// Marks a live row deleted.
    fn remove(&mut self, index: usize) {
        self.removed.insert(index);
    }

    fn live(&self) -> impl Iterator<Item = (usize, &T)> + '_ {
        (self.rows.iter().enumerate()).filter(|(index, _)| !self.removed.contains(*index))
    }
}

/// The hierarchy of a draft.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct DraftHierarchy {
    pub(crate) chains: DraftRows<ChainLabels>,
    /// The residues of each chain slot, in chain order.
    chain_residues: Vec<Vec<ResidueIndex>>,
    /// Residues; a record's chain is a chain slot.
    pub(crate) residues: DraftRows<ResidueRecord>,
    /// The residue slot of each atom slot.
    atom_residues: Vec<Option<ResidueIndex>>,
    atom_names: Vec<AtomNames>,
}

/// A published hierarchy, the chain and residue slots it kept, and the map
/// from draft chain and residue slots to published indices.
pub(super) type PublishedHierarchy = (
    Hierarchy,
    Vec<usize>,
    Vec<usize>,
    (Vec<Option<ChainIndex>>, Vec<Option<ResidueIndex>>),
);

impl DraftHierarchy {
    pub(crate) fn from_hierarchy(hierarchy: Hierarchy) -> Self {
        let (chains, residues, atom_residues, atom_names) = hierarchy.into_columns();
        let mut chain_residues = vec![Vec::new(); chains.len()];
        for (index, residue) in residues.iter().enumerate() {
            chain_residues[residue.chain.index()].push(ResidueIndex::from_index(index));
        }
        Self {
            chains: DraftRows::new(chains),
            chain_residues,
            residues: DraftRows::new(residues),
            atom_residues,
            atom_names,
        }
    }

    pub(crate) fn chain_slot_count(&self) -> usize {
        self.chains.len()
    }

    pub(crate) fn residue_slot_count(&self) -> usize {
        self.residues.len()
    }

    pub(super) fn push_atom(&mut self) {
        self.atom_residues.push(None);
        self.atom_names.push(AtomNames::default());
    }

    pub(super) fn remove_atom(&mut self, atom: AtomIndex) {
        self.atom_residues[atom.index()] = None;
        self.atom_names[atom.index()] = AtomNames::default();
    }

    /// Appends `source`'s chains and residues, whose atoms `map` places,
    /// and returns the chain and residue maps.
    pub(super) fn append(
        &mut self,
        source: &Hierarchy,
        map: &EditMap,
    ) -> (Vec<Option<ChainIndex>>, Vec<Option<ResidueIndex>>) {
        let chain_offset = self.chains.len();
        let residue_offset = self.residues.len();
        let chains = (0..source.chain_count())
            .map(|chain| Some(ChainIndex::from_index(chain_offset + chain)))
            .collect::<Vec<_>>();
        let residues = (0..source.residue_count())
            .map(|residue| Some(ResidueIndex::from_index(residue_offset + residue)))
            .collect::<Vec<_>>();
        for chain in 0..source.chain_count() {
            let labels = source
                .chain(ChainIndex::from_index(chain))
                .expect("a chain of the source")
                .clone();
            self.chains.push(labels);
            self.chain_residues.push(
                source
                    .chain_residues(ChainIndex::from_index(chain))
                    .map(|residue| ResidueIndex::from_index(residue_offset + residue))
                    .collect(),
            );
        }
        for residue in 0..source.residue_count() {
            let record = source
                .residue(ResidueIndex::from_index(residue))
                .expect("a residue of the source");
            self.residues.push(ResidueRecord {
                chain: ChainIndex::from_index(chain_offset + record.chain.index()),
                labels: record.labels.clone(),
            });
        }
        for (old, new) in map.atoms().iter().enumerate() {
            let Some(new) = new else { continue };
            let old = AtomIndex::from_index(old);
            self.atom_residues[new.index()] = source
                .atom_residue(old)
                .map(|residue| ResidueIndex::from_index(residue_offset + residue.index()));
            self.atom_names[new.index()] = source.atom_names(old).cloned().unwrap_or_default();
        }
        (chains, residues)
    }

    /// The published hierarchy of the live atom slots `atoms`, with the chain
    /// and residue maps: chains in slot order, then the residues of each
    /// chain in chain order. Residues without atoms, and then chains without
    /// residues, are removed.
    pub(super) fn publish(&self, atoms: &[usize]) -> PublishedHierarchy {
        let mut chain_map = vec![None; self.chains.len()];
        let mut residue_map = vec![None; self.residues.len()];
        let mut chains = Vec::new();
        let mut chain_slots = Vec::new();
        let mut residues = Vec::new();
        let mut residue_slots = Vec::new();
        let mut occupied = vec![false; self.residues.len()];
        for &atom in atoms {
            if let Some(residue) = self.atom_residues[atom] {
                occupied[residue.index()] = true;
            }
        }
        for (slot, labels) in self.chains.live() {
            let kept = self.chain_residues[slot]
                .iter()
                .filter(|residue| {
                    occupied[residue.index()] && self.residues.get(residue.index()).is_some()
                })
                .collect::<Vec<_>>();
            if kept.is_empty() {
                continue;
            }
            let chain = ChainIndex::from_index(chains.len());
            chain_map[slot] = Some(chain);
            chains.push(labels.clone());
            chain_slots.push(slot);
            for &residue in kept {
                let record = self
                    .residues
                    .get(residue.index())
                    .expect("kept residues are live");
                residue_map[residue.index()] = Some(ResidueIndex::from_index(residues.len()));
                residues.push(ResidueRecord {
                    chain,
                    labels: record.labels.clone(),
                });
                residue_slots.push(residue.index());
            }
        }
        let atom_residues = atoms
            .iter()
            .map(|&atom| self.atom_residues[atom].and_then(|residue| residue_map[residue.index()]))
            .collect();
        let atom_names = atoms
            .iter()
            .map(|&atom| self.atom_names[atom].clone())
            .collect();
        (
            Hierarchy::new(chains, residues, atom_residues, atom_names),
            chain_slots,
            residue_slots,
            (chain_map, residue_map),
        )
    }

    fn require_chain(&self, chain: ChainIndex) -> Result<&ChainLabels, EditError> {
        self.chains
            .get(chain.index())
            .ok_or_else(|| EditError::missing_chain(chain))
    }

    fn require_residue(&self, residue: ResidueIndex) -> Result<&ResidueRecord, EditError> {
        self.residues
            .get(residue.index())
            .ok_or_else(|| EditError::missing_residue(residue))
    }

    fn residue_mut(&mut self, residue: ResidueIndex) -> Result<&mut ResidueRecord, EditError> {
        self.residues
            .get_mut(residue.index())
            .ok_or_else(|| EditError::missing_residue(residue))
    }
}

impl TopologyEditor {
    /// Live chains in draft order.
    pub fn chain_indices(&self) -> impl Iterator<Item = ChainIndex> + '_ {
        self.hierarchy
            .chains
            .live()
            .map(|(slot, _)| ChainIndex::from_index(slot))
    }

    /// Live residues in draft order.
    pub fn residue_indices(&self) -> impl Iterator<Item = ResidueIndex> + '_ {
        self.hierarchy
            .residues
            .live()
            .map(|(slot, _)| ResidueIndex::from_index(slot))
    }

    /// The label identifier of a chain, or `None` when it is deleted or
    /// does not exist.
    pub fn chain_label_id(&self, chain: ChainIndex) -> Option<&str> {
        Some(&self.hierarchy.chains.get(chain.index())?.label_id)
    }

    /// The author identifier of a chain, or `None` when it has none, is
    /// deleted, or does not exist.
    pub fn chain_author_id(&self, chain: ChainIndex) -> Option<&str> {
        self.hierarchy
            .chains
            .get(chain.index())?
            .author_id
            .as_deref()
    }

    /// The live residues of a chain in chain order, or `None` when the chain
    /// is deleted or does not exist.
    pub fn chain_residues(&self, chain: ChainIndex) -> Option<Vec<ResidueIndex>> {
        self.hierarchy.chains.get(chain.index())?;
        Some(
            self.hierarchy.chain_residues[chain.index()]
                .iter()
                .copied()
                .filter(|residue| self.hierarchy.residues.get(residue.index()).is_some())
                .collect(),
        )
    }

    /// The chain of a residue, or `None` when it is deleted or does not
    /// exist.
    pub fn residue_chain(&self, residue: ResidueIndex) -> Option<ChainIndex> {
        Some(self.hierarchy.residues.get(residue.index())?.chain)
    }

    /// The name of a residue, or `None` when it is deleted or does not
    /// exist.
    pub fn residue_name(&self, residue: ResidueIndex) -> Option<&str> {
        Some(&self.hierarchy.residues.get(residue.index())?.labels.name)
    }

    /// The label component identifier of a residue, when its source states
    /// one; `None` also when the residue is deleted or does not exist.
    pub fn residue_label_comp_id(&self, residue: ResidueIndex) -> Option<&str> {
        self.hierarchy
            .residues
            .get(residue.index())?
            .labels
            .label_comp_id
            .as_deref()
    }

    /// The live atoms of a residue in atom order.
    pub fn residue_atoms(&self, residue: ResidueIndex) -> Vec<AtomIndex> {
        self.hierarchy
            .atom_residues
            .iter()
            .enumerate()
            .filter(|&(atom, &held)| {
                held == Some(residue) && self.atom(AtomIndex::from_index(atom)).is_some()
            })
            .map(|(atom, _)| AtomIndex::from_index(atom))
            .collect()
    }

    /// The residue of an atom, or `None` when it has none, is deleted, or
    /// does not exist.
    pub fn atom_residue(&self, atom: AtomIndex) -> Option<ResidueIndex> {
        self.hierarchy
            .atom_residues
            .get(atom.index())
            .copied()
            .flatten()
    }

    /// An atom's label name, or `None` when it has none or does not exist.
    pub fn label_atom_name(&self, atom: AtomIndex) -> Option<&str> {
        self.hierarchy
            .atom_names
            .get(atom.index())?
            .label
            .as_deref()
    }

    /// An atom's author name, or `None` when it has none or does not exist.
    pub fn author_atom_name(&self, atom: AtomIndex) -> Option<&str> {
        self.hierarchy
            .atom_names
            .get(atom.index())?
            .author
            .as_deref()
    }

    /// Adds an empty chain with a label identifier and an optional author
    /// identifier.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::Capacity`](crate::diagnostics::EditErrorKind::Capacity) when no chain index is left.
    pub fn add_chain(
        &mut self,
        label: impl Into<String>,
        author: Option<String>,
    ) -> Result<ChainIndex, EditError> {
        let chain = checked_id::<ChainIndex>(self.hierarchy.chains.len(), Countable::Chain)
            .map_err(EditError::capacity)?;
        self.hierarchy.chains.push(ChainLabels {
            label_id: Arc::from(label.into()),
            author_id: author.map(Arc::from),
        });
        self.hierarchy.chain_residues.push(Vec::new());
        self.properties
            .chains_mut()
            .resize_missing(self.hierarchy.chains.len());
        self.hierarchy_changed();
        Ok(chain)
    }

    /// Appends a residue to `chain`. `name` is also its label component
    /// identifier. [`Self::add_residue_before`] and
    /// [`Self::add_residue_after`] put one between others.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingChain`](crate::diagnostics::EditErrorKind::MissingChain) when `chain` is deleted or does
    /// not exist, and [`EditErrorKind::Capacity`](crate::diagnostics::EditErrorKind::Capacity) when no
    /// residue index is left.
    pub fn add_residue(
        &mut self,
        chain: ChainIndex,
        name: impl Into<String>,
        label_seq: Option<i32>,
        author_seq: Option<String>,
        insertion: Option<String>,
    ) -> Result<ResidueIndex, EditError> {
        let labels = ResidueLabels::new(name.into(), label_seq, author_seq, insertion);
        self.insert_residue(chain, None, labels)
    }

    /// Adds a residue to the chain of `next`, just before it. Otherwise as
    /// [`Self::add_residue`].
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingResidue`](crate::diagnostics::EditErrorKind::MissingResidue) when `next` is deleted or does
    /// not exist.
    pub fn add_residue_before(
        &mut self,
        next: ResidueIndex,
        name: impl Into<String>,
        label_seq: Option<i32>,
        author_seq: Option<String>,
        insertion: Option<String>,
    ) -> Result<ResidueIndex, EditError> {
        let chain = self.hierarchy.require_residue(next)?.chain;
        let labels = ResidueLabels::new(name.into(), label_seq, author_seq, insertion);
        self.insert_residue(chain, Some((next, 0)), labels)
    }

    /// Adds a residue to the chain of `previous`, just after it. Otherwise
    /// as [`Self::add_residue`].
    ///
    /// The published chain lists the residue there, so a writer puts a cap
    /// or a rebuilt residue where the chain has it. A cap is no monomer of
    /// the sequence: give it an author number but no `label_seq`.
    ///
    /// ```
    /// use kekule::smiles;
    ///
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// let mut editor = smiles::read("CCC", &Default::default())?.topology.into_editor();
    /// let chain = editor.add_chain("A", None)?;
    /// let first = editor.add_residue(chain, "ALA", Some(1), None, None)?;
    /// let last = editor.add_residue(chain, "GLY", Some(4), None, None)?;
    /// let cap = editor.add_residue_after(first, "NME", None, None, None)?;
    /// for (atom, residue) in editor.atom_ids().collect::<Vec<_>>().into_iter().zip([first, cap, last]) {
    ///     editor.set_atom_residue(atom, Some(residue))?;
    /// }
    ///
    /// let (topology, _) = editor.finish()?;
    /// let names = topology.residues().map(|residue| residue.name().to_owned());
    /// assert_eq!(names.collect::<Vec<_>>(), ["ALA", "NME", "GLY"]);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingResidue`](crate::diagnostics::EditErrorKind::MissingResidue) when `previous` is deleted or
    /// does not exist.
    pub fn add_residue_after(
        &mut self,
        previous: ResidueIndex,
        name: impl Into<String>,
        label_seq: Option<i32>,
        author_seq: Option<String>,
        insertion: Option<String>,
    ) -> Result<ResidueIndex, EditError> {
        let chain = self.hierarchy.require_residue(previous)?.chain;
        let labels = ResidueLabels::new(name.into(), label_seq, author_seq, insertion);
        self.insert_residue(chain, Some((previous, 1)), labels)
    }

    /// Adds a residue with `labels` to `chain`, at its end or `offset`
    /// places after an anchor residue of it.
    #[doc(hidden)]
    pub fn insert_residue(
        &mut self,
        chain: ChainIndex,
        anchor: Option<(ResidueIndex, usize)>,
        labels: ResidueLabels,
    ) -> Result<ResidueIndex, EditError> {
        self.hierarchy.require_chain(chain)?;
        let residue = checked_id::<ResidueIndex>(self.hierarchy.residues.len(), Countable::Residue)
            .map_err(EditError::capacity)?;
        self.hierarchy
            .residues
            .push(ResidueRecord { chain, labels });
        let order = &mut self.hierarchy.chain_residues[chain.index()];
        match anchor {
            Some((anchor, offset)) => {
                let position = order
                    .iter()
                    .position(|&held| held == anchor)
                    .expect("a chain lists its residues");
                order.insert(position + offset, residue);
            }
            None => order.push(residue),
        }
        self.properties
            .residues_mut()
            .resize_missing(self.hierarchy.residues.len());
        self.hierarchy_changed();
        Ok(residue)
    }

    /// Places `atom` in `residue`, or in no residue for `None`.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom) or
    /// [`EditErrorKind::MissingResidue`](crate::diagnostics::EditErrorKind::MissingResidue) for a deleted or missing index.
    pub fn set_atom_residue(
        &mut self,
        atom: AtomIndex,
        residue: Option<ResidueIndex>,
    ) -> Result<(), EditError> {
        self.require_atom(atom)?;
        if let Some(residue) = residue {
            self.hierarchy.require_residue(residue)?;
        }
        if self.hierarchy.atom_residues[atom.index()] != residue {
            self.hierarchy.atom_residues[atom.index()] = residue;
            self.hierarchy_changed();
        }
        Ok(())
    }

    /// Replaces an atom's label name (mmCIF `label_atom_id`); `None` clears
    /// it.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom) when `atom` is deleted or does not
    /// exist.
    pub fn set_label_atom_name(
        &mut self,
        atom: AtomIndex,
        name: Option<&str>,
    ) -> Result<(), EditError> {
        self.require_atom(atom)?;
        if self.hierarchy.atom_names[atom.index()].label.as_deref() != name {
            self.hierarchy.atom_names[atom.index()].label = name.map(Arc::from);
            self.hierarchy_changed();
        }
        Ok(())
    }

    /// Replaces an atom's author name (mmCIF `auth_atom_id`); `None` clears
    /// it.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom) when `atom` is deleted or does not
    /// exist.
    pub fn set_author_atom_name(
        &mut self,
        atom: AtomIndex,
        name: Option<&str>,
    ) -> Result<(), EditError> {
        self.require_atom(atom)?;
        if self.hierarchy.atom_names[atom.index()].author.as_deref() != name {
            self.hierarchy.atom_names[atom.index()].author = name.map(Arc::from);
            self.hierarchy_changed();
        }
        Ok(())
    }

    /// Replaces a chain's label and author identifiers.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingChain`](crate::diagnostics::EditErrorKind::MissingChain) when `chain` is deleted or does
    /// not exist.
    pub fn set_chain_identifiers(
        &mut self,
        chain: ChainIndex,
        label: impl Into<String>,
        author: Option<String>,
    ) -> Result<(), EditError> {
        self.hierarchy.require_chain(chain)?;
        *self
            .hierarchy
            .chains
            .get_mut(chain.index())
            .expect("a live chain") = ChainLabels {
            label_id: Arc::from(label.into()),
            author_id: author.map(Arc::from),
        };
        self.hierarchy_changed();
        Ok(())
    }

    /// Replaces a residue's label and author component identifiers.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingResidue`](crate::diagnostics::EditErrorKind::MissingResidue) when `residue` is deleted or
    /// does not exist.
    pub fn set_residue_component_ids(
        &mut self,
        residue: ResidueIndex,
        label: Option<String>,
        author: Option<String>,
    ) -> Result<(), EditError> {
        let record = self.hierarchy.residue_mut(residue)?;
        record.labels = record.labels.with_component_ids(label, author);
        self.hierarchy_changed();
        Ok(())
    }

    /// Renames a residue. The name is also its label and author component
    /// identifier where it states one.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingResidue`](crate::diagnostics::EditErrorKind::MissingResidue) when `residue` is deleted or
    /// does not exist.
    pub fn set_residue_name(
        &mut self,
        residue: ResidueIndex,
        name: impl Into<String>,
    ) -> Result<(), EditError> {
        let record = self.hierarchy.residue_mut(residue)?;
        record.labels = record.labels.renamed(name.into());
        self.hierarchy_changed();
        Ok(())
    }

    /// Deletes a residue. Its atoms stay, in no residue.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingResidue`](crate::diagnostics::EditErrorKind::MissingResidue) when `residue` is deleted or
    /// does not exist.
    pub fn delete_residue(&mut self, residue: ResidueIndex) -> Result<(), EditError> {
        self.hierarchy.require_residue(residue)?;
        self.hierarchy.residues.remove(residue.index());
        for held in &mut self.hierarchy.atom_residues {
            if *held == Some(residue) {
                *held = None;
            }
        }
        self.properties.residues_mut().remove_row(residue.index());
        self.hierarchy_changed();
        Ok(())
    }

    /// Deletes a chain with its residues. Their atoms stay, in no residue.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingChain`](crate::diagnostics::EditErrorKind::MissingChain) when `chain` is deleted or does
    /// not exist.
    pub fn delete_chain(&mut self, chain: ChainIndex) -> Result<(), EditError> {
        self.hierarchy.require_chain(chain)?;
        for residue in self.hierarchy.chain_residues[chain.index()].clone() {
            if self.hierarchy.residues.get(residue.index()).is_some() {
                self.delete_residue(residue)?;
            }
        }
        self.hierarchy.chains.remove(chain.index());
        self.properties.chains_mut().remove_row(chain.index());
        self.hierarchy_changed();
        Ok(())
    }
}
