//! The one graph type: dense columns of atoms, bonds, adjacency, and
//! represented stereo, numbered `0..n` in every identifier space.
//!
//! A [`Topology`](super::Topology) owns one. A
//! [`TopologyEditor`](super::TopologyEditor) owns one too, as a transaction:
//! it appends atoms, bonds, and stereo, and records what an edit removes in
//! [`Removals`] beside the graph, which
//! [`TopologyEditor::finish`](super::TopologyEditor::finish) applies once
//! ([`Graph::compact`]). A removed bond leaves the adjacency at once, so a
//! removed atom is isolated, and no stereo element the editor keeps names a
//! removed atom or bond.
use crate::diagnostics::EditError;
use crate::fixed_u32_id::FixedId;
use std::fmt;

use super::{AtomIndex, BondIndex};
use crate::{
    molecule::{Atom, Bond},
    stereo::{StereoElement, StereoElementId, StereoGroup, StereoGroupId},
};

/// Authoritative represented chemistry: atoms, bonds, adjacency, and
/// represented stereochemistry, in dense columns. Counts are constant time
/// and iteration is exact-size, in ascending index order.
#[derive(Clone, Default)]
pub(crate) struct Graph {
    pub(crate) atoms: Vec<Atom>,
    pub(crate) bonds: Vec<Bond>,
    pub(crate) adjacency: Vec<Vec<BondIndex>>,
    pub(crate) stereo_elements: Vec<StereoElement>,
    pub(crate) stereo_groups: Vec<StereoGroup>,
}

impl fmt::Debug for Graph {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("Graph")
            .field("atoms", &self.atoms)
            .field("bonds", &self.bonds)
            .field("adjacency", &self.adjacency)
            .field("stereo_elements", &self.stereo_elements)
            .field("stereo_groups", &self.stereo_groups)
            .finish()
    }
}

impl PartialEq for Graph {
    fn eq(&self, other: &Self) -> bool {
        // Adjacency is an index over represented bonds. Rewiring can change its
        // traversal order without changing any asserted atom, bond, or stereo.
        self.atoms == other.atoms
            && self.bonds == other.bonds
            && self.stereo_elements == other.stereo_elements
            && self.stereo_groups == other.stereo_groups
    }
}

impl Graph {
    /// Number of atoms.
    pub(crate) fn atom_count(&self) -> usize {
        self.atoms.len()
    }

    /// Number of bonds.
    pub(crate) fn bond_count(&self) -> usize {
        self.bonds.len()
    }

    /// The sum of the asserted formal charges; it needs no perception.
    pub(crate) fn formal_charge(&self) -> i64 {
        self.atoms
            .iter()
            .map(|atom| i64::from(atom.formal_charge))
            .sum()
    }

    /// One atom, or `None` when `id` names no atom of this graph.
    pub(crate) fn atom(&self, id: AtomIndex) -> Option<&Atom> {
        self.atoms.get(id.index())
    }

    /// Atoms with their IDs.
    pub(crate) fn atoms(
        &self,
    ) -> impl ExactSizeIterator<Item = (AtomIndex, &Atom)> + DoubleEndedIterator + '_ {
        self.atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (AtomIndex::from_index(index), atom))
    }

    /// Atom IDs.
    pub(crate) fn atom_ids(
        &self,
    ) -> impl ExactSizeIterator<Item = AtomIndex> + DoubleEndedIterator + '_ {
        (0..self.atoms.len()).map(AtomIndex::from_index)
    }

    /// One bond, or `None` when `id` names no bond of this graph.
    pub(crate) fn bond(&self, id: BondIndex) -> Option<&Bond> {
        self.bonds.get(id.index())
    }

    /// Bonds with their IDs.
    pub(crate) fn bonds(
        &self,
    ) -> impl ExactSizeIterator<Item = (BondIndex, &Bond)> + DoubleEndedIterator + '_ {
        self.bonds
            .iter()
            .enumerate()
            .map(|(index, bond)| (BondIndex::from_index(index), bond))
    }

    /// Bond IDs.
    pub(crate) fn bond_ids(
        &self,
    ) -> impl ExactSizeIterator<Item = BondIndex> + DoubleEndedIterator + '_ {
        (0..self.bonds.len()).map(BondIndex::from_index)
    }

    /// Neighbours of one atom in adjacency order, or `None` when `id` names no
    /// atom of this graph.
    pub(crate) fn neighbors(
        &self,
        id: AtomIndex,
    ) -> Option<impl ExactSizeIterator<Item = AtomIndex> + '_> {
        Some(
            self.incident_bonds(id)?
                .map(move |(_, bond)| bond.other_atom(id)),
        )
    }

    /// Bonds incident to one atom in adjacency order, or `None` when `id`
    /// names no atom of this graph.
    pub(crate) fn incident_bonds(
        &self,
        id: AtomIndex,
    ) -> Option<impl ExactSizeIterator<Item = (BondIndex, &Bond)> + '_> {
        Some(self.adjacency.get(id.index())?.iter().map(|bond_id| {
            let bond = self
                .bond(*bond_id)
                .expect("adjacency references only stored bonds");
            (*bond_id, bond)
        }))
    }

    /// The bond joining two atoms, or `None` when they are not bonded or
    /// either names no atom of this graph.
    pub(crate) fn bond_between(&self, a: AtomIndex, b: AtomIndex) -> Option<BondIndex> {
        self.atom(b)?;
        self.incident_bonds(a)?
            .find(|(_, bond)| bond.connects(a, b))
            .map(|(id, _)| id)
    }

    /// One stereo element, or `None` when `id` names no element of this graph.
    pub(crate) fn stereo_element(&self, id: StereoElementId) -> Option<&StereoElement> {
        self.stereo_elements.get(id.index())
    }

    /// Represented stereo elements with their IDs.
    pub(crate) fn stereo_elements(
        &self,
    ) -> impl ExactSizeIterator<Item = (StereoElementId, &StereoElement)> + DoubleEndedIterator + '_
    {
        self.stereo_elements
            .iter()
            .enumerate()
            .map(|(index, element)| (StereoElementId::from_index(index), element))
    }

    /// Represented stereo element IDs.
    pub(crate) fn stereo_element_ids(
        &self,
    ) -> impl ExactSizeIterator<Item = StereoElementId> + DoubleEndedIterator + '_ {
        (0..self.stereo_elements.len()).map(StereoElementId::from_index)
    }

    /// One stereo group, or `None` when `id` names no group of this graph.
    pub(crate) fn stereo_group(&self, id: StereoGroupId) -> Option<&StereoGroup> {
        self.stereo_groups.get(id.index())
    }

    /// Enhanced stereo groups with their IDs.
    pub(crate) fn stereo_groups(
        &self,
    ) -> impl ExactSizeIterator<Item = (StereoGroupId, &StereoGroup)> + DoubleEndedIterator + '_
    {
        self.stereo_groups
            .iter()
            .enumerate()
            .map(|(index, group)| (StereoGroupId::from_index(index), group))
    }

    /// Connected components in ascending order of their smallest atom, each
    /// sorted; isolated atoms are components of their own.
    pub(crate) fn connected_components(&self) -> Vec<Vec<AtomIndex>> {
        let mut seen = vec![false; self.atom_count()];
        let mut components = Vec::new();
        for start in self.atom_ids() {
            if seen[start.index()] {
                continue;
            }
            seen[start.index()] = true;
            let mut stack = vec![start];
            let mut component = Vec::new();
            while let Some(atom) = stack.pop() {
                component.push(atom);
                let mut neighbors = self
                    .neighbors(atom)
                    .expect("component traversal visits stored atoms")
                    .filter(|neighbor| !seen[neighbor.index()])
                    .collect::<Vec<_>>();
                neighbors.sort_unstable_by(|left, right| right.cmp(left));
                for neighbor in neighbors {
                    if !seen[neighbor.index()] {
                        seen[neighbor.index()] = true;
                        stack.push(neighbor);
                    }
                }
            }
            component.sort_unstable();
            components.push(component);
        }
        components
    }

    /// Whether the atoms form exactly one connected component, as
    /// `connected_components().len() == 1` without listing them.
    pub(crate) fn is_connected(&self) -> bool {
        let Some(start) = self.atom_ids().next() else {
            return false;
        };
        let mut seen = vec![false; self.atom_count()];
        seen[start.index()] = true;
        let mut stack = vec![start];
        let mut reached = 1;
        while let Some(atom) = stack.pop() {
            for neighbor in self
                .neighbors(atom)
                .expect("component traversal visits stored atoms")
            {
                if !std::mem::replace(&mut seen[neighbor.index()], true) {
                    reached += 1;
                    stack.push(neighbor);
                }
            }
        }
        reached == self.atom_count()
    }

    /// [`Self::atom`] for code that reports a missing atom.
    pub(crate) fn require_atom(&self, id: AtomIndex) -> Result<&Atom, EditError> {
        self.atom(id).ok_or_else(|| EditError::missing_atom(id))
    }

    /// [`Self::bond`] for code that reports a missing bond.
    pub(crate) fn require_bond(&self, id: BondIndex) -> Result<&Bond, EditError> {
        self.bond(id).ok_or_else(|| EditError::missing_bond(id))
    }

    /// [`Self::neighbors`] for code that reports a missing atom.
    pub(crate) fn require_neighbors(
        &self,
        id: AtomIndex,
    ) -> Result<impl ExactSizeIterator<Item = AtomIndex> + '_, EditError> {
        self.neighbors(id)
            .ok_or_else(|| EditError::missing_atom(id))
    }

    /// [`Self::incident_bonds`] for code that reports a missing atom.
    pub(crate) fn require_incident_bonds(
        &self,
        id: AtomIndex,
    ) -> Result<impl ExactSizeIterator<Item = (BondIndex, &Bond)> + '_, EditError> {
        self.incident_bonds(id)
            .ok_or_else(|| EditError::missing_atom(id))
    }

    /// [`Self::bond_between`] for code that reports a missing atom.
    pub(crate) fn require_bond_between(
        &self,
        a: AtomIndex,
        b: AtomIndex,
    ) -> Result<Option<BondIndex>, EditError> {
        self.require_atom(a)?;
        self.require_atom(b)?;
        Ok(self.bond_between(a, b))
    }

    /// [`Self::stereo_element`] for code that reports a missing element.
    pub(crate) fn require_stereo_element(
        &self,
        id: StereoElementId,
    ) -> Result<&StereoElement, EditError> {
        self.stereo_element(id)
            .ok_or_else(|| EditError::missing_stereo_element(id))
    }
}

/// Storage primitives for [`TopologyEditor`](super::TopologyEditor), which
/// checks identifier capacity and keeps stereo and properties consistent
/// around them, and for crate-private copies of a topology that re-derive
/// their own perception and never escape the crate.
impl Graph {
    pub(crate) fn push_atom(&mut self, atom: Atom) -> AtomIndex {
        self.adjacency.push(Vec::new());
        self.atoms.push(atom);
        AtomIndex::from_index(self.atoms.len() - 1)
    }

    pub(crate) fn atom_mut(&mut self, id: AtomIndex) -> Option<&mut Atom> {
        self.atoms.get_mut(id.index())
    }

    /// Stores a bond between distinct, unbonded atoms.
    pub(crate) fn push_bond(&mut self, bond: Bond) -> BondIndex {
        let (a, b) = bond.endpoints();
        self.bonds.push(bond);
        let id = BondIndex::from_index(self.bonds.len() - 1);
        self.adjacency[a.index()].push(id);
        self.adjacency[b.index()].push(id);
        id
    }

    /// Takes a bond out of the adjacency, leaving its row for
    /// [`Self::compact`] to drop.
    pub(crate) fn detach_bond(&mut self, id: BondIndex) {
        let bond = &self.bonds[id.index()];
        for atom in [bond.a, bond.b] {
            self.adjacency[atom.index()].retain(|incident| *incident != id);
        }
    }

    /// Mutable bond state; changing endpoints here would break adjacency, so
    /// rewire through [`Self::rewire_bond`].
    pub(crate) fn bond_mut(&mut self, id: BondIndex) -> Option<&mut Bond> {
        self.bonds.get_mut(id.index())
    }

    /// Replaces a bond with one between distinct, unbonded atoms.
    pub(crate) fn rewire_bond(&mut self, id: BondIndex, replacement: Bond) {
        self.detach_bond(id);
        self.adjacency[replacement.a.index()].push(id);
        self.adjacency[replacement.b.index()].push(id);
        self.bonds[id.index()] = replacement;
    }

    pub(crate) fn push_stereo_element(&mut self, element: StereoElement) -> StereoElementId {
        self.stereo_elements.push(element);
        StereoElementId::from_index(self.stereo_elements.len() - 1)
    }

    pub(crate) fn stereo_element_mut(&mut self, id: StereoElementId) -> Option<&mut StereoElement> {
        self.stereo_elements.get_mut(id.index())
    }

    pub(crate) fn push_stereo_group(&mut self, group: StereoGroup) -> StereoGroupId {
        self.stereo_groups.push(group);
        StereoGroupId::from_index(self.stereo_groups.len() - 1)
    }

    pub(crate) fn stereo_group_mut(&mut self, id: StereoGroupId) -> Option<&mut StereoGroup> {
        self.stereo_groups.get_mut(id.index())
    }

    /// Removes every stereo element and group.
    pub(crate) fn clear_stereo(&mut self) {
        self.stereo_elements.clear();
        self.stereo_groups.clear();
    }

    /// Drops the removed atoms, bonds, stereo elements, and stereo groups and
    /// renumbers what remains densely, preserving relative order, so
    /// canonical stereo carrier order survives.
    pub(crate) fn compact(self, removed: &Removals) -> (Graph, Compaction) {
        let compaction = Compaction {
            atoms: removed
                .atoms
                .dense_indices(self.atoms.len(), AtomIndex::new),
            bonds: removed
                .bonds
                .dense_indices(self.bonds.len(), BondIndex::new),
            stereo_elements: removed
                .stereo_elements
                .dense_indices(self.stereo_elements.len(), StereoElementId::new),
            stereo_groups: removed
                .stereo_groups
                .dense_indices(self.stereo_groups.len(), StereoGroupId::new),
        };
        if removed.is_empty() {
            return (self, compaction);
        }
        let atom = |id: AtomIndex| compaction.atoms[id.index()].expect("kept atom reference");
        let bond = |id: BondIndex| compaction.bonds[id.index()].expect("kept bond reference");
        let adjacency = self
            .adjacency
            .into_iter()
            .enumerate()
            .filter(|(slot, _)| !removed.atoms.contains(*slot))
            .map(|(_, incident)| incident.into_iter().map(bond).collect())
            .collect();
        let graph = Graph {
            atoms: removed.atoms.retain(self.atoms),
            bonds: removed
                .bonds
                .retain(self.bonds)
                .into_iter()
                .map(|value| Bond::new(atom(value.a), atom(value.b), value.order))
                .collect(),
            adjacency,
            stereo_elements: removed
                .stereo_elements
                .retain(self.stereo_elements)
                .into_iter()
                .map(|mut element| {
                    element.map_references(atom, bond);
                    element.group = element.group.map(|id| {
                        compaction.stereo_groups[id.index()].expect("kept stereo group reference")
                    });
                    element
                })
                .collect(),
            stereo_groups: removed
                .stereo_groups
                .retain(self.stereo_groups)
                .into_iter()
                .map(|mut group| {
                    for member in &mut group.members {
                        *member = compaction.stereo_elements[member.index()]
                            .expect("kept stereo group member");
                    }
                    group
                })
                .collect(),
        };
        (graph, compaction)
    }
}

impl Graph {
    /// A copy of `self` without the rows of `removed`, as a
    /// [`Topology`](super::Topology) without hierarchy or properties and
    /// without the checks of `finish`, for crate algorithms that perceive an
    /// editor's graph. It must not escape the crate.
    pub(crate) fn to_topology(&self, removed: &Removals) -> (super::Topology, Compaction) {
        let (graph, compaction) = self.clone().compact(removed);
        let properties =
            super::TopologyProperties::with_rows(graph.atom_count(), graph.bond_count(), 0, 0);
        let hierarchy = super::Hierarchy::empty(graph.atom_count());
        (
            super::Topology::from_parts(graph, hierarchy, properties),
            compaction,
        )
    }
}

/// What an editor's edits removed from its graph, applied once by
/// [`Graph::compact`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct Removals {
    pub(crate) atoms: Marks,
    pub(crate) bonds: Marks,
    pub(crate) stereo_elements: Marks,
    pub(crate) stereo_groups: Marks,
}

impl Removals {
    /// Whether nothing is removed.
    pub(crate) fn is_empty(&self) -> bool {
        self.atoms.is_empty()
            && self.bonds.is_empty()
            && self.stereo_elements.is_empty()
            && self.stereo_groups.is_empty()
    }
}

/// The removed rows of one column. It grows on the first mark, so a column
/// nothing was removed from costs nothing.
#[derive(Debug, Clone, Default)]
pub(crate) struct Marks {
    marked: Vec<bool>,
    count: usize,
}

impl PartialEq for Marks {
    fn eq(&self, other: &Self) -> bool {
        self.count == other.count && self.indices().eq(other.indices())
    }
}

impl Eq for Marks {}

impl Marks {
    /// Whether row `index` is removed.
    pub(crate) fn contains(&self, index: usize) -> bool {
        self.marked.get(index).copied().unwrap_or(false)
    }

    /// Marks row `index` removed; returns whether it was kept before.
    pub(crate) fn insert(&mut self, index: usize) -> bool {
        if self.contains(index) {
            return false;
        }
        if self.marked.len() <= index {
            self.marked.resize(index + 1, false);
        }
        self.marked[index] = true;
        self.count += 1;
        true
    }

    /// How many rows are removed.
    pub(crate) fn count(&self) -> usize {
        self.count
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.count == 0
    }

    /// Unmarks every row.
    pub(crate) fn clear(&mut self) {
        self.marked.clear();
        self.count = 0;
    }

    /// The removed rows in ascending order.
    pub(crate) fn indices(&self) -> impl Iterator<Item = usize> + '_ {
        self.marked
            .iter()
            .enumerate()
            .filter_map(|(index, marked)| marked.then_some(index))
    }

    /// The dense index each of `len` rows receives; removed rows get `None`.
    fn dense_indices<Id>(&self, len: usize, id: impl Fn(u32) -> Id) -> Vec<Option<Id>> {
        let mut next = 0;
        (0..len)
            .map(|index| {
                (!self.contains(index)).then(|| {
                    next += 1;
                    id(next - 1)
                })
            })
            .collect()
    }

    /// The kept rows of `rows`, in order.
    fn retain<T>(&self, rows: Vec<T>) -> Vec<T> {
        if self.is_empty() {
            return rows;
        }
        rows.into_iter()
            .enumerate()
            .filter_map(|(index, row)| (!self.contains(index)).then_some(row))
            .collect()
    }
}

/// An exact-size iterator over the rows a filter keeps, for reads that skip
/// removed rows and know how many remain.
pub(crate) struct Kept<I> {
    rows: I,
    remaining: usize,
}

impl<I> Kept<I> {
    pub(crate) fn new(rows: I, remaining: usize) -> Self {
        Self { rows, remaining }
    }
}

impl<I: Iterator> Iterator for Kept<I> {
    type Item = I::Item;

    fn next(&mut self) -> Option<Self::Item> {
        let row = self.rows.next()?;
        self.remaining -= 1;
        Some(row)
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.remaining, Some(self.remaining))
    }
}

impl<I: DoubleEndedIterator> DoubleEndedIterator for Kept<I> {
    fn next_back(&mut self) -> Option<Self::Item> {
        let row = self.rows.next_back()?;
        self.remaining -= 1;
        Some(row)
    }
}

impl<I: Iterator> ExactSizeIterator for Kept<I> {}

/// The dense renumbering of one editor's graph at `finish`.
///
/// Each vector is indexed by a row of the editor's graph; removed rows map to
/// `None`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct Compaction {
    pub(crate) atoms: Vec<Option<AtomIndex>>,
    pub(crate) bonds: Vec<Option<BondIndex>>,
    pub(crate) stereo_elements: Vec<Option<StereoElementId>>,
    pub(crate) stereo_groups: Vec<Option<StereoGroupId>>,
}

impl Compaction {
    /// The rows that survive in each space, in published order.
    pub(crate) fn kept_atoms(&self) -> Vec<usize> {
        kept(&self.atoms)
    }

    pub(crate) fn kept_bonds(&self) -> Vec<usize> {
        kept(&self.bonds)
    }

    /// The new index of kept atom `atom`.
    pub(crate) fn atom(&self, atom: AtomIndex) -> AtomIndex {
        self.atoms[atom.index()].expect("a kept atom")
    }
}

fn kept<Id>(rows: &[Option<Id>]) -> Vec<usize> {
    rows.iter()
        .enumerate()
        .filter_map(|(row, id)| id.as_ref().map(|_| row))
        .collect()
}

#[cfg(test)]
mod tests;
