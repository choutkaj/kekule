//! [`TopologyEditor`], the one draft that builds and changes topologies.
//!
//! The draft graph may be empty, disconnected, or hold deleted slots. Draft
//! indices are slots: atom `i` of a draft started from a topology is atom `i`
//! of that topology, added atoms take the next slots, and deleted slots are
//! never reused. A changed atom, bond, stereo element or hierarchy gives the
//! published topology a new layout, which earlier selections and perceptions do
//! not fit; property edits keep the layout. Graph edits prune the represented
//! stereo they invalidate and record it ([`TopologyEditor::pruned_stereo`]).
//! [`TopologyEditor::finish`] validates the draft, renumbers it densely, and
//! returns the [`EditMap`] from draft indices to published ones.
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::ops::Deref;

use crate::diagnostics::{Countable, EditError};
use crate::fixed_u32_id::checked_id;
use crate::molecule::valence_model;
use crate::{
    molecule::{Atom, AtomRadical, Bond, BondOrder, Element, ImplicitHydrogens},
    stereo::{
        AlleneStereo, DoubleBondStereo, StereoCarrier, StereoElement, StereoElementId,
        StereoElementKind,
    },
};
use std::num::{NonZeroU16, NonZeroU32};

use super::graph::{Graph, Removals};
use super::properties::{TopologyProperties, TopologyPropertiesMut};
use super::system::{explicit_hydrogen_count, LayoutId};
use super::{AtomIndex, BondIndex, ChainIndex, ResidueIndex, Topology};
use working::Working;

mod edit_map;
mod error;
pub(crate) mod fixed_counts;
mod hierarchy;
mod hydrogen_collapse;
pub(crate) mod placement;
#[doc(hidden)]
pub use placement::{DraftHydrogenError, FusionEndPlan, FusionPlan, StoredCenter};
mod pnictogens;
mod publication;
mod stereo;
mod stereo_recheck;
mod storage;
mod working;

pub use edit_map::{EditMap, Rewrite};
use fixed_counts::ValenceChanges;
pub(crate) use hierarchy::DraftHierarchy;
pub use pnictogens::RepeatedSeparation;
pub use publication::oxohalogen_oxo_bonds;
pub use stereo::validate_represented_stereo;
#[cfg(test)]
pub(crate) use stereo::validate_represented_stereo_in;
pub use stereo::PrunedStereo;
pub use stereo_recheck::StereoRecheck;

/// Transactional construction and editing of a [`Topology`].
///
/// [`Self::new`] starts an empty draft and [`Topology::edit`] one whose
/// draft is a topology. The draft may hold any state: it may be empty,
/// disconnected, or chemically incomplete. [`Self::finish`] validates it and
/// publishes a new topology with the [`EditMap`] from draft indices to
/// published ones, or returns the draft with the error.
///
/// | Task | Operations |
/// | --- | --- |
/// | Inspect | [`Self::atoms`], [`Self::bonds`], [`Self::neighbors`] and the other graph reads it shares with [`Topology`] |
/// | Change chemistry | [`Self::add_atom`], [`Self::add_bond`], [`Self::replace_atom`], [`Self::set_bond_order`], [`Self::remove_atoms`], [`Self::retain_atoms`] |
/// | Combine | [`Self::append`] |
/// | Edit hierarchy | [`Self::add_chain`], [`Self::add_residue`], [`Self::set_atom_residue`], [`Self::set_label_atom_name`], [`Self::set_author_atom_name`] |
/// | Annotate | [`Self::properties_mut`] (rows are draft indices) |
/// | Edit stereo | [`Self::add_stereo_element`], [`Self::replace_stereo_element`], [`Self::replace_stereo_group`] |
///
/// Fixed implicit-hydrogen counts follow the bond valence edits take from or
/// give to an atom: a deleted bond leaves hydrogens in its place and a new bond
/// takes the place of one. Publication fails while an atom owes a hydrogen it
/// does not have
/// ([`EditErrorKind::HydrogenDeficit`](crate::diagnostics::EditErrorKind::HydrogenDeficit)).
///
/// ```
/// use kekule::molecule::{Atom, BondOrder, Element};
/// use kekule::topology::TopologyEditor;
///
/// let mut editor = TopologyEditor::new();
/// let carbon = editor.add_atom(Atom::new(Element::C))?;
/// let oxygen = editor.add_atom(Atom::new(Element::O))?;
/// editor.add_bond(carbon, oxygen, BondOrder::Single)?;
/// let (topology, map) = editor.finish()?;
///
/// assert_eq!(topology.atom_count(), 2);
/// assert_eq!(topology.bond_count(), 1);
/// assert_eq!(map.atom(oxygen), Some(oxygen));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct TopologyEditor {
    /// The topology's graph, with the rows of added atoms, bonds, and stereo
    /// appended; removed rows stay until [`Self::finish`].
    pub(super) graph: Working,
    /// The rows edits removed from [`Self::graph`].
    pub(crate) removed: Removals,
    pub(super) hierarchy: DraftHierarchy,
    properties: TopologyProperties,
    /// The topology the draft started from, by layout and size.
    source: Option<Source>,
    /// Whether atoms, bonds, stereo, or hierarchy changed since the source.
    changed: bool,
    /// Whether graph edits settle fixed implicit-hydrogen counts.
    settles: bool,
    /// Hydrogens atoms owe for bond valence past their largest valence.
    hydrogen_deficits: BTreeMap<AtomIndex, usize>,
    /// Hydrogens that lowered bond valence settled onto atoms' fixed counts,
    /// which a later change of the atom settles again.
    hydrogen_credits: BTreeMap<AtomIndex, usize>,
    /// Stereo elements that structural edits removed, in removal order.
    pruned_stereo: Vec<StereoElementId>,
    /// The removed elements of [`Self::pruned_stereo`], in the same order.
    pruned_values: Vec<StereoElement>,
    /// The graph before the first chemistry edit since stored stereo was last
    /// checked, when it held stereo: what the check compares against.
    baseline: Option<Box<(Graph, Removals)>>,
}

/// The layout and size of the topology a draft started from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Source {
    pub(crate) layout: LayoutId,
    pub(crate) atoms: usize,
    pub(crate) bonds: usize,
    pub(crate) chains: usize,
    pub(crate) residues: usize,
}

impl Default for TopologyEditor {
    fn default() -> Self {
        Self {
            graph: Working::default(),
            removed: Removals::default(),
            hierarchy: DraftHierarchy::default(),
            properties: TopologyProperties::default(),
            source: None,
            changed: false,
            settles: true,
            hydrogen_deficits: BTreeMap::new(),
            hydrogen_credits: BTreeMap::new(),
            pruned_stereo: Vec::new(),
            pruned_values: Vec::new(),
            baseline: None,
        }
    }
}

impl TopologyEditor {
    /// An empty draft.
    pub fn new() -> Self {
        Self::default()
    }

    /// An empty draft whose graph edits leave fixed implicit-hydrogen counts
    /// as they are, for format readers and transforms that state every
    /// count themselves.
    pub(crate) fn unsettled() -> Self {
        Self {
            settles: false,
            ..Self::default()
        }
    }

    /// Whether graph edits settle fixed implicit-hydrogen counts. A new draft
    /// settles them; a transform that states every count itself turns
    /// settling off.
    #[doc(hidden)]
    pub fn set_settles(&mut self, settles: bool) {
        self.settles = settles;
        if !settles {
            self.hydrogen_deficits.clear();
            self.hydrogen_credits.clear();
        }
    }

    /// A draft whose state is `topology`.
    pub(crate) fn from_topology(topology: Topology) -> Self {
        let source = Source {
            layout: topology.layout,
            atoms: topology.atom_count(),
            bonds: topology.bond_count(),
            chains: topology.chain_count(),
            residues: topology.residue_count(),
        };
        Self {
            graph: Working::new(std::sync::Arc::unwrap_or_clone(topology.graph)),
            hierarchy: DraftHierarchy::from_hierarchy(std::sync::Arc::unwrap_or_clone(
                topology.hierarchy,
            )),
            properties: std::sync::Arc::unwrap_or_clone(topology.properties),
            source: Some(source),
            ..Self::default()
        }
    }

    /// The editor's graph as a whole, for kernels that read all of it, as
    /// format readers do on drafts that only grow. It holds removed rows
    /// until [`Self::finish`], so it is a faithful graph only while nothing is
    /// removed, which debug builds check; [`Self::stored_graph`] serves
    /// reads that follow bonds from a kept atom.
    #[cfg(test)]
    pub(crate) fn graph(&self) -> &Graph {
        debug_assert!(
            self.removed.is_empty(),
            "a whole-graph read of an editor that removed rows"
        );
        &self.graph
    }

    /// The draft's working chemistry as a topology, for the functions that read
    /// one, such as `kekule::perception::aromaticity::localize_aromatic_bonds`:
    /// its atoms, bonds and stereo as they stand, with an empty hierarchy and
    /// no property values. It is not checked as [`Self::finish`] checks a
    /// topology. Each call gives it a new layout, so a perception of an earlier
    /// state does not fit it.
    ///
    /// Atoms and bonds keep their draft indices. Stereo elements and groups
    /// keep theirs until the draft removes one; after that the topology is a
    /// copy, numbered densely in draft order as [`Self::finish`] numbers
    /// them. `None` once the draft has removed an atom or bond, whose rows
    /// stay until `finish`.
    ///
    /// ```
    /// use kekule::molecule::{Atom, BondOrder, Element};
    /// use kekule::topology::TopologyEditor;
    ///
    /// let mut editor = TopologyEditor::new();
    /// let carbon = editor.add_atom(Atom::new(Element::C))?;
    /// let oxygen = editor.add_atom(Atom::new(Element::O))?;
    /// editor.add_bond(carbon, oxygen, BondOrder::Double)?;
    /// let working = editor.as_topology().expect("nothing was removed");
    /// assert_eq!(working.bond_count(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn as_topology(&mut self) -> Option<&Topology> {
        self.graph.lend(&self.removed)
    }

    /// The editor's graph, removed rows included. A removed bond is out of
    /// the adjacency and a removed atom is isolated, so a read that starts at
    /// a kept atom and follows its bonds, or the references of kept stereo,
    /// sees only what the editor holds.
    pub(crate) fn stored_graph(&self) -> &Graph {
        &self.graph
    }

    /// Raw storage for interpreters that rewrite bond orders or atoms in
    /// bulk. Obtaining it records a chemistry change; writes skip stereo
    /// pruning, which publication's validation backs up, and hydrogen
    /// settlement.
    pub(crate) fn graph_mut(&mut self) -> &mut Graph {
        self.chemistry_changed();
        &mut self.graph
    }

    /// Draft annotations; rows are draft indices, and the rows of deleted
    /// entities fail reads.
    pub fn properties(&self) -> &TopologyProperties {
        &self.properties
    }

    /// Writes to draft annotations that keep every row count. Rows are draft
    /// indices; rows of deleted atoms, bonds, chains, and residues accept
    /// only missing values and are dropped at publication.
    pub fn properties_mut(&mut self) -> TopologyPropertiesMut<'_> {
        TopologyPropertiesMut::new(&mut self.properties)
    }

    /// Whole-table access for interpreters that assemble draft annotations.
    #[doc(hidden)]
    pub fn properties_storage_mut(&mut self) -> &mut TopologyProperties {
        &mut self.properties
    }

    /// See [`Topology::explicit_hydrogens`].
    pub fn explicit_hydrogens(&self, atom: AtomIndex) -> Option<usize> {
        self.atom(atom)?;
        explicit_hydrogen_count(&self.graph, atom)
    }

    /// Records a chemical edit.
    fn chemistry_changed(&mut self) {
        self.changed = true;
    }

    /// Records a stereo edit.
    fn stereo_changed(&mut self) {
        self.changed = true;
    }

    /// Records a hierarchy edit.
    fn hierarchy_changed(&mut self) {
        self.changed = true;
    }

    /// Whether the draft has no live atoms.
    pub fn is_empty(&self) -> bool {
        self.atom_count() == 0
    }

    /// Live connected components in atom order, including isolated atoms.
    pub fn connected_components(&self) -> Vec<Vec<AtomIndex>> {
        let mut components = self.graph.connected_components();
        // A removed atom is isolated, so it is a component of its own.
        components.retain(|component| self.atom(component[0]).is_some());
        components
    }

    /// Whether the draft holds exactly one connected component.
    pub fn is_connected(&self) -> bool {
        if self.removed.atoms.is_empty() {
            return self.graph.is_connected();
        }
        self.connected_components().len() == 1
    }

    /// Setters for one atom's represented chemistry. A setter call counts as a
    /// change even when it sets the value the atom has, and the finished
    /// topology then has a new layout; [`Self::replace_atom`] with an equal
    /// atom changes nothing.
    ///
    /// Returns `None` when `atom` names no live atom of this draft.
    pub fn atom_mut(&mut self, atom: AtomIndex) -> Option<AtomMut<'_>> {
        self.atom(atom)?;
        Some(AtomMut {
            editor: self,
            id: atom,
        })
    }

    #[doc(hidden)]
    pub fn require_atom_mut(&mut self, atom: AtomIndex) -> Result<AtomMut<'_>, EditError> {
        self.atom_mut(atom)
            .ok_or_else(|| EditError::missing_atom(atom))
    }

    /// Adds an unbonded atom in no residue and returns its draft index.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::Capacity`](crate::diagnostics::EditErrorKind::Capacity)
    /// when the draft already holds the maximum number of atom slots.
    pub fn add_atom(&mut self, atom: Atom) -> Result<AtomIndex, EditError> {
        self.add_atom_at_slot(atom, self.atom_rows())
    }

    /// Checks that `atoms` more atoms and `bonds` more bonds fit, so an edit
    /// that adds them can fail before it changes anything.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::Capacity`](crate::diagnostics::EditErrorKind::Capacity)
    /// when they do not.
    #[doc(hidden)]
    pub fn check_room(&self, atoms: usize, bonds: usize) -> Result<(), EditError> {
        if let Some(last) = atoms.checked_sub(1) {
            checked_id::<AtomIndex>(self.atom_rows() + last, Countable::Atom)
                .map_err(EditError::capacity)?;
        }
        if let Some(last) = bonds.checked_sub(1) {
            checked_id::<BondIndex>(self.bond_rows() + last, Countable::Bond)
                .map_err(EditError::capacity)?;
        }
        Ok(())
    }

    /// [`Self::add_atom`] into slot `slot`, which must be the next one; tests
    /// pass a larger slot to reach the capacity bound without allocating it.
    fn add_atom_at_slot(&mut self, atom: Atom, slot: usize) -> Result<AtomIndex, EditError> {
        checked_id::<AtomIndex>(slot, Countable::Atom).map_err(EditError::capacity)?;
        debug_assert_eq!(slot, self.atom_rows());
        let id = self.graph.push_atom(atom);
        self.properties
            .atoms_mut()
            .resize_missing(self.graph.atom_count());
        self.hierarchy.push_atom();
        self.chemistry_changed();
        Ok(id)
    }

    /// Deletes one atom with its incident bonds and its place in the
    /// hierarchy, returning the atom.
    ///
    /// A neighbor with a fixed implicit-hydrogen count gains a hydrogen for
    /// each unit of bond valence it loses, as an inferred count does on
    /// perception: a deleted substituent leaves a hydrogen in its place, and
    /// a deleted explicit hydrogen stays as an implicit one. A neighbor with
    /// declared radical electrons gains only the hydrogens its valence has
    /// room for, and an atom of several valences fills up only to the
    /// smallest that its remaining bonds reach, so a sulfoxide that loses its
    /// oxygen is a sulfide. A metal's count never changes. To remove a
    /// hydrogen for good, as for hydroxide from water, delete it and then set
    /// the atom's charge and count with [`Self::replace_atom`].
    ///
    /// At a neighbor it joins by a single bond, a stereo element that names
    /// it as a carrier names the implicit hydrogen it leaves instead, so
    /// `F[C@](C)(Cl)CC` without its methyl is `F[C@H](Cl)CC`. Every other
    /// element that references the atom, and those its deleted bonds
    /// invalidate, are removed; see [`Self::pruned_stereo`].
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom)
    /// when `atom` is deleted or foreign, and
    /// [`EditErrorKind::HydrogenCountOverflow`](crate::diagnostics::EditErrorKind::HydrogenCountOverflow)
    /// when a neighbor's count would pass 255; nothing changes then.
    pub fn remove_atom(&mut self, atom: AtomIndex) -> Result<Atom, EditError> {
        let mut deleted = self.remove_atoms([atom])?;
        Ok(deleted.pop().expect("one deleted atom").1)
    }

    /// Deletes several atoms, returning them in index order.
    ///
    /// Validates every index before deleting any atom; duplicates are
    /// ignored. Surviving neighbors' counts follow the valence the whole set
    /// takes from them, as [`Self::remove_atom`] describes.
    ///
    /// # Errors
    ///
    /// As [`Self::remove_atom`]; nothing is deleted then.
    pub fn remove_atoms(
        &mut self,
        atoms: impl IntoIterator<Item = AtomIndex>,
    ) -> Result<Vec<(AtomIndex, Atom)>, EditError> {
        let atoms = atoms.into_iter().collect::<BTreeSet<_>>();
        let mut changes = ValenceChanges::default();
        for &atom in &atoms {
            for (_, bond) in self.require_incident_bonds(atom)? {
                let other = bond.other_atom(atom).expect("the bond joins the atom");
                if !atoms.contains(&other) {
                    changes.change(other, Some(bond.order), None);
                }
            }
        }
        let counts = self.fixed_counts_after(&changes)?;
        let mut deleted = Vec::with_capacity(atoms.len());
        for atom in atoms {
            deleted.push((atom, self.take_atom(atom)?));
        }
        self.set_fixed_counts(counts)?;
        Ok(deleted)
    }

    /// [`Self::remove_atom`] without settling the neighbors' hydrogen counts.
    pub(crate) fn take_atom(&mut self, atom: AtomIndex) -> Result<Atom, EditError> {
        self.require_atom(atom)?;
        self.take_stereo_baseline();
        self.hand_places_to_implicit_hydrogens(atom);
        let incident = self.graph.adjacency[atom.index()].clone();
        for bond in incident {
            self.take_bond(bond)?;
        }
        let removed = self
            .remove_atom_row(atom)
            .ok_or_else(|| EditError::missing_atom(atom))?;
        self.properties.atoms_mut().remove_row(atom.index());
        self.hierarchy.remove_atom(atom);
        self.hydrogen_deficits.remove(&atom);
        self.hydrogen_credits.remove(&atom);
        self.prune_stereo_for_atom(atom);
        self.chemistry_changed();
        Ok(removed)
    }

    /// Deletes every live atom not in `atoms`, returning the deleted atoms
    /// in index order. Surviving counts settle as for
    /// [`Self::remove_atoms`].
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom)
    /// when a retained atom is deleted or foreign; nothing is deleted then.
    pub fn retain_atoms(
        &mut self,
        atoms: impl IntoIterator<Item = AtomIndex>,
    ) -> Result<Vec<(AtomIndex, Atom)>, EditError> {
        let retained = atoms.into_iter().collect::<BTreeSet<_>>();
        for &atom in &retained {
            self.require_atom(atom)?;
        }
        let removed = self
            .atom_indices()
            .filter(|atom| !retained.contains(atom))
            .collect::<Vec<_>>();
        self.remove_atoms(removed)
    }

    /// Adds a bond.
    ///
    /// An endpoint with a fixed implicit-hydrogen count gives up a hydrogen
    /// for each unit of bond valence it gains, after its declared radical
    /// electrons. Past its last hydrogen the gain fills open valence; past
    /// its largest allowed valence it is owed, and [`Self::finish`] fails
    /// while it is. At an endpoint whose stereo has a lone pair carrier, the
    /// new neighbor takes the lone pair's place, as an amine alkylated keeps
    /// its configuration; a single bond that takes an endpoint's only
    /// implicit hydrogen takes that hydrogen's place. Other stereo elements
    /// it invalidates are removed; see [`Self::pruned_stereo`].
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom),
    /// [`EditErrorKind::SelfBond`](crate::diagnostics::EditErrorKind::SelfBond),
    /// [`EditErrorKind::DuplicateBond`](crate::diagnostics::EditErrorKind::DuplicateBond),
    /// [`EditErrorKind::Capacity`](crate::diagnostics::EditErrorKind::Capacity),
    /// or
    /// [`EditErrorKind::HydrogenCountOverflow`](crate::diagnostics::EditErrorKind::HydrogenCountOverflow);
    /// nothing changes then.
    pub fn add_bond(
        &mut self,
        a: AtomIndex,
        b: AtomIndex,
        order: BondOrder,
    ) -> Result<BondIndex, EditError> {
        self.check_new_bond(a, b)?;
        let mut changes = ValenceChanges::default();
        changes.bond([a, b], None, Some(order));
        let counts = self.fixed_counts_after(&changes)?;
        let hydrogens = self.settles;
        let bond = self.add_bond_replacing(a, b, order, hydrogens)?;
        self.set_fixed_counts(counts)?;
        Ok(bond)
    }

    /// [`Self::add_bond`] where a single bond to an endpoint with exactly one
    /// implicit hydrogen takes that hydrogen's place in the endpoint's
    /// stereo, as an atom attached in a hydrogen's place does, rather than
    /// pruning it. It settles no counts.
    pub(crate) fn add_bond_replacing_implicit_hydrogens(
        &mut self,
        a: AtomIndex,
        b: AtomIndex,
        order: BondOrder,
    ) -> Result<BondIndex, EditError> {
        self.add_bond_replacing(a, b, order, true)
    }

    fn check_new_bond(&self, a: AtomIndex, b: AtomIndex) -> Result<(), EditError> {
        self.require_atom(a)?;
        self.require_atom(b)?;
        if a == b {
            return Err(EditError::self_bond(a));
        }
        if self.bond_between(a, b).is_some() {
            return Err(EditError::duplicate_bond(a, b));
        }
        checked_id::<BondIndex>(self.bond_rows(), Countable::Bond).map_err(EditError::capacity)?;
        Ok(())
    }

    /// Adds a bond whose new neighbor takes the place of an endpoint's lone
    /// pair carrier, or, with `hydrogens`, of the only implicit hydrogen of
    /// an endpoint a single bond joins when that is a carrier; then prunes
    /// the stereo it invalidates.
    fn add_bond_replacing(
        &mut self,
        a: AtomIndex,
        b: AtomIndex,
        order: BondOrder,
        hydrogens: bool,
    ) -> Result<BondIndex, EditError> {
        self.check_new_bond(a, b)?;
        let mut replacements = Vec::new();
        for (atom, other) in [(a, b), (b, a)] {
            let mut replaced = Vec::new();
            if hydrogens && order == BondOrder::Single && self.one_implicit_hydrogen(atom) {
                replaced = self.carrier_replacements(atom, StereoCarrier::ImplicitHydrogen, other);
            }
            if replaced.is_empty() {
                replaced = self.carrier_replacements(atom, StereoCarrier::ImplicitLonePair, other);
            }
            replacements.extend(replaced);
        }
        self.take_stereo_baseline();
        let bond = self.add_bond_unpruned(a, b, order)?;
        for (id, element) in replacements {
            self.set_stereo_element_unchecked(id, element);
        }
        self.prune_invalid_stereo_at([a, b], bond);
        Ok(bond)
    }

    /// Bonds `parent` to a new neighbor `atom` with a single bond that takes
    /// a place in the parent's stereo: that of `replaced`, an explicit
    /// hydrogen the caller deletes next, or else of an implicit hydrogen, or
    /// else of a lone pair. The stereo is written without validation, since
    /// the replaced hydrogen is still bonded; the check after the edits
    /// judges the result. It settles no counts.
    pub(crate) fn add_single_bond_in_place(
        &mut self,
        parent: AtomIndex,
        atom: AtomIndex,
        replaced: Option<AtomIndex>,
    ) -> Result<BondIndex, EditError> {
        self.require_atom(parent)?;
        self.require_atom(atom)?;
        let replacements = match replaced {
            Some(hydrogen) => {
                self.carrier_replacements(parent, StereoCarrier::Atom(hydrogen), atom)
            }
            None => {
                let replacements =
                    self.carrier_replacements(parent, StereoCarrier::ImplicitHydrogen, atom);
                if replacements.is_empty() {
                    self.carrier_replacements(parent, StereoCarrier::ImplicitLonePair, atom)
                } else {
                    replacements
                }
            }
        };
        self.take_stereo_baseline();
        let bond = self.add_bond_unpruned(parent, atom, BondOrder::Single)?;
        for (id, element) in replacements {
            self.set_stereo_element_unchecked(id, element);
        }
        Ok(bond)
    }

    /// Whether `atom` has exactly one implicit hydrogen.
    fn one_implicit_hydrogen(&self, atom: AtomIndex) -> bool {
        self.atom(atom).is_some_and(|value| {
            let implicit = match value.hydrogens {
                ImplicitHydrogens::Fixed(count) => count,
                ImplicitHydrogens::Inferred => {
                    valence_model::rdkit_inferred_hydrogen_count_in(&self.graph, atom, value)
                }
            };
            implicit == 1
        })
    }

    /// The stereo elements of `atom` with its `carrier`, an implicit hydrogen
    /// or lone pair, replaced by `other`.
    fn carrier_replacements(
        &self,
        atom: AtomIndex,
        carrier: StereoCarrier,
        other: AtomIndex,
    ) -> Vec<(StereoElementId, StereoElement)> {
        self.stereo_elements()
            .filter_map(|(id, element)| {
                let mut element = element.clone();
                let mut changed = false;
                let mut swap = |owner: AtomIndex, held: &mut StereoCarrier| {
                    if owner == atom && *held == carrier && !changed {
                        *held = StereoCarrier::Atom(other);
                        changed = true;
                    }
                };
                match &mut element.kind {
                    StereoElementKind::Tetrahedral(stereo) => {
                        let center = stereo.center;
                        stereo.carriers.iter_mut().for_each(|c| swap(center, c));
                    }
                    StereoElementKind::DoubleBond(DoubleBondStereo {
                        left,
                        right,
                        left_carrier,
                        right_carrier,
                        ..
                    })
                    | StereoElementKind::Allene(AlleneStereo {
                        left,
                        right,
                        left_carrier,
                        right_carrier,
                        ..
                    }) => {
                        swap(*left, left_carrier);
                        swap(*right, right_carrier);
                    }
                    StereoElementKind::Axis(_) => {}
                }
                changed.then_some((id, element))
            })
            .collect()
    }

    /// Adds a bond leaving existing stereo and hydrogen counts as they are,
    /// for transforms that rewrite the carriers of the new bond's endpoints
    /// themselves.
    #[doc(hidden)]
    pub fn add_bond_unpruned(
        &mut self,
        a: AtomIndex,
        b: AtomIndex,
        order: BondOrder,
    ) -> Result<BondIndex, EditError> {
        self.check_new_bond(a, b)?;
        let id = self.graph.push_bond(Bond::new(a, b, order));
        self.properties
            .bonds_mut()
            .resize_missing(self.graph.bond_count());
        self.chemistry_changed();
        Ok(id)
    }

    /// Deletes a bond, returning it. Endpoints with fixed counts gain the
    /// hydrogens its valence gave, as [`Self::remove_atom`] describes. Stereo
    /// elements it invalidates are removed, such as an assertion whose
    /// carrier it bonded to the focus; every other element is untouched.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingBond`](crate::diagnostics::EditErrorKind::MissingBond)
    /// when `bond` is deleted or foreign, and
    /// [`EditErrorKind::HydrogenCountOverflow`](crate::diagnostics::EditErrorKind::HydrogenCountOverflow);
    /// nothing changes then.
    pub fn remove_bond(&mut self, bond: BondIndex) -> Result<Bond, EditError> {
        let mut deleted = self.remove_bonds([bond])?;
        Ok(deleted.pop().expect("one deleted bond").1)
    }

    /// Deletes several bonds after validating every index, returning them in
    /// index order. Duplicates are ignored.
    ///
    /// # Errors
    ///
    /// As [`Self::remove_bond`]; nothing is deleted then.
    pub fn remove_bonds(
        &mut self,
        bonds: impl IntoIterator<Item = BondIndex>,
    ) -> Result<Vec<(BondIndex, Bond)>, EditError> {
        let bonds = bonds.into_iter().collect::<BTreeSet<_>>();
        let mut changes = ValenceChanges::default();
        for &id in &bonds {
            let bond = self.require_bond(id)?;
            changes.bond([bond.a(), bond.b()], Some(bond.order), None);
        }
        let counts = self.fixed_counts_after(&changes)?;
        let mut deleted = Vec::with_capacity(bonds.len());
        for id in bonds {
            deleted.push((id, self.take_bond(id)?));
        }
        self.set_fixed_counts(counts)?;
        Ok(deleted)
    }

    /// [`Self::remove_bond`] without settling hydrogen counts.
    pub(crate) fn take_bond(&mut self, bond: BondIndex) -> Result<Bond, EditError> {
        self.require_bond(bond)?;
        self.take_stereo_baseline();
        let removed = self
            .remove_bond_row(bond)
            .ok_or_else(|| EditError::missing_bond(bond))?;
        // A deleted bond may connect a focus to a carrier even when it is not
        // itself a stereo focus. Ring opening can leave both atoms alive and
        // connected through another path, so live IDs alone are insufficient.
        self.prune_invalid_stereo_at([removed.a, removed.b], bond);
        self.properties.bonds_mut().remove_row(bond.index());
        self.chemistry_changed();
        Ok(removed)
    }

    /// Replaces one atom's chemistry, keeping its index, hierarchy place,
    /// and properties, and returns the previous atom. A chemical change
    /// rechecks stored stereo, as an [`AtomMut`] edit does. An equal
    /// replacement leaves the draft unchanged.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom)
    /// when `id` is deleted or foreign.
    pub fn replace_atom(&mut self, id: AtomIndex, atom: Atom) -> Result<Atom, EditError> {
        if self.require_atom(id)? == &atom {
            return Ok(atom);
        }
        let mut guard = self.require_atom_mut(id)?;
        let mut previous = None;
        guard.change(|stored| previous = Some(std::mem::replace(stored, atom)));
        Ok(previous.expect("the change ran"))
    }

    /// Replaces a bond's endpoints and order, keeping its index and
    /// properties. Rewiring removes stereo assertions that reference the
    /// bond or the changed endpoints, whose chemical neighborhoods have
    /// changed; changing only the order is [`Self::set_bond_order`]. Fixed
    /// counts settle at every endpoint whose valence changes.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingBond`](crate::diagnostics::EditErrorKind::MissingBond),
    /// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom),
    /// [`EditErrorKind::SelfBond`](crate::diagnostics::EditErrorKind::SelfBond),
    /// [`EditErrorKind::DuplicateBond`](crate::diagnostics::EditErrorKind::DuplicateBond),
    /// or
    /// [`EditErrorKind::HydrogenCountOverflow`](crate::diagnostics::EditErrorKind::HydrogenCountOverflow),
    /// leaving the draft unchanged.
    pub fn replace_bond(&mut self, id: BondIndex, replacement: Bond) -> Result<Bond, EditError> {
        let previous = self.require_bond(id)?.clone();
        let (a, b) = replacement.endpoints();
        self.require_atom(a)?;
        self.require_atom(b)?;
        if a == b {
            return Err(EditError::self_bond(a));
        }
        if self
            .require_bond_between(a, b)?
            .is_some_and(|other| other != id)
        {
            return Err(EditError::duplicate_bond(a, b));
        }
        if previous == replacement {
            return Ok(previous);
        }
        if previous.connects(a, b) {
            self.set_bond_order(id, replacement.order)?;
            return Ok(previous);
        }
        let mut changes = ValenceChanges::default();
        changes.bond([previous.a(), previous.b()], Some(previous.order), None);
        changes.bond([a, b], None, Some(replacement.order));
        let counts = self.fixed_counts_after(&changes)?;
        self.take_stereo_baseline();
        self.graph.rewire_bond(id, replacement);
        let invalid = self
            .stereo_elements()
            .filter_map(|(element_id, element)| {
                (element.references_bond(id)
                    || [previous.a(), previous.b(), a, b]
                        .into_iter()
                        .any(|atom| element.references_atom(atom)))
                .then_some(element_id)
            })
            .collect::<Vec<_>>();
        for &element in &invalid {
            let removed = self.remove_stereo_element(element)?;
            self.pruned_values.push(removed);
        }
        self.pruned_stereo.extend(invalid);
        self.chemistry_changed();
        self.set_fixed_counts(counts)?;
        Ok(previous)
    }

    /// Changes a bond's represented order. Endpoints with fixed counts
    /// settle as for [`Self::add_bond`] and [`Self::remove_bond`]. A changed
    /// order removes stereo assertions focused on this bond, and cumulene
    /// and allene assertions whose chain it breaks or lengthens; other
    /// stored stereo is rechecked when the draft is checked
    /// ([`Self::stereo_recheck`]). Assigning the current order
    /// leaves the draft unchanged.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingBond`](crate::diagnostics::EditErrorKind::MissingBond)
    /// when `id` is deleted or foreign, and
    /// [`EditErrorKind::HydrogenCountOverflow`](crate::diagnostics::EditErrorKind::HydrogenCountOverflow);
    /// nothing changes then.
    pub fn set_bond_order(&mut self, id: BondIndex, order: BondOrder) -> Result<(), EditError> {
        let bond = self.require_bond(id)?.clone();
        if bond.order == order {
            return Ok(());
        }
        let mut changes = ValenceChanges::default();
        changes.bond([bond.a(), bond.b()], Some(bond.order), Some(order));
        let counts = self.fixed_counts_after(&changes)?;
        self.set_order_unsettled(id, order)?;
        self.set_fixed_counts(counts)
    }

    /// Stores bond `id`'s endpoints in the other order. Not part of the API:
    /// tests of the workspace crates check that readers and writers do not
    /// depend on which endpoint a bond stores first.
    ///
    /// # Panics
    ///
    /// When `id` names no live bond.
    #[cfg(any(test, feature = "test-support"))]
    #[doc(hidden)]
    pub fn reverse_bond_storage(&mut self, id: BondIndex) {
        let bond = self.graph.bond_mut(id).expect("reversed bond is live");
        std::mem::swap(&mut bond.a, &mut bond.b);
    }

    test_support_fn! {
        /// [`Self::set_bond_order`] without settling hydrogen counts. Not part of
        /// the API.
        fn set_order_unsettled(
            &mut self,
            id: BondIndex,
            order: BondOrder,
        ) -> Result<(), EditError> {
            let bond = self.require_bond(id)?;
            if bond.order == order {
                return Ok(());
            }
            self.take_stereo_baseline();
            self.chemistry_changed();
            self.graph.bond_mut(id).expect("checked bond").order = order;
            self.prune_stereo_for_bond(id);
            self.prune_invalid_cumulenes();
            Ok(())
        }
    }

    /// Rewires a bond to new endpoints, keeping its order; see
    /// [`Self::replace_bond`].
    ///
    /// # Errors
    ///
    /// As [`Self::replace_bond`].
    pub fn set_bond_endpoints(
        &mut self,
        id: BondIndex,
        a: AtomIndex,
        b: AtomIndex,
    ) -> Result<(), EditError> {
        let order = self.require_bond(id)?.order;
        self.replace_bond(id, Bond::new(a, b, order))?;
        Ok(())
    }

    /// Removes every atom, bond, stereo element, residue, and chain, and the
    /// owner properties. Removed source entities map to `None`, and atoms
    /// added afterwards take the next indices.
    pub fn clear(&mut self) {
        let atoms = self.atom_indices().collect::<Vec<_>>();
        for atom in atoms {
            self.take_atom(atom).expect("a live atom");
        }
        let chains = self.chain_indices().collect::<Vec<_>>();
        for chain in chains {
            self.remove_chain(chain).expect("a live chain");
        }
        self.properties.owner_mut().clear();
        self.hydrogen_deficits.clear();
        self.hydrogen_credits.clear();
    }

    /// Appends a copy of `source`: its atoms, bonds, stereo, hierarchy, and
    /// atom, bond, chain, and residue properties, after the draft's own.
    /// Returns the map from `source`'s indices to draft indices. The source's
    /// owner properties are not copied.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::Capacity`](crate::diagnostics::EditErrorKind::Capacity)
    /// when the draft cannot hold the copy, and
    /// [`EditErrorKind::AppendProperty`](crate::diagnostics::EditErrorKind::AppendProperty)
    /// when a property column of `source` has another type than the draft's
    /// column of that key; nothing changes then.
    pub fn append(&mut self, source: &Topology) -> Result<EditMap, EditError> {
        // Every failure is found before the draft changes, so the append
        // costs the copy alone, not a copy of the draft.
        self.check_room(source.atom_count(), source.bond_count())?;
        self.check_append_properties(&source.properties)?;
        let mut map = self
            .append_graph(&source.graph, &source.properties)
            .expect("a checked append of a published topology succeeds");
        let chains = self.hierarchy.append(&source.hierarchy, &map);
        map.set_hierarchy(chains);
        self.append_hierarchy_properties(source, &map)
            .expect("a checked append of a published topology succeeds");
        self.chemistry_changed();
        Ok(map)
    }

    /// Fails as copying `properties`' rows into the draft's columns would.
    fn check_append_properties(&self, properties: &TopologyProperties) -> Result<(), EditError> {
        use crate::properties::PropertyDomain;
        let own = &self.properties;
        own.atoms()
            .check_rows_of(properties.atoms())
            .map_err(EditError::append_property(PropertyDomain::Atoms))?;
        own.bonds()
            .check_rows_of(properties.bonds())
            .map_err(EditError::append_property(PropertyDomain::Bonds))?;
        own.chains()
            .check_rows_of(properties.chains())
            .map_err(EditError::append_property(PropertyDomain::Chains))?;
        own.residues()
            .check_rows_of(properties.residues())
            .map_err(EditError::append_property(PropertyDomain::Residues))
    }

    fn append_graph(
        &mut self,
        source: &Graph,
        properties: &TopologyProperties,
    ) -> Result<EditMap, EditError> {
        self.check_room(source.atom_count(), source.bond_count())?;
        let mut atoms = vec![None; source.atom_count()];
        let mut bonds = vec![None; source.bond_count()];
        for (id, atom) in source.atoms() {
            let added = self.graph.push_atom(atom.clone());
            self.hierarchy.push_atom();
            atoms[id.index()] = Some(added);
        }
        for (id, bond) in source.bonds() {
            let a = atoms[bond.a().index()].expect("a live bond joins live atoms");
            let b = atoms[bond.b().index()].expect("a live bond joins live atoms");
            bonds[id.index()] = Some(self.graph.push_bond(Bond::new(a, b, bond.order)));
        }
        self.properties
            .atoms_mut()
            .resize_missing(self.graph.atom_count());
        self.properties
            .bonds_mut()
            .resize_missing(self.graph.bond_count());
        let (live, rows): (Vec<_>, Vec<_>) = atoms
            .iter()
            .enumerate()
            .filter_map(|(source, draft)| draft.map(|draft| (source, draft.index())))
            .unzip();
        let selected =
            properties
                .atoms()
                .select_indices(&live)
                .map_err(EditError::append_property(
                    crate::properties::PropertyDomain::Atoms,
                ))?;
        self.properties
            .atoms_mut()
            .copy_rows_from(&selected, &rows)
            .map_err(EditError::append_property(
                crate::properties::PropertyDomain::Atoms,
            ))?;
        let (live, rows): (Vec<_>, Vec<_>) = bonds
            .iter()
            .enumerate()
            .filter_map(|(source, draft)| draft.map(|draft| (source, draft.index())))
            .unzip();
        let selected =
            properties
                .bonds()
                .select_indices(&live)
                .map_err(EditError::append_property(
                    crate::properties::PropertyDomain::Bonds,
                ))?;
        self.properties
            .bonds_mut()
            .copy_rows_from(&selected, &rows)
            .map_err(EditError::append_property(
                crate::properties::PropertyDomain::Bonds,
            ))?;
        let mut elements = BTreeMap::new();
        for (id, element) in source.stereo_elements() {
            let mut element = StereoElement::new(element.kind.clone());
            element.map_references(
                |atom| atoms[atom.index()].expect("stereo names live atoms"),
                |bond| bonds[bond.index()].expect("stereo names live bonds"),
            );
            elements.insert(id, self.add_stereo_element(element)?);
        }
        for (_, group) in source.stereo_groups() {
            let mut group = group.clone();
            for member in &mut group.members {
                *member = elements[member];
            }
            self.add_stereo_group(group)?;
        }
        Ok(EditMap::new(
            atoms,
            bonds,
            source.atom_count(),
            self.atom_rows(),
        ))
    }

    /// Copies the chain and residue properties of an appended `source`.
    fn append_hierarchy_properties(
        &mut self,
        source: &Topology,
        map: &EditMap,
    ) -> Result<(), EditError> {
        use crate::properties::PropertyDomain;
        self.properties
            .chains_mut()
            .resize_missing(self.hierarchy.chain_slot_count());
        self.properties
            .residues_mut()
            .resize_missing(self.hierarchy.residue_slot_count());
        let chains = (0..source.chain_count())
            .map(|chain| {
                map.chain(ChainIndex::from_index(chain))
                    .expect("appended chain")
            })
            .map(|chain| chain.index())
            .collect::<Vec<_>>();
        self.properties
            .chains_mut()
            .copy_rows_from(source.properties.chains(), &chains)
            .map_err(EditError::append_property(PropertyDomain::Chains))?;
        let residues = (0..source.residue_count())
            .map(|residue| {
                map.residue(ResidueIndex::from_index(residue))
                    .expect("appended residue")
                    .index()
            })
            .collect::<Vec<_>>();
        self.properties
            .residues_mut()
            .copy_rows_from(source.properties.residues(), &residues)
            .map_err(EditError::append_property(PropertyDomain::Residues))?;
        Ok(())
    }
}

use crate::fixed_u32_id::FixedId;

/// Setters for one live atom of a draft, from [`TopologyEditor::atom_mut`].
///
/// Read the atom through `Deref`. Each setter call applies the change and its
/// consequences at once: it marks the draft's chemistry changed, even when
/// the value is unchanged, and keeps fixed hydrogen counts consistent. Use
/// [`TopologyEditor::replace_atom`] to leave the draft untouched by an
/// identical replacement. A changed element, isotope, charge, radical, or
/// implicit-hydrogen count rechecks stored stereo at `finish`.
pub struct AtomMut<'a> {
    editor: &'a mut TopologyEditor,
    id: AtomIndex,
}

impl fmt::Debug for AtomMut<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("AtomMut")
            .field("id", &self.id)
            .field("atom", &**self)
            .finish_non_exhaustive()
    }
}

impl Deref for AtomMut<'_> {
    type Target = Atom;

    fn deref(&self) -> &Self::Target {
        self.editor
            .graph
            .atom(self.id)
            .expect("validated atom must remain live while borrowed")
    }
}

impl AtomMut<'_> {
    /// Applies `change` to the atom with the consequences every setter has.
    fn change(&mut self, change: impl FnOnce(&mut Atom)) {
        let before = (**self).clone();
        let took_baseline = self.editor.take_stereo_baseline();
        self.editor.chemistry_changed();
        change(
            self.editor
                .graph
                .atom_mut(self.id)
                .expect("validated atom must remain live while borrowed"),
        );
        if took_baseline && !self.editor.atom_chemistry_changed(self.id, &before) {
            self.editor.baseline = None;
        }
        if self.hydrogens == before.hydrogens {
            self.editor.resettle_credited_hydrogens(self.id);
        } else {
            // A new declaration replaces what settling gave.
            self.editor.hydrogen_credits.remove(&self.id);
        }
        self.editor.settle_replaced_deficit(self.id);
    }

    /// Changes the element.
    pub fn set_element(&mut self, element: Element) {
        self.change(|atom| atom.element = element);
    }

    /// Changes the mass number, or natural abundance for `None`.
    pub fn set_isotope(&mut self, isotope: Option<NonZeroU16>) {
        self.change(|atom| atom.isotope = isotope);
    }

    /// Changes the formal charge.
    pub fn set_formal_charge(&mut self, formal_charge: i8) {
        self.change(|atom| atom.formal_charge = formal_charge);
    }

    /// Changes the radical electrons, or removes them for `None`.
    pub fn set_radical(&mut self, radical: Option<AtomRadical>) {
        self.change(|atom| atom.radical = radical);
    }

    /// Changes the implicit-hydrogen declaration.
    pub fn set_hydrogens(&mut self, hydrogens: ImplicitHydrogens) {
        self.change(|atom| atom.hydrogens = hydrogens);
    }

    /// Changes the reaction atom map, or removes it for `None`.
    pub fn set_atom_map(&mut self, atom_map: Option<NonZeroU32>) {
        self.change(|atom| atom.atom_map = atom_map);
    }
}

#[cfg(test)]
mod tests;
