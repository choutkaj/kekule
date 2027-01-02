//! Represented stereo: the one validator that explicit stereo edits,
//! publication, and [`TopologyEditor::validate`] share, canonical carrier
//! storage, and the pruning that graph edits apply.
use crate::stereo::AxisOrientation;
use crate::stereo::AxisStereo;
use crate::stereo::DoubleBondOrientation;
use crate::stereo::StereoGroup;
use crate::stereo::StereoGroupId;
use crate::stereo::StereoViolation;
use crate::stereo::TetrahedralOrientation;
use crate::topology::editor::AlleneStereo;
use crate::topology::editor::DoubleBondStereo;
use crate::topology::editor::StereoCarrier;
use crate::topology::editor::StereoElement;
use crate::topology::editor::StereoElementId;
use crate::topology::editor::StereoElementKind;
use std::collections::{BTreeMap, BTreeSet};

use crate::diagnostics::{Countable, EditError, EditErrorKind};
use crate::fixed_u32_id::checked_id;

use super::super::graph::{Graph, Removals};
use super::{AtomIndex, BondIndex, TopologyEditor};
use crate::molecule::valence_model;
use crate::molecule::Atom;
use crate::molecule::BondOrder;
use crate::molecule::ImplicitHydrogens;

/// A represented stereo element an edit removed because it no longer
/// describes valid stereo, named by the draft indices of what it was about.
/// Indices of atoms and bonds the edit deleted name nothing live.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PrunedStereo {
    /// The stereo of a tetrahedral center.
    Tetrahedral {
        /// The center.
        center: AtomIndex,
    },
    /// The stereo of a double bond or an odd cumulene.
    DoubleBond {
        /// The bond's endpoints, or the cumulene's ends.
        atoms: [AtomIndex; 2],
    },
    /// The stereo of an allene or another even cumulene.
    Allene {
        /// The middle atom of the cumulated chain.
        center: AtomIndex,
        /// The chain's ends.
        ends: [AtomIndex; 2],
    },
    /// The stereo of an axis.
    Axis {
        /// The axis bond.
        bond: BondIndex,
    },
}

impl PrunedStereo {
    pub(super) fn of(element: &StereoElement) -> Self {
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => Self::Tetrahedral {
                center: stereo.center,
            },
            StereoElementKind::DoubleBond(stereo) => Self::DoubleBond {
                atoms: [stereo.left, stereo.right],
            },
            StereoElementKind::Axis(stereo) => Self::Axis { bond: stereo.axis },
            StereoElementKind::Allene(stereo) => Self::Allene {
                center: stereo.center,
                ends: [stereo.left, stereo.right],
            },
        }
    }
}

impl TopologyEditor {
    /// The stereo elements edits removed since the draft started or
    /// [`Self::take_pruned_stereo`] last cleared the record, in removal
    /// order: those that adding, deleting, or rewiring bonds, changing an
    /// order, or deleting atoms left invalid. A carrier that can follow an
    /// edit does, and its element is not listed: a deleted substituent hands
    /// its place to the implicit hydrogen its single bond leaves, a single
    /// bond that takes an atom's only implicit hydrogen takes its place too,
    /// and a bond to an atom whose stereo has a lone pair takes the lone
    /// pair's place.
    ///
    /// The stereo that chemistry edits left uncarriable is checked once the
    /// edits are complete, by [`Self::take_pruned_stereo`] and at publication
    /// ([`Self::complete_stereo_recheck`]), so steps between two checks
    /// through such a state, such as an S=O bond made single before the
    /// charges of a sulfonium, keep it. Stereo the edits made
    /// non-stereogenic is chemistry, which
    /// `kekule::stereo::cleanup::prune_ineligible_stereo` removes before the
    /// draft is finished.
    pub fn pruned_stereo(&self) -> Vec<PrunedStereo> {
        self.pruned_values.iter().map(PrunedStereo::of).collect()
    }

    /// Completes a pending stereo recheck
    /// ([`Self::complete_stereo_recheck`]), then returns
    /// [`Self::pruned_stereo`] and clears the record, so a caller can report
    /// one edit at a time.
    pub fn take_pruned_stereo(&mut self) -> Vec<PrunedStereo> {
        if self.has_pending_stereo_recheck() {
            self.complete_structural_recheck();
        }
        let pruned = self.pruned_stereo();
        self.take_pruned_record();
        pruned
    }

    /// Clears the record of pruned stereo without a check.
    pub(crate) fn take_pruned_record(&mut self) -> Vec<StereoElementId> {
        self.pruned_values.clear();
        std::mem::take(&mut self.pruned_stereo)
    }

    /// The draft graph before the first chemistry edit since stored stereo
    /// was last checked, when it held stereo.
    pub(crate) fn stereo_baseline(&self) -> Option<&(Graph, Removals)> {
        self.baseline.as_deref()
    }

    /// Records that stored stereo was checked.
    pub(crate) fn clear_stereo_baseline(&mut self) {
        self.baseline = None;
    }

    /// Adds a represented stereo element after validating it against the draft
    /// graph, and returns its draft ID. The element is stored in canonical
    /// carrier order.
    ///
    /// # Errors
    ///
    /// - [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom)
    ///   or
    ///   [`EditErrorKind::MissingBond`](crate::diagnostics::EditErrorKind::MissingBond)
    ///   when the element names a missing focus or carrier.
    /// - [`EditErrorKind::InvalidStereo`](crate::diagnostics::EditErrorKind::InvalidStereo)
    ///   when the element already names a group (use
    ///   [`Self::add_stereo_group`]), its carriers are duplicated, non-adjacent
    ///   or incomplete, its focus bond has the wrong order, or another element
    ///   already describes the same focus.
    /// - [`EditErrorKind::Capacity`](crate::diagnostics::EditErrorKind::Capacity)
    ///   when no stereo element ID is left.
    pub fn add_stereo_element(
        &mut self,
        mut element: StereoElement,
    ) -> Result<StereoElementId, EditError> {
        let pending = self.next_stereo_element_id();
        if element.group.is_some() {
            return Err(EditError::invalid_stereo(
                StereoViolation::GroupMembershipOutsideGroupEdit { element: pending },
            ));
        }
        self.require_kept_references(&element)?;
        self.graph.validate_stereo_element(pending, &element)?;
        self.validate_unique_stereo_focus(pending, &element, None)?;
        self.graph.canonicalize_stereo_element(&mut element);
        checked_id::<StereoElementId>(self.graph.stereo_elements.len(), Countable::StereoElement)
            .map_err(EditError::capacity)?;
        let id = self.graph.push_stereo_element(element);
        self.changed = true;
        Ok(id)
    }

    /// Adds a stereo element copied, with its atoms and bonds, from a
    /// topology or draft, without validating it: a copy keeps the stereo its
    /// source holds, even stereo a recheck is about to prune. The caller
    /// remaps it onto atoms and bonds of this draft.
    pub(crate) fn copy_stereo_element(
        &mut self,
        mut element: StereoElement,
    ) -> Result<StereoElementId, EditError> {
        debug_assert!(
            element.group.is_none(),
            "a copied element joins its group later"
        );
        self.graph.canonicalize_stereo_element(&mut element);
        checked_id::<StereoElementId>(self.graph.stereo_elements.len(), Countable::StereoElement)
            .map_err(EditError::capacity)?;
        let id = self.graph.push_stereo_element(element);
        self.changed = true;
        Ok(id)
    }

    /// Replaces a stereo element under the same validation as
    /// [`Self::add_stereo_element`] and returns the previous element. Group
    /// membership cannot change here: the replacement must name the same
    /// group as the current element.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingStereoElement`](crate::diagnostics::EditErrorKind::MissingStereoElement)
    /// when `id` names no element; otherwise as [`Self::add_stereo_element`],
    /// including
    /// [`EditErrorKind::InvalidStereo`](crate::diagnostics::EditErrorKind::InvalidStereo)
    /// for a changed group.
    pub fn replace_stereo_element(
        &mut self,
        id: StereoElementId,
        mut replacement: StereoElement,
    ) -> Result<StereoElement, EditError> {
        let current = self.require_stereo_element(id)?;
        if replacement.group != current.group {
            return Err(EditError::invalid_stereo(
                StereoViolation::GroupMembershipOutsideGroupEdit { element: id },
            ));
        }
        self.require_kept_references(&replacement)?;
        self.graph.validate_stereo_element(id, &replacement)?;
        self.validate_unique_stereo_focus(id, &replacement, Some(id))?;
        self.graph.canonicalize_stereo_element(&mut replacement);
        let previous = std::mem::replace(
            self.graph
                .stereo_element_mut(id)
                .expect("validated stereo element should remain live"),
            replacement,
        );
        self.changed = true;
        Ok(previous)
    }

    test_support_fn! {
        /// Stores `element` in place of element `id` without validation or
        /// canonicalization, for hydrogen transforms that rename a carrier while
        /// its graph atom is about to change; publication validates the result.
        /// Not part of the API: tests of the workspace crates inject malformed
        /// stereo with it.
        fn set_stereo_element_unchecked(&mut self, id: StereoElementId, element: StereoElement) {
            *self
                .graph
                .stereo_element_mut(id)
                .expect("live stereo element") = element;
        }
    }

    /// Stores `element` as a new stereo element without validation or
    /// canonicalization. Not part of the API: tests of the workspace crates
    /// inject what checked editing rejects, and publication validates it.
    #[cfg(any(test, feature = "test-support"))]
    #[doc(hidden)]
    pub fn push_stereo_element_unchecked(&mut self, element: StereoElement) -> StereoElementId {
        self.chemistry_changed();
        self.graph.push_stereo_element(element)
    }

    /// Removes a stereo element, drops it from its group, and returns it with
    /// no group. The removal is not listed in [`Self::pruned_stereo`].
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingStereoElement`](crate::diagnostics::EditErrorKind::MissingStereoElement)
    /// when `id` names no element.
    pub fn remove_stereo_element(
        &mut self,
        id: StereoElementId,
    ) -> Result<StereoElement, EditError> {
        let mut element = self
            .remove_stereo_element_row(id)
            .ok_or_else(|| EditError::missing_stereo_element(id))?;
        self.changed = true;
        element.group = None;
        Ok(element)
    }

    /// Adds an enhanced stereo group, assigns its members to it, and returns
    /// its draft ID.
    ///
    /// # Errors
    ///
    /// - [`EditErrorKind::InvalidStereo`](crate::diagnostics::EditErrorKind::InvalidStereo)
    ///   when the group is empty, lists a member twice, or a member already
    ///   belongs to a group.
    /// - [`EditErrorKind::MissingStereoElement`](crate::diagnostics::EditErrorKind::MissingStereoElement)
    ///   when a member names no element.
    /// - [`EditErrorKind::Capacity`](crate::diagnostics::EditErrorKind::Capacity)
    ///   when no stereo group ID is left.
    pub fn add_stereo_group(&mut self, group: StereoGroup) -> Result<StereoGroupId, EditError> {
        let pending = self.next_stereo_group_id();
        validate_group_members(pending, &group)?;
        for &member in &group.members {
            if let Some(group) = self.require_stereo_element(member)?.group {
                return Err(EditError::invalid_stereo(
                    StereoViolation::StereoElementAlreadyGrouped {
                        element: member,
                        group,
                    },
                ));
            }
        }
        checked_id::<StereoGroupId>(self.graph.stereo_groups.len(), Countable::StereoGroup)
            .map_err(EditError::capacity)?;
        let members = group.members.clone();
        let id = self.graph.push_stereo_group(group);
        for member in members {
            self.graph
                .stereo_element_mut(member)
                .expect("validated stereo group member should remain live")
                .group = Some(id);
        }
        self.changed = true;
        Ok(id)
    }

    /// Removes an enhanced stereo group and returns it. Its member elements
    /// remain, ungrouped.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::MissingStereoGroup`](crate::diagnostics::EditErrorKind::MissingStereoGroup)
    /// when `id` names no group.
    pub fn remove_stereo_group(&mut self, id: StereoGroupId) -> Result<StereoGroup, EditError> {
        let group = self
            .remove_stereo_group_row(id)
            .ok_or_else(|| EditError::missing_stereo_group(id))?;
        for &member in &group.members {
            if let Some(element) = self.graph.stereo_element_mut(member)
                && element.group == Some(id)
            {
                element.group = None;
            }
        }
        self.changed = true;
        Ok(group)
    }

    /// Replaces a relation group without changing its ID. A failure leaves the
    /// draft unchanged.
    ///
    /// # Errors
    ///
    /// An [`EditError`] when `id` or a member names nothing in the draft, and
    /// one of kind
    /// [`EditErrorKind::InvalidStereo`](crate::diagnostics::EditErrorKind::InvalidStereo)
    /// when the members are invalid or one is already in another group.
    pub fn replace_stereo_group(
        &mut self,
        id: StereoGroupId,
        replacement: StereoGroup,
    ) -> Result<StereoGroup, EditError> {
        let previous = self.require_stereo_group(id)?.clone();
        validate_group_members(id, &replacement)?;
        for &member in &replacement.members {
            if let Some(group) = self
                .require_stereo_element(member)?
                .group
                .filter(|&group| group != id)
            {
                return Err(EditError::invalid_stereo(
                    StereoViolation::StereoElementAlreadyGrouped {
                        element: member,
                        group,
                    },
                ));
            }
        }
        if previous == replacement {
            return Ok(previous);
        }
        for member in &previous.members {
            self.graph
                .stereo_element_mut(*member)
                .expect("validated group member")
                .group = None;
        }
        for member in &replacement.members {
            self.graph
                .stereo_element_mut(*member)
                .expect("validated replacement member")
                .group = Some(id);
        }
        *self
            .graph
            .stereo_group_mut(id)
            .expect("validated stereo group") = replacement;
        self.changed = true;
        Ok(previous)
    }

    /// The four carriers of a tetrahedral assertion read from a source, or the
    /// error inserting an element with this many carriers reports.
    #[doc(hidden)]
    pub fn tetrahedral_carriers(
        &self,
        center: AtomIndex,
        carriers: Vec<StereoCarrier>,
    ) -> Result<[StereoCarrier; 4], EditError> {
        let carrier_count = carriers.len();
        carriers.try_into().map_err(|_| {
            EditError::invalid_stereo(StereoViolation::InvalidTetrahedralCarrierCount {
                element: self.next_stereo_element_id(),
                center,
                carrier_count,
            })
        })
    }

    /// Restores canonical carrier order on every stored element, as
    /// publication does after graph edits changed the references, and returns
    /// whether any element changed.
    pub(crate) fn canonicalize_stored_stereo_elements(&mut self) -> bool {
        let replacements = self
            .stereo_elements()
            .filter_map(|(id, element)| {
                let mut canonical = element.clone();
                self.graph.canonicalize_stereo_element(&mut canonical);
                (&canonical != element).then_some((id, canonical))
            })
            .collect::<Vec<_>>();
        if replacements.is_empty() {
            return false;
        }
        for (id, element) in replacements {
            *self.graph.stereo_element_mut(id).expect("live element") = element;
        }
        true
    }

    /// Removes the stereo elements that a bond between `atoms` (added, or
    /// deleted as `bond`) leaves invalid, recording them as pruned.
    ///
    /// Validity depends only on the neighbors of focus atoms, on
    /// carrier-focus adjacency and on the cumulated chain between a
    /// cumulene's or allene's ends, so the edit can invalidate only elements
    /// whose focus atoms, axis endpoints, focus bond, or carriers include its
    /// endpoints, and cumulenes and allenes, whose interior atoms they do not
    /// reference. Every other element is untouched, valid or not.
    pub(super) fn prune_invalid_stereo_at(&mut self, atoms: [AtomIndex; 2], bond: BondIndex) {
        let graph = &self.graph;
        let involves = |element: &StereoElement| {
            element.references_bond(bond)
                || atoms.iter().any(|&atom| element.references_atom(atom))
                || spans_chain(graph, element)
                || matches!(&element.kind, StereoElementKind::Axis(axis)
                if graph.bond(axis.axis).is_some_and(|axis| {
                    atoms.iter().any(|&atom| axis.a() == atom || axis.b() == atom)
                }))
        };
        let removed = self
            .stereo_elements()
            .filter_map(|(id, element)| {
                (involves(element)
                    && (self.require_kept_references(element).is_err()
                        || graph.validate_stereo_element_refs(id, element).is_err()))
                .then_some(id)
            })
            .collect::<Vec<_>>();
        self.remove_pruned_stereo(removed);
    }

    /// Removes and records the cumulene and allene elements whose chain no
    /// longer runs between their ends, as after a chain bond's order
    /// changed.
    pub(super) fn prune_invalid_cumulenes(&mut self) {
        let graph = &self.graph;
        let removed = self
            .stereo_elements()
            .filter_map(|(id, element)| {
                (spans_chain(graph, element)
                    && (self.require_kept_references(element).is_err()
                        || graph.validate_stereo_element_refs(id, element).is_err()))
                .then_some(id)
            })
            .collect::<Vec<_>>();
        self.remove_pruned_stereo(removed);
    }

    /// Removes and records the stereo elements that reference `atom`.
    pub(super) fn prune_stereo_for_atom(&mut self, atom: AtomIndex) {
        let removed = self
            .stereo_elements()
            .filter_map(|(id, element)| element.references_atom(atom).then_some(id))
            .collect();
        self.remove_pruned_stereo(removed);
    }

    /// Removes and records the stereo elements focused on `bond`.
    pub(crate) fn prune_stereo_for_bond(&mut self, bond: BondIndex) {
        let removed = self
            .stereo_elements()
            .filter_map(|(id, element)| element.references_bond(bond).then_some(id))
            .collect();
        self.remove_pruned_stereo(removed);
    }

    /// Before `atom` is deleted: at each neighbor it joins by a single bond,
    /// the stereo that names it as a carrier, and names no implicit hydrogen
    /// there yet, names the implicit hydrogen that takes its place instead,
    /// as a substituent deleted from a center leaves a hydrogen in its
    /// place. The check after the edits removes the element when the
    /// neighbor holds no such hydrogen then, or when the hydrogen makes it
    /// degenerate; a second carrier deleted at the same neighbor prunes it.
    pub(super) fn hand_places_to_implicit_hydrogens(&mut self, atom: AtomIndex) {
        let graph = &self.graph;
        let single = |neighbor: AtomIndex| {
            graph
                .bond_between(atom, neighbor)
                .and_then(|bond| graph.bond(bond))
                .is_some_and(|bond| bond.order == BondOrder::Single)
        };
        let deleted = StereoCarrier::Atom(atom);
        let replacements = self
            .stereo_elements()
            .filter_map(|(id, element)| {
                let mut element = element.clone();
                let mut changed = false;
                match &mut element.kind {
                    StereoElementKind::Tetrahedral(stereo) => {
                        if single(stereo.center)
                            && !stereo.carriers.contains(&StereoCarrier::ImplicitHydrogen)
                        {
                            for carrier in &mut stereo.carriers {
                                if *carrier == deleted {
                                    *carrier = StereoCarrier::ImplicitHydrogen;
                                    changed = true;
                                }
                            }
                        }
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
                        for (end, carrier) in [(*left, left_carrier), (*right, right_carrier)] {
                            if *carrier == deleted && single(end) {
                                *carrier = StereoCarrier::ImplicitHydrogen;
                                changed = true;
                            }
                        }
                    }
                    StereoElementKind::Axis(_) => {}
                }
                changed.then_some((id, element))
            })
            .collect::<Vec<_>>();
        for (id, element) in replacements {
            self.set_stereo_element_unchecked(id, element);
        }
    }

    /// Keeps the draft as it is before a chemistry edit, as the baseline the
    /// next stereo check compares against, unless a baseline is kept already
    /// or the draft holds no stereo. Returns whether it took one.
    pub(super) fn take_stereo_baseline(&mut self) -> bool {
        if self.baseline.is_some() || self.stereo_elements().next().is_none() {
            return false;
        }
        self.baseline = Some(Box::new(((*self.graph).clone(), self.removed.clone())));
        true
    }

    /// Whether `atom`, which was `before`, has another element, isotope,
    /// charge, radical, or implicit-hydrogen count.
    pub(super) fn atom_chemistry_changed(&self, atom: AtomIndex, before: &Atom) -> bool {
        let Some(after) = self.atom(atom) else {
            return true;
        };
        let implicit = |value: &Atom| match value.hydrogens {
            ImplicitHydrogens::Fixed(count) => count,
            ImplicitHydrogens::Inferred => {
                valence_model::rdkit_inferred_hydrogen_count_in(&self.graph, atom, value)
            }
        };
        before.element != after.element
            || before.isotope != after.isotope
            || before.formal_charge != after.formal_charge
            || before.radical != after.radical
            || (before.hydrogens != after.hydrogens && implicit(before) != implicit(after))
    }

    /// Sets the hydrogen declaration of `atom` for a hydrogen transform,
    /// which changes how hydrogens are represented and carries the stereo of
    /// their atoms across itself, so it schedules no stereo recheck.
    pub(crate) fn declare_transformed_hydrogens(
        &mut self,
        atom: AtomIndex,
        hydrogens: ImplicitHydrogens,
    ) -> Result<(), EditError> {
        self.require_atom(atom)?;
        self.chemistry_changed();
        self.graph.atom_mut(atom).expect("checked atom").hydrogens = hydrogens;
        Ok(())
    }

    pub(super) fn validate_unique_stereo_focus(
        &self,
        id: StereoElementId,
        element: &StereoElement,
        replacing: Option<StereoElementId>,
    ) -> Result<(), EditError> {
        if let Some((previous, _)) = self.stereo_elements().find(|(stored_id, stored)| {
            Some(*stored_id) != replacing && stored.kind.focus() == element.kind.focus()
        }) {
            return Err(EditError::invalid_stereo(
                StereoViolation::DuplicateStereoFocus {
                    element: id,
                    previous,
                },
            ));
        }
        Ok(())
    }

    /// Fails with the first removed atom or bond `element` names, as a
    /// missing one: no kept stereo names what an edit removed.
    fn require_kept_references(&self, element: &StereoElement) -> Result<(), EditError> {
        if self.removed.atoms.is_empty() && self.removed.bonds.is_empty() {
            return Ok(());
        }
        #[derive(Clone, Copy)]
        enum Missing {
            Atom(AtomIndex),
            Bond(BondIndex),
        }
        let missing = std::cell::Cell::new(None);
        let mut copy = element.clone();
        copy.map_references(
            |atom| {
                if missing.get().is_none() && self.removed.atoms.contains(atom.index()) {
                    missing.set(Some(Missing::Atom(atom)));
                }
                atom
            },
            |bond| {
                if missing.get().is_none() && self.removed.bonds.contains(bond.index()) {
                    missing.set(Some(Missing::Bond(bond)));
                }
                bond
            },
        );
        match missing.get() {
            None => Ok(()),
            Some(Missing::Atom(atom)) => Err(EditError::missing_atom(atom)),
            Some(Missing::Bond(bond)) => Err(EditError::missing_bond(bond)),
        }
    }

    /// The violations of the kept stereo against the graph; see
    /// [`stereo_violations`].
    pub(crate) fn stereo_violations(&self) -> Vec<StereoViolation> {
        stereo_set_violations(
            &self.graph,
            self.stereo_elements(),
            self.stereo_groups(),
            |id| self.stereo_element(id),
            |id| self.stereo_group(id),
            |element| self.require_kept_references(element),
        )
    }

    /// Checks the kept stereo against the draft's graph as [`Self::finish`]
    /// checks it, and nothing else: every element's focus and carriers fit,
    /// and its groups are consistent.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::InvalidStereo`](crate::diagnostics::EditErrorKind::InvalidStereo)
    /// with every violation found.
    pub fn validate_stereo(&self) -> Result<(), EditError> {
        let issues = self.stereo_violations();
        if issues.is_empty() {
            Ok(())
        } else {
            Err(EditError::stereo_validation(issues))
        }
    }

    pub(crate) fn remove_pruned_stereo(&mut self, removed: Vec<StereoElementId>) {
        for &id in &removed {
            if let Some(element) = self.remove_stereo_element_row(id) {
                self.pruned_values.push(element);
            }
        }
        self.pruned_stereo.extend(removed);
    }
}

impl Graph {
    /// Checks `element`, which has or receives ID `id`, completely: its
    /// graph references and the hydrogen declarations its implicit-hydrogen
    /// carriers rely on. Explicit stereo edits and publication use this;
    /// graph-edit pruning checks references alone, because hydrogen
    /// transforms change a carrier and its declaration in separate steps.
    pub(crate) fn validate_stereo_element(
        &self,
        id: StereoElementId,
        element: &StereoElement,
    ) -> Result<(), EditError> {
        self.validate_stereo_element_refs(id, element)?;
        let invalid = |issue| Err(EditError::invalid_stereo(issue));
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                let center = stereo.center;
                let carried = stereo
                    .carriers
                    .iter()
                    .filter(|carrier| **carrier == StereoCarrier::ImplicitHydrogen)
                    .count();
                if let Some(hydrogens) = self.carried_implicit_hydrogens(center)?
                    && usize::from(hydrogens) != carried
                {
                    return invalid(StereoViolation::ImplicitHydrogenCarrierMismatch {
                        element: id,
                        atom: center,
                        implicit_hydrogens: hydrogens,
                    });
                }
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
                for (endpoint, carrier) in [(*left, *left_carrier), (*right, *right_carrier)] {
                    if carrier == StereoCarrier::ImplicitHydrogen
                        && self.carried_implicit_hydrogens(endpoint)? == Some(0)
                    {
                        return invalid(StereoViolation::ImplicitHydrogenCarrierMismatch {
                            element: id,
                            atom: endpoint,
                            implicit_hydrogens: 0,
                        });
                    }
                }
            }
            StereoElementKind::Axis(_) => {}
        }
        Ok(())
    }

    /// The implicit hydrogens of `atom` that its implicit-hydrogen carriers
    /// stand for: its fixed count, or the valence model's inference on the
    /// graph; `None` when the graph is outside the model at the atom.
    fn carried_implicit_hydrogens(&self, atom: AtomIndex) -> Result<Option<u8>, EditError> {
        let value = self.require_atom(atom)?;
        Ok(match value.hydrogens() {
            ImplicitHydrogens::Fixed(count) => Some(count),
            ImplicitHydrogens::Inferred => {
                valence_model::rdkit_strict_inferred_hydrogen_count_in(self, atom, value)
            }
        })
    }

    /// Checks the references of `element`, which has or receives ID `id`,
    /// against the represented graph.
    pub(crate) fn validate_stereo_element_refs(
        &self,
        id: StereoElementId,
        element: &StereoElement,
    ) -> Result<(), EditError> {
        let invalid = |issue| Err(EditError::invalid_stereo(issue));
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                let center = stereo.center;
                self.require_atom(center)?;
                for (index, &carrier) in stereo.carriers.iter().enumerate() {
                    if stereo.carriers[..index].contains(&carrier) {
                        return invalid(StereoViolation::DuplicateTetrahedralCarrier {
                            element: id,
                            center,
                            carrier,
                        });
                    }
                }
                self.validate_stereo_carriers(&stereo.carriers)?;
                for &carrier in &stereo.carriers {
                    if !self.carrier_is_adjacent(center, None, carrier)? {
                        return invalid(StereoViolation::TetrahedralCarrierNotAdjacent {
                            element: id,
                            center,
                            carrier,
                        });
                    }
                }
                if let Some(neighbor) = self
                    .require_neighbors(center)?
                    .find(|neighbor| !stereo.carriers.contains(&StereoCarrier::Atom(*neighbor)))
                {
                    return invalid(StereoViolation::UnrepresentedTetrahedralNeighbor {
                        element: id,
                        center,
                        neighbor,
                    });
                }
            }
            StereoElementKind::DoubleBond(stereo) => {
                let bond = self.require_bond(stereo.bond)?;
                if bond.order != BondOrder::Double {
                    return invalid(StereoViolation::InvalidDoubleBondOrder {
                        element: id,
                        bond: stereo.bond,
                        order: bond.order,
                    });
                }
                let Some([left, right]) = self.double_bond_stereo_ends(stereo) else {
                    return invalid(StereoViolation::DoubleBondFocusMismatch {
                        element: id,
                        bond: stereo.bond,
                        left: stereo.left,
                        right: stereo.right,
                    });
                };
                for (endpoint, carrier) in [
                    (stereo.left, stereo.left_carrier),
                    (stereo.right, stereo.right_carrier),
                ] {
                    if carrier == StereoCarrier::ImplicitLonePair {
                        return invalid(StereoViolation::UnsupportedDoubleBondCarrier {
                            element: id,
                            endpoint,
                            carrier,
                        });
                    }
                }
                self.validate_stereo_carriers(&[stereo.left_carrier, stereo.right_carrier])?;
                for ((endpoint, inner), carrier) in
                    [(left, stereo.left_carrier), (right, stereo.right_carrier)]
                {
                    if carrier == StereoCarrier::Atom(inner) {
                        return invalid(StereoViolation::DoubleBondCarrierIsFocusAtom {
                            element: id,
                            endpoint,
                            carrier: inner,
                        });
                    }
                    if !self.carrier_is_adjacent(endpoint, Some(inner), carrier)? {
                        return invalid(StereoViolation::DoubleBondCarrierNotAdjacent {
                            element: id,
                            endpoint,
                            carrier,
                        });
                    }
                }
                for (endpoint, inner) in [left, right] {
                    let substituent_count = self
                        .require_neighbors(endpoint)?
                        .filter(|neighbor| *neighbor != inner)
                        .count();
                    if substituent_count > 2 {
                        return invalid(StereoViolation::DoubleBondEndpointOvercoordinated {
                            element: id,
                            endpoint,
                            substituent_count,
                        });
                    }
                }
            }
            StereoElementKind::Allene(stereo) => {
                self.require_atom(stereo.center)?;
                let Some([left, right]) = self.allene_stereo_ends(stereo) else {
                    return invalid(StereoViolation::AlleneChainMismatch {
                        element: id,
                        center: stereo.center,
                        left: stereo.left,
                        right: stereo.right,
                    });
                };
                for (endpoint, carrier) in [
                    (stereo.left, stereo.left_carrier),
                    (stereo.right, stereo.right_carrier),
                ] {
                    if carrier == StereoCarrier::ImplicitLonePair {
                        return invalid(StereoViolation::UnsupportedAlleneCarrier {
                            element: id,
                            end: endpoint,
                            carrier,
                        });
                    }
                }
                self.validate_stereo_carriers(&[stereo.left_carrier, stereo.right_carrier])?;
                for ((end, inner), carrier) in
                    [(left, stereo.left_carrier), (right, stereo.right_carrier)]
                {
                    if !self.carrier_is_adjacent(end, Some(inner), carrier)? {
                        return invalid(StereoViolation::AlleneCarrierNotAdjacent {
                            element: id,
                            end,
                            carrier,
                        });
                    }
                }
                for (end, inner) in [left, right] {
                    let substituent_count = self
                        .require_neighbors(end)?
                        .filter(|neighbor| *neighbor != inner)
                        .count();
                    if substituent_count > 2 {
                        return invalid(StereoViolation::AlleneEndOvercoordinated {
                            element: id,
                            end,
                            substituent_count,
                        });
                    }
                }
            }
            StereoElementKind::Axis(stereo) => {
                let axis = self.require_bond(stereo.axis)?;
                self.validate_stereo_carriers(&stereo.carriers)?;
                let mut endpoints = [false; 2];
                for &carrier in &stereo.carriers {
                    let StereoCarrier::Atom(atom) = carrier else {
                        return invalid(StereoViolation::UnsupportedAxisCarrier {
                            element: id,
                            axis: stereo.axis,
                            carrier,
                        });
                    };
                    let adjacent = [
                        atom != axis.b() && self.require_bond_between(axis.a(), atom)?.is_some(),
                        atom != axis.a() && self.require_bond_between(axis.b(), atom)?.is_some(),
                    ];
                    if adjacent[0] == adjacent[1] {
                        return invalid(StereoViolation::AxisCarrierNotAdjacent {
                            element: id,
                            axis: stereo.axis,
                            carrier,
                        });
                    }
                    let endpoint = usize::from(adjacent[1]);
                    if endpoints[endpoint] {
                        return invalid(StereoViolation::AxisCarrierEndpointMismatch {
                            element: id,
                            axis: stereo.axis,
                        });
                    }
                    endpoints[endpoint] = true;
                }
                for (endpoint, other) in [(axis.a(), axis.b()), (axis.b(), axis.a())] {
                    let substituent_count = self
                        .require_neighbors(endpoint)?
                        .filter(|neighbor| *neighbor != other)
                        .count();
                    if substituent_count > 2 {
                        return invalid(StereoViolation::AxisEndpointOvercoordinated {
                            element: id,
                            endpoint,
                            substituent_count,
                        });
                    }
                }
            }
        }
        Ok(())
    }

    pub(crate) fn canonicalize_stereo_element(&self, element: &mut StereoElement) {
        match &mut element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                if sort_stereo_carriers(&mut stereo.carriers) {
                    stereo.orientation = stereo.orientation.map(TetrahedralOrientation::inverted);
                }
            }
            StereoElementKind::DoubleBond(stereo) => self.canonicalize_double_bond_stereo(stereo),
            StereoElementKind::Axis(stereo) => self.canonicalize_axis_stereo(stereo),
            StereoElementKind::Allene(stereo) => self.canonicalize_allene_stereo(stereo),
        }
    }

    fn canonicalize_double_bond_stereo(&self, stereo: &mut DoubleBondStereo) {
        let Some(ends) = self.double_bond_stereo_ends(stereo) else {
            return;
        };
        let (left, right, left_carrier, right_carrier, odd) =
            self.canonical_end_references(ends, None, (stereo.left_carrier, stereo.right_carrier));
        stereo.left = left;
        stereo.right = right;
        stereo.left_carrier = left_carrier;
        stereo.right_carrier = right_carrier;
        if odd {
            stereo.orientation = stereo.orientation.map(DoubleBondOrientation::inverted);
        }
    }

    fn canonicalize_allene_stereo(&self, stereo: &mut AlleneStereo) {
        let Some(ends) = self.allene_stereo_ends(stereo) else {
            return;
        };
        let (left, right, left_carrier, right_carrier, odd) =
            self.canonical_end_references(ends, None, (stereo.left_carrier, stereo.right_carrier));
        stereo.left = left;
        stereo.right = right;
        stereo.left_carrier = left_carrier;
        stereo.right_carrier = right_carrier;
        if odd {
            stereo.orientation = stereo.orientation.map(AxisOrientation::inverted);
        }
    }

    /// The ends of a cis/trans or allene assertion in ascending ID order with
    /// their canonical references, and whether an odd number of references
    /// changed. Exchanging both end labels and their references preserves
    /// both the together/opposite relation and the axial handedness; only
    /// changing one reference flips either.
    fn canonical_end_references(
        &self,
        [(left, left_inner), (right, right_inner)]: [(AtomIndex, AtomIndex); 2],
        focus: Option<BondIndex>,
        (left_carrier, right_carrier): (StereoCarrier, StereoCarrier),
    ) -> (AtomIndex, AtomIndex, StereoCarrier, StereoCarrier, bool) {
        let (mut first, mut second) = if left <= right {
            (
                (left, left_inner, left_carrier),
                (right, right_inner, right_carrier),
            )
        } else {
            (
                (right, right_inner, right_carrier),
                (left, left_inner, left_carrier),
            )
        };
        let mut reference_changes = 0;
        for (end, inner, carrier) in [&mut first, &mut second] {
            if let Some(canonical) =
                self.canonical_endpoint_reference(*end, *inner, focus, *carrier)
            {
                reference_changes += usize::from(canonical != *carrier);
                *carrier = canonical;
            }
        }
        (
            first.0,
            second.0,
            first.2,
            second.2,
            reference_changes % 2 == 1,
        )
    }

    fn canonical_endpoint_reference(
        &self,
        endpoint: AtomIndex,
        inner: AtomIndex,
        focus: Option<BondIndex>,
        current: StereoCarrier,
    ) -> Option<StereoCarrier> {
        let atom_references = self.atom_stereo_references(endpoint, inner, focus);
        match current {
            StereoCarrier::Atom(atom) if atom_references.contains(&StereoCarrier::Atom(atom)) => {
                atom_references.first().copied()
            }
            StereoCarrier::ImplicitHydrogen => atom_references
                .first()
                .copied()
                .or(Some(StereoCarrier::ImplicitHydrogen)),
            StereoCarrier::Atom(_) | StereoCarrier::ImplicitLonePair => None,
        }
    }

    fn canonicalize_axis_stereo(&self, stereo: &mut AxisStereo) {
        if stereo.carriers.len() != 2 {
            return;
        }
        let Some(axis) = self.bond(stereo.axis) else {
            return;
        };
        // Reversing the axis exchanges both endpoint reference vectors as
        // well, leaving the stored handedness unchanged.
        let (left, right) = sorted_atom_pair(axis.a(), axis.b());
        let Some(mut left_carrier) =
            self.axis_reference_on_endpoint(left, right, stereo.axis, &stereo.carriers)
        else {
            return;
        };
        let Some(mut right_carrier) =
            self.axis_reference_on_endpoint(right, left, stereo.axis, &stereo.carriers)
        else {
            return;
        };

        let mut reference_changes = 0;
        if let Some(canonical) = self.canonical_axis_reference(left, right, stereo.axis) {
            reference_changes += usize::from(canonical != left_carrier);
            left_carrier = canonical;
        }
        if let Some(canonical) = self.canonical_axis_reference(right, left, stereo.axis) {
            reference_changes += usize::from(canonical != right_carrier);
            right_carrier = canonical;
        }

        stereo.carriers = [left_carrier, right_carrier];
        if reference_changes % 2 == 1 {
            stereo.orientation = stereo.orientation.map(AxisOrientation::inverted);
        }
    }

    fn canonical_axis_reference(
        &self,
        endpoint: AtomIndex,
        other_endpoint: AtomIndex,
        axis: BondIndex,
    ) -> Option<StereoCarrier> {
        self.atom_stereo_references(endpoint, other_endpoint, Some(axis))
            .into_iter()
            .find(|carrier| {
                matches!(carrier, StereoCarrier::Atom(atom)
                if self.bond_between(other_endpoint, *atom).is_none())
            })
    }

    fn axis_reference_on_endpoint(
        &self,
        endpoint: AtomIndex,
        other_endpoint: AtomIndex,
        axis: BondIndex,
        carriers: &[StereoCarrier],
    ) -> Option<StereoCarrier> {
        let references = self.atom_stereo_references(endpoint, other_endpoint, Some(axis));
        let matches = carriers
            .iter()
            .copied()
            .filter(|carrier| references.contains(carrier))
            .collect::<Vec<_>>();
        if matches.len() == 1 {
            Some(matches[0])
        } else {
            None
        }
    }

    fn atom_stereo_references(
        &self,
        endpoint: AtomIndex,
        other_endpoint: AtomIndex,
        focus: Option<BondIndex>,
    ) -> Vec<StereoCarrier> {
        let mut references = self
            .incident_bonds(endpoint)
            .into_iter()
            .flatten()
            .filter_map(|(bond_id, bond)| {
                if Some(bond_id) == focus {
                    return None;
                }
                let atom = bond.other_atom(endpoint).expect("the bond joins the atom");
                (atom != other_endpoint).then_some(StereoCarrier::Atom(atom))
            })
            .collect::<Vec<_>>();
        references.sort_by_key(|carrier| match carrier {
            StereoCarrier::Atom(atom) => {
                let is_hydrogen = self
                    .atom(*atom)
                    .is_some_and(|atom| atom.element.atomic_number() == 1);
                (u8::from(is_hydrogen), atom.raw())
            }
            StereoCarrier::ImplicitHydrogen | StereoCarrier::ImplicitLonePair => {
                unreachable!("represented atom references contain only atom carriers")
            }
        });
        references.dedup();
        references
    }

    fn validate_stereo_carriers(&self, carriers: &[StereoCarrier]) -> Result<(), EditError> {
        for carrier in carriers {
            if let StereoCarrier::Atom(atom) = carrier {
                self.require_atom(*atom)?;
            }
        }
        Ok(())
    }

    /// Whether an atom carrier, other than `excluded`, is bonded to `center`;
    /// non-atom carriers always are.
    fn carrier_is_adjacent(
        &self,
        center: AtomIndex,
        excluded: Option<AtomIndex>,
        carrier: StereoCarrier,
    ) -> Result<bool, EditError> {
        Ok(match carrier {
            StereoCarrier::Atom(atom) => {
                Some(atom) != excluded && self.require_bond_between(center, atom)?.is_some()
            }
            _ => true,
        })
    }
}

/// The one validator of represented stereo: every element's references and
/// hydrogen declarations, unique foci, and consistent groups. Each element or
/// group reports at most its first issue; the result lists every failing one
/// in element order, then group order.
pub(crate) fn stereo_violations(molecule: &Graph) -> Vec<StereoViolation> {
    stereo_set_violations(
        molecule,
        molecule.stereo_elements(),
        molecule.stereo_groups(),
        |id| molecule.stereo_element(id),
        |id| molecule.stereo_group(id),
        |_| Ok(()),
    )
}

/// [`stereo_violations`] of a set of elements and groups held beside
/// `molecule`, which `element` and `group` look up by ID; `kept` fails for
/// an element that names an atom or bond an edit removed.
fn stereo_set_violations<'a>(
    molecule: &Graph,
    elements: impl Iterator<Item = (StereoElementId, &'a StereoElement)>,
    groups: impl Iterator<Item = (StereoGroupId, &'a StereoGroup)>,
    element: impl Fn(StereoElementId) -> Option<&'a StereoElement>,
    group: impl Fn(StereoGroupId) -> Option<&'a StereoGroup>,
    kept: impl Fn(&StereoElement) -> Result<(), EditError>,
) -> Vec<StereoViolation> {
    let mut issues = Vec::new();
    let mut foci = BTreeMap::new();
    for (element_id, element) in elements {
        if let Some(previous) = foci.insert(element.kind.focus(), element_id) {
            issues.push(StereoViolation::DuplicateStereoFocus {
                element: element_id,
                previous,
            });
            continue;
        }
        if let Err(error) =
            kept(element).and_then(|()| molecule.validate_stereo_element(element_id, element))
        {
            match error.kind() {
                EditErrorKind::InvalidStereo(violations) => {
                    issues.extend(violations.iter().cloned())
                }
                &EditErrorKind::MissingBond(bond) => {
                    issues.push(StereoViolation::MissingStereoBond {
                        element: element_id,
                        bond,
                    })
                }
                &EditErrorKind::MissingAtom(atom) => {
                    issues.push(StereoViolation::MissingStereoAtom {
                        element: element_id,
                        atom,
                    })
                }
                _ => unreachable!("stereo references fail only on atoms and bonds: {error}"),
            }
            continue;
        }
        if let Some(group_id) = element.group {
            match group(group_id) {
                None => issues.push(StereoViolation::MissingStereoGroup {
                    element: element_id,
                    group: group_id,
                }),
                Some(group) if !group.members.contains(&element_id) => {
                    issues.push(StereoViolation::InconsistentStereoGroupMembership {
                        group: group_id,
                        element: element_id,
                    });
                }
                Some(_) => {}
            }
        }
    }
    for (group_id, stored) in groups {
        if let Err(issue) = validate_stereo_group(&element, group_id, stored) {
            issues.push(issue);
        }
    }
    issues
}

fn validate_stereo_group<'a>(
    element: &impl Fn(StereoElementId) -> Option<&'a StereoElement>,
    group_id: StereoGroupId,
    group: &StereoGroup,
) -> Result<(), StereoViolation> {
    if group.members.is_empty() {
        return Err(StereoViolation::EmptyStereoGroup { group: group_id });
    }
    let mut seen = BTreeSet::new();
    for &element_id in &group.members {
        if !seen.insert(element_id) {
            return Err(StereoViolation::DuplicateStereoGroupMember {
                group: group_id,
                element: element_id,
            });
        }
        let element = element(element_id).ok_or({
            StereoViolation::MissingStereoGroupMember {
                group: group_id,
                element: element_id,
            }
        })?;
        if element.group != Some(group_id) {
            return Err(StereoViolation::InconsistentStereoGroupMembership {
                group: group_id,
                element: element_id,
            });
        }
    }
    Ok(())
}

/// [`stereo_violations`] as a result for callers that need valid
/// represented stereo.
pub(crate) fn validate_represented_stereo_in(molecule: &Graph) -> Result<(), EditError> {
    let issues = stereo_violations(molecule);
    if issues.is_empty() {
        Ok(())
    } else {
        Err(EditError::stereo_validation(issues))
    }
}

/// Checks the represented stereo of `topology` against its graph: every
/// element's focus and carriers fit, as [`TopologyEditor::validate`] checks
/// a draft's.
///
/// # Errors
///
/// [`EditErrorKind::InvalidStereo`](crate::diagnostics::EditErrorKind::InvalidStereo)
/// with every violation found.
pub fn validate_represented_stereo(topology: &crate::topology::Topology) -> Result<(), EditError> {
    validate_represented_stereo_in(topology.graph())
}

/// Checks that a group's members are present and unique; `group` names it.
pub(crate) fn validate_group_members(
    group_id: StereoGroupId,
    group: &StereoGroup,
) -> Result<(), EditError> {
    if group.members.is_empty() {
        return Err(EditError::invalid_stereo(
            StereoViolation::EmptyStereoGroup { group: group_id },
        ));
    }
    let mut seen = BTreeSet::new();
    for &member in &group.members {
        if !seen.insert(member) {
            return Err(EditError::invalid_stereo(
                StereoViolation::DuplicateStereoGroupMember {
                    group: group_id,
                    element: member,
                },
            ));
        }
    }
    Ok(())
}

fn sort_stereo_carriers(carriers: &mut [StereoCarrier]) -> bool {
    let mut indexed = carriers.iter().copied().enumerate().collect::<Vec<_>>();
    indexed.sort_by_key(|(_, carrier)| carrier.canonical_order_key());

    // The orientation changes sign exactly for an odd permutation from the
    // caller's carrier order to the canonical order.
    let mut odd_permutation = false;
    for left in 0..indexed.len() {
        for right in (left + 1)..indexed.len() {
            if indexed[left].0 > indexed[right].0 {
                odd_permutation = !odd_permutation;
            }
        }
    }
    for (slot, (_, carrier)) in carriers.iter_mut().zip(indexed) {
        *slot = carrier;
    }
    odd_permutation
}

fn sorted_atom_pair(left: AtomIndex, right: AtomIndex) -> (AtomIndex, AtomIndex) {
    if left <= right {
        (left, right)
    } else {
        (right, left)
    }
}

/// Whether `element` relates the ends of a cumulated chain: an allene, or an
/// odd cumulene's double-bond element, whose ends its middle bond does not
/// join. It references neither the chain's other atoms nor its other bonds.
fn spans_chain(graph: &Graph, element: &StereoElement) -> bool {
    match &element.kind {
        StereoElementKind::Allene(_) => true,
        StereoElementKind::DoubleBond(stereo) => graph
            .bond(stereo.bond)
            .is_none_or(|bond| !bond.connects(stereo.left, stereo.right)),
        StereoElementKind::Tetrahedral(_) | StereoElementKind::Axis(_) => false,
    }
}
