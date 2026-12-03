//! Represented stereo: the one validator that explicit stereo edits,
//! publication, and [`MoleculeEditor::validate`] share, canonical carrier
//! storage, the pruning that graph edits apply, and the eligibility recheck
//! after chemistry edits.
use std::collections::{BTreeMap, BTreeSet};

use crate::diagnostics::Countable;
use crate::fixed_u32_id::checked_id;
use crate::stereo::StereoViolation;

use super::super::*;
use super::MoleculeEditor;

impl MoleculeEditor {
    /// Adds a represented stereo element after validating it against the draft
    /// graph, and returns its draft ID. The element is stored in canonical
    /// carrier order, and installed CIP descriptors are cleared.
    ///
    /// # Errors
    ///
    /// - [`MoleculeError::InvalidAtomId`] or [`MoleculeError::InvalidBondId`]
    ///   when the element names a missing focus or carrier.
    /// - [`MoleculeError::InvalidStereoReference`] when the element already
    ///   names a group (use [`Self::add_stereo_group`]), its carriers are
    ///   duplicated, non-adjacent or incomplete, its focus bond has the wrong
    ///   order, or another element already describes the same focus.
    /// - [`MoleculeError::CapacityExceeded`] when no stereo element
    ///   ID is left.
    pub fn add_stereo_element(
        &mut self,
        mut element: StereoElement,
    ) -> Result<StereoElementId, MoleculeError> {
        let pending = self.graph.next_stereo_element_id();
        if element.group.is_some() {
            return Err(MoleculeError::InvalidStereoReference(
                StereoViolation::GroupMembershipOutsideGroupEdit { element: pending },
            ));
        }
        self.graph.validate_stereo_element(pending, &element)?;
        self.graph
            .validate_unique_stereo_focus(pending, &element, None)?;
        self.graph.canonicalize_stereo_element(&mut element);
        checked_id::<StereoElementId>(
            self.graph.stereo_elements.slot_count(),
            Countable::StereoElement,
        )
        .map_err(MoleculeError::CapacityExceeded)?;
        let id = self.graph.push_stereo_element(element);
        self.properties.owner_mut().clear();
        self.invalidate_cip();
        Ok(id)
    }

    /// Replaces a stereo element under the same validation as
    /// [`Self::add_stereo_element`] and returns the previous element. Group
    /// membership cannot change here: the replacement must name the same
    /// group as the current element.
    ///
    /// # Errors
    ///
    /// [`MoleculeError::InvalidStereoElementId`] when `id` names no element;
    /// otherwise as [`Self::add_stereo_element`], including
    /// [`MoleculeError::InvalidStereoReference`] for a changed group.
    pub fn replace_stereo_element(
        &mut self,
        id: StereoElementId,
        mut replacement: StereoElement,
    ) -> Result<StereoElement, MoleculeError> {
        let current = self.graph.require_stereo_element(id)?;
        if replacement.group != current.group {
            return Err(MoleculeError::InvalidStereoReference(
                StereoViolation::GroupMembershipOutsideGroupEdit { element: id },
            ));
        }
        self.graph.validate_stereo_element(id, &replacement)?;
        self.graph
            .validate_unique_stereo_focus(id, &replacement, Some(id))?;
        self.graph.canonicalize_stereo_element(&mut replacement);
        let previous = std::mem::replace(
            self.graph
                .stereo_element_mut(id)
                .expect("validated stereo element should remain live"),
            replacement,
        );
        self.properties.owner_mut().clear();
        self.invalidate_cip();
        Ok(previous)
    }

    /// Stores `element` in place of element `id` without validation or
    /// canonicalization, for hydrogen transforms that rename a carrier while
    /// its graph atom is about to change; publication validates the result.
    pub(crate) fn set_stereo_element_unchecked(
        &mut self,
        id: StereoElementId,
        element: StereoElement,
    ) {
        *self
            .graph
            .stereo_element_mut(id)
            .expect("live stereo element") = element;
        self.invalidate_cip();
    }

    /// Removes a stereo element, drops it from its group, and returns it with
    /// no group. The removal is not listed in
    /// [`Self::pruned_stereo_elements`].
    ///
    /// # Errors
    ///
    /// [`MoleculeError::InvalidStereoElementId`] when `id` names no element.
    pub fn remove_stereo_element(
        &mut self,
        id: StereoElementId,
    ) -> Result<StereoElement, MoleculeError> {
        let mut element = self
            .graph
            .take_stereo_element(id)
            .ok_or(MoleculeError::InvalidStereoElementId(id))?;
        self.properties.owner_mut().clear();
        self.invalidate_cip();
        element.group = None;
        Ok(element)
    }

    /// Adds an enhanced stereo group, assigns its members to it, and returns
    /// its draft ID.
    ///
    /// # Errors
    ///
    /// - [`MoleculeError::InvalidStereoReference`] when the group is empty,
    ///   lists a member twice, or a member already belongs to a group.
    /// - [`MoleculeError::InvalidStereoElementId`] when a member names no
    ///   element.
    /// - [`MoleculeError::CapacityExceeded`] when no stereo group ID
    ///   is left.
    pub fn add_stereo_group(&mut self, group: StereoGroup) -> Result<StereoGroupId, MoleculeError> {
        let pending = self.graph.next_stereo_group_id();
        validate_group_members(pending, &group)?;
        for &member in &group.members {
            if let Some(group) = self.graph.require_stereo_element(member)?.group {
                return Err(MoleculeError::InvalidStereoReference(
                    StereoViolation::StereoElementAlreadyGrouped {
                        element: member,
                        group,
                    },
                ));
            }
        }
        checked_id::<StereoGroupId>(
            self.graph.stereo_groups.slot_count(),
            Countable::StereoGroup,
        )
        .map_err(MoleculeError::CapacityExceeded)?;
        let members = group.members.clone();
        let id = self.graph.push_stereo_group(group);
        for member in members {
            self.graph
                .stereo_element_mut(member)
                .expect("validated stereo group member should remain live")
                .group = Some(id);
        }
        self.properties.owner_mut().clear();
        self.invalidate_cip();
        Ok(id)
    }

    /// Removes an enhanced stereo group and returns it. Its member elements
    /// remain, ungrouped.
    ///
    /// # Errors
    ///
    /// [`MoleculeError::InvalidStereoGroupId`] when `id` names no group.
    pub fn remove_stereo_group(&mut self, id: StereoGroupId) -> Result<StereoGroup, MoleculeError> {
        let group = self
            .graph
            .take_stereo_group(id)
            .ok_or(MoleculeError::InvalidStereoGroupId(id))?;
        for &member in &group.members {
            if let Some(element) = self.graph.stereo_element_mut(member) {
                if element.group == Some(id) {
                    element.group = None;
                }
            }
        }
        self.properties.owner_mut().clear();
        self.invalidate_cip();
        Ok(group)
    }

    /// Replaces a relation group without changing its ID. All membership checks
    /// precede mutation, and members already in another group are rejected.
    pub fn replace_stereo_group(
        &mut self,
        id: StereoGroupId,
        replacement: StereoGroup,
    ) -> Result<StereoGroup, MoleculeError> {
        let previous = self.graph.require_stereo_group(id)?.clone();
        validate_group_members(id, &replacement)?;
        for &member in &replacement.members {
            if let Some(group) = self
                .graph
                .require_stereo_element(member)?
                .group
                .filter(|&group| group != id)
            {
                return Err(MoleculeError::InvalidStereoReference(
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
        self.properties.owner_mut().clear();
        self.invalidate_cip();
        Ok(previous)
    }

    /// The four carriers of a tetrahedral assertion read from a source, or the
    /// error inserting an element with this many carriers reports.
    pub(crate) fn tetrahedral_carriers(
        &self,
        center: AtomId,
        carriers: Vec<StereoCarrier>,
    ) -> Result<[StereoCarrier; 4], MoleculeError> {
        let carrier_count = carriers.len();
        carriers.try_into().map_err(|_| {
            MoleculeError::InvalidStereoReference(StereoViolation::InvalidTetrahedralCarrierCount {
                element: self.graph.next_stereo_element_id(),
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
            .graph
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
        self.invalidate_cip();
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
    pub(super) fn prune_invalid_stereo_at(&mut self, atoms: [AtomId; 2], bond: BondId) {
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
        let removed = graph
            .stereo_elements()
            .filter_map(|(id, element)| {
                (involves(element) && graph.validate_stereo_element_refs(id, element).is_err())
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
        let removed = graph
            .stereo_elements()
            .filter_map(|(id, element)| {
                (spans_chain(graph, element)
                    && graph.validate_stereo_element_refs(id, element).is_err())
                .then_some(id)
            })
            .collect::<Vec<_>>();
        self.remove_pruned_stereo(removed);
    }

    /// Removes and records the stereo elements that reference `atom`.
    pub(super) fn prune_stereo_for_atom(&mut self, atom: AtomId) {
        let removed = self
            .graph
            .stereo_elements()
            .filter_map(|(id, element)| element.references_atom(atom).then_some(id))
            .collect();
        self.remove_pruned_stereo(removed);
    }

    /// Removes and records the stereo elements focused on `bond`.
    pub(super) fn prune_stereo_for_bond(&mut self, bond: BondId) {
        let removed = self
            .graph
            .stereo_elements()
            .filter_map(|(id, element)| element.references_bond(bond).then_some(id))
            .collect();
        self.remove_pruned_stereo(removed);
    }

    /// Removes and records the stored stereo that chemistry edits since the
    /// last check made non-stereogenic. Each element is judged in the draft
    /// as it was before those edits and as it is now, by perception's local
    /// candidate rules and the full symmetry analysis of
    /// [`cleanup_stereo`](crate::stereo::cleanup::cleanup_stereo); it goes
    /// when the edits took its stereo focus away:
    ///
    /// - Its implicit-hydrogen carriers no longer match their atoms'
    ///   implicit hydrogens, as a center left with no hydrogen for its
    ///   implicit-hydrogen carrier.
    /// - It was a stereo focus, or undecided, before, and is not now: a
    ///   focus atom is in no valence state its element and charge allow, as
    ///   a carbinol carbon whose C–O bond was made double keeping its
    ///   hydrogen; the local candidate rules refuse it with its carriers, as
    ///   a carbinol carbon made a carbonyl or an alkene end made the middle
    ///   of an allene; or the full symmetry analysis proves it degenerate,
    ///   as the center of hexan-3-ol made pentan-3-ol, or an atropisomer
    ///   axis whose ring an element edit makes symmetric, however far from
    ///   it the edit was.
    ///
    /// An element the rules refused before the edits stays, so an edit never
    /// removes stereo for reasons that have nothing to do with it, and so
    /// does one while the draft's valence cannot be perceived. Elements
    /// added since the last check are left to the checks of graph edits. Edits between two checks are not judged one by one, so a
    /// conversion that passes through a state outside the allowed valences,
    /// as a sulfoxide whose S=O bond is made single before the charges that
    /// make it a sulfonium, keeps its stereo when it is complete at the
    /// check.
    ///
    /// [`Self::finish`], [`Self::try_finish`], and
    /// [`Self::take_pruned_stereo_elements`] run it first, and
    /// [`Self::validate`] checks the draft as it leaves it. Hydrogen
    /// transforms, which change how hydrogens are represented and carry
    /// stereo across themselves, trigger no check.
    pub fn prune_ineligible_stereo(&mut self) {
        let check = self.stereo_check();
        self.baseline = None;
        for (id, element) in check.traded {
            self.set_stereo_element_unchecked(id, element);
        }
        if !check.removed.is_empty() {
            self.remove_pruned_stereo(check.removed);
        }
    }

    /// Whether chemistry edits scheduled a stereo check that
    /// [`Self::prune_ineligible_stereo`] has not run yet.
    pub(crate) fn has_pending_stereo_recheck(&self) -> bool {
        self.baseline.is_some()
    }

    /// Whether [`Self::prune_ineligible_stereo`] would change stored stereo.
    pub(super) fn stereo_check_changes(&self) -> bool {
        let check = self.stereo_check();
        !check.traded.is_empty() || !check.removed.is_empty()
    }

    /// What [`Self::prune_ineligible_stereo`] would change: the elements
    /// whose center traded an implicit hydrogen and a lone pair, and the
    /// elements it would remove.
    fn stereo_check(&self) -> StereoCheck {
        use crate::algorithms::Standing;
        let mut check = StereoCheck::default();
        let Some(baseline) = &self.baseline else {
            return check;
        };
        let ids = self.graph.stereo_element_ids().collect::<Vec<_>>();
        if ids.is_empty() {
            return check;
        }
        let (mut molecule, compaction) = self.graph.to_molecule();
        let dense = ids
            .iter()
            .map(|id| compaction.stereo_elements[id.index()].expect("a live element"))
            .collect::<Vec<_>>();
        // A center that gained or lost its implicit hydrogen holds it, or a
        // lone pair, where the other stood.
        let trades = self.carrier_trades();
        if !trades.is_empty() {
            let mut editor = molecule.to_editor();
            for (id, element) in trades {
                let local = compaction.stereo_elements[id.index()].expect("a live element");
                let mut dense_element = molecule
                    .stereo_element(local)
                    .expect("a live element")
                    .clone();
                dense_element.kind = match (&dense_element.kind, &element.kind) {
                    (
                        StereoElementKind::Tetrahedral(dense),
                        StereoElementKind::Tetrahedral(draft),
                    ) => {
                        let mut traded = dense.clone();
                        for (held, draft) in traded.carriers.iter_mut().zip(draft.carriers) {
                            if !matches!(draft, StereoCarrier::Atom(_)) {
                                *held = draft;
                            }
                        }
                        StereoElementKind::Tetrahedral(traded)
                    }
                    (kind, _) => kind.clone(),
                };
                if editor.replace_stereo_element(local, dense_element).is_ok() {
                    check.traded.push((id, element));
                }
            }
            // Only stereo changed, so the dense IDs stay.
            molecule = editor.snapshot().0;
        }
        let after = crate::algorithms::stereo_standing(&molecule, &dense);
        let lost = |standing| matches!(standing, Standing::Degenerate | Standing::OutsideValence);
        let mut refused = Vec::new();
        for (&id, standing) in ids.iter().zip(after) {
            match standing {
                Standing::Unrepresentable => check.removed.push(id),
                standing if lost(standing) => refused.push(id),
                _ => {}
            }
        }
        // A refused element goes when it was not refused before.
        let (before_molecule, before_compaction) = baseline.to_molecule();
        let held = refused
            .into_iter()
            .filter_map(|id| {
                let dense = before_compaction
                    .stereo_elements
                    .get(id.index())
                    .copied()??;
                Some((id, dense))
            })
            .collect::<Vec<_>>();
        if !held.is_empty() {
            let dense = held.iter().map(|(_, dense)| *dense).collect::<Vec<_>>();
            let before = crate::algorithms::stereo_standing(&before_molecule, &dense);
            check.removed.extend(
                held.iter()
                    .zip(before)
                    .filter_map(|((id, _), before)| (!lost(before)).then_some(*id)),
            );
        }
        check.removed.sort_unstable();
        check.traded.retain(|(id, _)| !check.removed.contains(id));
        check
    }

    /// Trades the implicit hydrogen and lone pair carriers of each center that
    /// gained or lost its implicit hydrogen since the last check, as
    /// [`Self::prune_ineligible_stereo`] does, so that steps that place
    /// hydrogens meanwhile find them where the stereo puts them.
    pub(crate) fn trade_stereo_carriers(&mut self) {
        if self.baseline.is_none() {
            return;
        }
        for (id, element) in self.carrier_trades() {
            // A trade that leaves the element invalid waits for the check.
            let _ = self.replace_stereo_element(id, element);
        }
    }

    /// The elements whose center traded an implicit hydrogen and a lone
    /// pair, as they hold them now
    /// ([`traded_carrier`](crate::algorithms::traded_carrier)).
    fn carrier_trades(&self) -> Vec<(StereoElementId, StereoElement)> {
        self.graph
            .stereo_elements()
            .filter_map(|(id, element)| {
                let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
                    return None;
                };
                let value = self.graph.atom(stereo.center)?;
                let implicit = match value.hydrogens {
                    ImplicitHydrogens::Fixed(count) => count,
                    ImplicitHydrogens::Inferred => {
                        crate::algorithms::rdkit_inferred_hydrogen_count(
                            &self.graph,
                            stereo.center,
                            value,
                        )
                    }
                };
                let (had, holds) =
                    crate::algorithms::traded_carrier(element, usize::from(implicit))?;
                Some((id, traded(element, had, holds)))
            })
            .collect()
    }

    /// Before `atom` is deleted: at each neighbor it joins by a single bond,
    /// the stereo that names it as a carrier, and names no implicit hydrogen
    /// there yet, names the implicit hydrogen that takes its place instead,
    /// as a substituent deleted from a center leaves a hydrogen in its
    /// place. The check after the edits removes the element when the
    /// neighbor holds no such hydrogen then, or when the hydrogen makes it
    /// degenerate; a second carrier deleted at the same neighbor prunes it.
    pub(super) fn hand_places_to_implicit_hydrogens(&mut self, atom: AtomId) {
        let graph = &self.graph;
        let single = |neighbor: AtomId| {
            graph
                .bond_between(atom, neighbor)
                .and_then(|bond| graph.bond(bond))
                .is_some_and(|bond| bond.order == BondOrder::Single)
        };
        let deleted = StereoCarrier::Atom(atom);
        let replacements = graph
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
        if self.baseline.is_some() || self.graph.stereo_elements().next().is_none() {
            return false;
        }
        self.baseline = Some(Box::new(self.graph.clone()));
        true
    }

    /// Whether `atom`, which was `before`, has another element, isotope,
    /// charge, radical, or implicit-hydrogen count.
    pub(super) fn atom_chemistry_changed(&self, atom: AtomId, before: &Atom) -> bool {
        let Some(after) = self.graph.atom(atom) else {
            return true;
        };
        let implicit = |value: &Atom| match value.hydrogens {
            ImplicitHydrogens::Fixed(count) => count,
            ImplicitHydrogens::Inferred => {
                crate::algorithms::rdkit_inferred_hydrogen_count(&self.graph, atom, value)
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
        atom: AtomId,
        hydrogens: ImplicitHydrogens,
    ) -> Result<(), MoleculeError> {
        self.graph.require_atom(atom)?;
        self.chemistry_changed();
        self.graph.atom_mut(atom).expect("checked atom").hydrogens = hydrogens;
        Ok(())
    }

    fn remove_pruned_stereo(&mut self, removed: Vec<StereoElementId>) {
        for &id in &removed {
            if let Some(element) = self.graph.take_stereo_element(id) {
                self.pruned_values.push(element);
            }
        }
        self.invalidate_cip();
        self.pruned_stereo.extend(removed);
    }
}

impl<L: SlotLiveness> Graph<L> {
    /// Checks `element`, which has or receives ID `id`, completely: its
    /// graph references and the hydrogen declarations its implicit-hydrogen
    /// carriers rely on. Explicit stereo edits and publication use this;
    /// graph-edit pruning checks references alone, because hydrogen
    /// transforms change a carrier and its declaration in separate steps.
    pub(crate) fn validate_stereo_element(
        &self,
        id: StereoElementId,
        element: &StereoElement,
    ) -> Result<(), MoleculeError> {
        self.validate_stereo_element_refs(id, element)?;
        let invalid = |issue| Err(MoleculeError::InvalidStereoReference(issue));
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                let center = stereo.center;
                let carried = stereo
                    .carriers
                    .iter()
                    .filter(|carrier| **carrier == StereoCarrier::ImplicitHydrogen)
                    .count();
                if let Some(hydrogens) = self.carried_implicit_hydrogens(center)? {
                    if usize::from(hydrogens) != carried {
                        return invalid(StereoViolation::ImplicitHydrogenCarrierMismatch {
                            element: id,
                            atom: center,
                            implicit_hydrogens: hydrogens,
                        });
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
    fn carried_implicit_hydrogens(&self, atom: AtomId) -> Result<Option<u8>, MoleculeError> {
        let value = self.require_atom(atom)?;
        Ok(match value.hydrogens() {
            ImplicitHydrogens::Fixed(count) => Some(count),
            ImplicitHydrogens::Inferred => {
                crate::algorithms::rdkit_strict_inferred_hydrogen_count(self, atom, value)
            }
        })
    }

    /// Checks the references of `element`, which has or receives ID `id`,
    /// against the represented graph.
    pub(crate) fn validate_stereo_element_refs(
        &self,
        id: StereoElementId,
        element: &StereoElement,
    ) -> Result<(), MoleculeError> {
        let invalid = |issue| Err(MoleculeError::InvalidStereoReference(issue));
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

    pub(super) fn validate_unique_stereo_focus(
        &self,
        id: StereoElementId,
        element: &StereoElement,
        replacing: Option<StereoElementId>,
    ) -> Result<(), MoleculeError> {
        if let Some((previous, _)) = self.stereo_elements().find(|(stored_id, stored)| {
            Some(*stored_id) != replacing && stored.kind.focus() == element.kind.focus()
        }) {
            return Err(MoleculeError::InvalidStereoReference(
                StereoViolation::DuplicateStereoFocus {
                    element: id,
                    previous,
                },
            ));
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
        [(left, left_inner), (right, right_inner)]: [(AtomId, AtomId); 2],
        focus: Option<BondId>,
        (left_carrier, right_carrier): (StereoCarrier, StereoCarrier),
    ) -> (AtomId, AtomId, StereoCarrier, StereoCarrier, bool) {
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
        endpoint: AtomId,
        inner: AtomId,
        focus: Option<BondId>,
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
        endpoint: AtomId,
        other_endpoint: AtomId,
        axis: BondId,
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
        endpoint: AtomId,
        other_endpoint: AtomId,
        axis: BondId,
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
        endpoint: AtomId,
        other_endpoint: AtomId,
        focus: Option<BondId>,
    ) -> Vec<StereoCarrier> {
        let mut references = self
            .incident_bonds(endpoint)
            .into_iter()
            .flatten()
            .filter_map(|(bond_id, bond)| {
                if Some(bond_id) == focus {
                    return None;
                }
                let atom = bond.other_atom(endpoint);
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

    fn validate_stereo_carriers(&self, carriers: &[StereoCarrier]) -> Result<(), MoleculeError> {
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
        center: AtomId,
        excluded: Option<AtomId>,
        carrier: StereoCarrier,
    ) -> Result<bool, MoleculeError> {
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
pub(crate) fn stereo_violations<L: SlotLiveness>(molecule: &Graph<L>) -> Vec<StereoViolation> {
    let mut issues = Vec::new();
    let mut foci = BTreeMap::new();
    for (element_id, element) in molecule.stereo_elements() {
        if let Some(previous) = foci.insert(element.kind.focus(), element_id) {
            issues.push(StereoViolation::DuplicateStereoFocus {
                element: element_id,
                previous,
            });
            continue;
        }
        if let Err(error) = molecule.validate_stereo_element(element_id, element) {
            issues.push(match error {
                MoleculeError::InvalidStereoReference(issue) => issue,
                MoleculeError::InvalidBondId(bond) => StereoViolation::MissingStereoBond {
                    element: element_id,
                    bond,
                },
                MoleculeError::InvalidAtomId(atom) => StereoViolation::MissingStereoAtom {
                    element: element_id,
                    atom,
                },
                error => unreachable!("stereo references fail only on atoms and bonds: {error}"),
            });
            continue;
        }
        if let Some(group_id) = element.group {
            match molecule.stereo_group(group_id) {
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
    for (group_id, group) in molecule.stereo_groups() {
        if let Err(issue) = validate_stereo_group(molecule, group_id, group) {
            issues.push(issue);
        }
    }
    issues
}

fn validate_stereo_group<L: SlotLiveness>(
    molecule: &Graph<L>,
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
        let element = molecule.stereo_element(element_id).ok_or({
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
pub(crate) fn validate_represented_stereo<L: SlotLiveness>(
    molecule: &Graph<L>,
) -> Result<(), crate::algorithms::StereoValidationError> {
    let issues = stereo_violations(molecule);
    if issues.is_empty() {
        Ok(())
    } else {
        Err(crate::algorithms::StereoValidationError { violations: issues })
    }
}

/// Checks that a group's members are present and unique; `group` names it.
pub(crate) fn validate_group_members(
    group_id: StereoGroupId,
    group: &StereoGroup,
) -> Result<(), MoleculeError> {
    if group.members.is_empty() {
        return Err(MoleculeError::InvalidStereoReference(
            StereoViolation::EmptyStereoGroup { group: group_id },
        ));
    }
    let mut seen = BTreeSet::new();
    for &member in &group.members {
        if !seen.insert(member) {
            return Err(MoleculeError::InvalidStereoReference(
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

fn sorted_atom_pair(left: AtomId, right: AtomId) -> (AtomId, AtomId) {
    if left <= right {
        (left, right)
    } else {
        (right, left)
    }
}

/// What a stereo check changes; see [`MoleculeEditor::prune_ineligible_stereo`].
#[derive(Debug, Default)]
struct StereoCheck {
    traded: Vec<(StereoElementId, StereoElement)>,
    removed: Vec<StereoElementId>,
}

/// `element` with its carrier `had` replaced by `holds`.
fn traded(element: &StereoElement, had: StereoCarrier, holds: StereoCarrier) -> StereoElement {
    let mut element = element.clone();
    if let StereoElementKind::Tetrahedral(stereo) = &mut element.kind {
        if let Some(carrier) = stereo.carriers.iter_mut().find(|carrier| **carrier == had) {
            *carrier = holds;
        }
    }
    element
}

/// Whether `element` relates the ends of a cumulated chain: an allene, or an
/// odd cumulene's double-bond element, whose ends its middle bond does not
/// join. It references neither the chain's other atoms nor its other bonds.
fn spans_chain<L: SlotLiveness>(graph: &Graph<L>, element: &StereoElement) -> bool {
    match &element.kind {
        StereoElementKind::Allene(_) => true,
        StereoElementKind::DoubleBond(stereo) => graph
            .bond(stereo.bond)
            .is_none_or(|bond| !bond.connects(stereo.left, stereo.right)),
        StereoElementKind::Tetrahedral(_) | StereoElementKind::Axis(_) => false,
    }
}
