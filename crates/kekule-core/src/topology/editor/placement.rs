//! Draft edits that builder placement
//! ([`kekule_analysis::build::placement`]) composes: hydrogens made explicit or
//! collapsed into counts, atoms bonded in a hydrogen's place, fused rings,
//! and reads and inversions of stored stereo. Each plans before it changes
//! anything, so a failure leaves the draft as it was.
use crate::diagnostics::EditError;
use std::collections::{BTreeMap, BTreeSet};

use super::fixed_counts::ValenceChanges;
use super::{AtomIndex, BondIndex, TopologyEditor};
use crate::fixed_u32_id::FixedId;
use crate::hydrogens::collapse::{
    removable_hydrogen_in, stereo_hydrogen_bindings, stereo_hydrogen_is_collapsible_in,
    stereo_hydrogen_parents_in,
};
use crate::hydrogens::collapse::{
    AddedHydrogenOrigin, HydrogenCountAdjustment, RemoveHydrogensReport, RemovedHydrogen,
    RetainedHydrogen, RetainedHydrogenReason,
};
use crate::molecule::valence_model::{
    rdkit_inferred_hydrogen_count_in, rdkit_valence_violation_in,
};
use crate::topology::EditMap;
use crate::{
    molecule::{Atom, BondOrder, Element, ImplicitHydrogens},
    stereo::{DoubleBondOrientation, StereoCarrier, StereoElementKind, TetrahedralOrientation},
};

/// The specified tetrahedral stereo stored at a center.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[doc(hidden)]
pub struct StoredCenter {
    #[doc(hidden)]
    pub carriers: [StereoCarrier; 4],
    #[doc(hidden)]
    pub orientation: TetrahedralOrientation,
}

/// One atom of the bond a ring fuses onto, in a [`FusionPlan`].
#[derive(Debug, Clone, PartialEq, Eq)]
#[doc(hidden)]
pub struct FusionEndPlan {
    #[doc(hidden)]
    pub atom: AtomIndex,
    /// The explicit hydrogen whose stereo place the atom's new ring bond
    /// takes and which is deleted; `None` takes an implicit hydrogen's.
    #[doc(hidden)]
    pub replaced: Option<AtomIndex>,
    /// Further explicit hydrogens the atom gives up.
    #[doc(hidden)]
    pub removed: Vec<AtomIndex>,
}

/// The edit [`TopologyEditor::fuse_ring`] applies.
#[derive(Debug, Clone, PartialEq)]
#[doc(hidden)]
pub struct FusionPlan {
    /// The atoms of the shared bond.
    #[doc(hidden)]
    pub ends: [FusionEndPlan; 2],
    /// The shared bond and its order afterwards.
    #[doc(hidden)]
    pub shared: BondIndex,
    #[doc(hidden)]
    pub shared_order: BondOrder,
    /// The new atoms.
    #[doc(hidden)]
    pub atoms: Vec<Atom>,
    /// The new bonds, between indices into `atoms`; `atoms.len() + i` names
    /// end `i`, which has exactly one new bond.
    #[doc(hidden)]
    pub bonds: Vec<(usize, usize, BondOrder)>,
}

/// Why a hydrogen edit of a draft failed.
#[derive(Debug, Clone, PartialEq)]
#[doc(hidden)]
pub enum DraftHydrogenError {
    /// An index is invalid or the draft rejected an edit.
    Topology(EditError),
    /// The atom's represented stereo cannot follow its hydrogens.
    Stereo(AtomIndex),
    /// The atom's implicit count would overflow.
    Overflow(AtomIndex, usize),
}

impl TopologyEditor {
    /// The implicit hydrogens `atom` would make explicit, with their origin:
    /// its fixed count, or the valence model's inference on the draft graph,
    /// which needs no installed perception.
    #[doc(hidden)]
    pub fn materializable_hydrogens(
        &self,
        atom: AtomIndex,
    ) -> Result<(usize, AddedHydrogenOrigin), EditError> {
        let value = self.require_atom(atom)?;
        Ok(match value.hydrogens {
            ImplicitHydrogens::Fixed(count) => (usize::from(count), AddedHydrogenOrigin::Fixed),
            ImplicitHydrogens::Inferred => (
                usize::from(rdkit_inferred_hydrogen_count_in(&self.graph, atom, value)),
                AddedHydrogenOrigin::Inferred,
            ),
        })
    }

    /// Whether `atom`'s represented valence breaks the valence model's
    /// strict rules.
    #[doc(hidden)]
    pub fn exceeds_valence(&self, atom: AtomIndex) -> Result<bool, EditError> {
        let value = self.require_atom(atom)?;
        Ok(rdkit_valence_violation_in(&self.graph, atom, value).is_some())
    }

    /// Whether `atom` owes hydrogens: a fixed count that an edit gave more
    /// bond valence than its element allows.
    #[doc(hidden)]
    pub fn owes_hydrogens(&self, atom: AtomIndex) -> bool {
        self.hydrogen_deficits.contains_key(&atom)
    }

    /// Checks that making `count` hydrogens of `atom` explicit keeps its
    /// represented stereo complete: an implicit-hydrogen carrier needs
    /// exactly one new hydrogen, and an axis cannot name one.
    #[doc(hidden)]
    pub fn check_hydrogen_stereo(
        &self,
        atom: AtomIndex,
        count: usize,
    ) -> Result<(), DraftHydrogenError> {
        self.require_atom(atom)
            .map_err(DraftHydrogenError::Topology)?;
        for (_, value) in self.stereo_elements() {
            let implicit = match &value.kind {
                StereoElementKind::Tetrahedral(stereo) if stereo.center == atom => stereo
                    .carriers
                    .iter()
                    .filter(|carrier| matches!(carrier, StereoCarrier::ImplicitHydrogen))
                    .count(),
                kind @ (StereoElementKind::DoubleBond(_) | StereoElementKind::Allene(_)) => kind
                    .end_carriers()
                    .into_iter()
                    .flatten()
                    .filter(|(end, carrier)| {
                        *end == atom && *carrier == StereoCarrier::ImplicitHydrogen
                    })
                    .count(),
                StereoElementKind::Axis(stereo)
                    if count > 0
                        && stereo.carriers.contains(&StereoCarrier::ImplicitHydrogen)
                        && self
                            .bond(stereo.axis)
                            .is_some_and(|bond| bond.a() == atom || bond.b() == atom) =>
                {
                    return Err(DraftHydrogenError::Stereo(atom));
                }
                _ => 0,
            };
            if implicit > 1 || (implicit == 1 && count > 0 && count != 1) {
                return Err(DraftHydrogenError::Stereo(atom));
            }
        }
        Ok(())
    }

    /// Adds `count` hydrogens bonded to `parent`, naming them in its
    /// implicit-hydrogen stereo carriers, and zeroes a fixed count. The
    /// caller has checked [`Self::check_hydrogen_stereo`].
    #[doc(hidden)]
    pub fn materialize_hydrogens(
        &mut self,
        parent: AtomIndex,
        count: usize,
        origin: AddedHydrogenOrigin,
    ) -> Result<Vec<(AtomIndex, BondIndex)>, EditError> {
        self.require_atom(parent)?;
        if count == 0 {
            return Ok(Vec::new());
        }
        self.check_room(count, count)?;
        let hydrogen = Element::from_atomic_number(1).expect("hydrogen is an element");
        let mut added = Vec::with_capacity(count);
        for _ in 0..count {
            let atom = self.add_atom(Atom::new(hydrogen))?;
            // The parent's stereo lists an implicit hydrogen until the carrier
            // is renamed below, so insert without pruning.
            let bond = self.add_bond_unpruned(parent, atom, BondOrder::Single)?;
            added.push((atom, bond));
        }
        if origin == AddedHydrogenOrigin::Fixed {
            self.declare_transformed_hydrogens(parent, ImplicitHydrogens::Fixed(0))?;
        }
        let by_parent = BTreeMap::from([(parent, added.iter().map(|(atom, _)| *atom).collect())]);
        self.materialize_hydrogen_carriers(&by_parent)?;
        Ok(added)
    }

    /// Bonds a new atom to `parent`. With `replaced`, an explicit hydrogen of
    /// the parent, the new atom takes that hydrogen's place in represented
    /// stereo and the hydrogen is deleted; otherwise a single bond takes the
    /// place of an implicit hydrogen there. The explicit hydrogens of the
    /// parent in `removed`, which a multiple bond takes, are deleted too.
    /// The parent's fixed count follows the bonds as edits make it follow.
    #[doc(hidden)]
    pub fn attach_in_place(
        &mut self,
        parent: AtomIndex,
        atom: Atom,
        order: BondOrder,
        replaced: Option<AtomIndex>,
        removed: &[AtomIndex],
    ) -> Result<(AtomIndex, BondIndex), EditError> {
        self.require_atom(parent)?;
        let mut changes = ValenceChanges::default();
        changes.change(parent, None, Some(order));
        for &hydrogen in replaced.iter().chain(removed) {
            let bond = self
                .require_bond_between(parent, hydrogen)?
                .ok_or_else(|| EditError::missing_atom(hydrogen))?;
            let bond = self.require_bond(bond)?.order;
            changes.change(parent, Some(bond), None);
        }
        let counts = self.fixed_counts_after(&changes)?;
        self.check_room(1, 1)?;
        let atom = self.add_atom(atom)?;
        let bond = self.bond_in_place_of_hydrogen(parent, atom, order, replaced)?;
        for &hydrogen in replaced.iter().chain(removed) {
            self.remove_atom(hydrogen)?;
        }
        self.set_fixed_counts(counts)?;
        Ok((atom, bond))
    }

    /// Bonds `parent` to `atom`. A single bond takes the place of
    /// `replaced`, an explicit hydrogen of the parent about to be deleted,
    /// or else of an implicit hydrogen, or else of a lone pair, in the
    /// parent's represented stereo; another order prunes the stereo it
    /// invalidates. It settles no counts.
    fn bond_in_place_of_hydrogen(
        &mut self,
        parent: AtomIndex,
        atom: AtomIndex,
        order: BondOrder,
        replaced: Option<AtomIndex>,
    ) -> Result<BondIndex, EditError> {
        if order != BondOrder::Single {
            return self.add_bond_replacing_implicit_hydrogens(parent, atom, order);
        }
        self.add_single_bond_in_place(parent, atom, replaced)
    }

    /// Checks that `atom` can give up its implicit hydrogens for `added`
    /// explicit ones: its represented stereo names an implicit hydrogen only
    /// when exactly one is added to take its place.
    #[doc(hidden)]
    pub fn check_settled_stereo(
        &self,
        atom: AtomIndex,
        added: usize,
    ) -> Result<(), DraftHydrogenError> {
        self.check_hydrogen_stereo(atom, added)?;
        if added > 0 {
            return Ok(());
        }
        let names_implicit = self.stereo_elements().any(|(_, value)| match &value.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                stereo.center == atom && stereo.carriers.contains(&StereoCarrier::ImplicitHydrogen)
            }
            kind @ (StereoElementKind::DoubleBond(_) | StereoElementKind::Allene(_)) => kind
                .end_carriers()
                .into_iter()
                .flatten()
                .any(|(end, carrier)| end == atom && carrier == StereoCarrier::ImplicitHydrogen),
            StereoElementKind::Axis(_) => false,
        });
        if names_implicit {
            return Err(DraftHydrogenError::Stereo(atom));
        }
        Ok(())
    }

    /// Gives `atom` the explicit hydrogens settling planned: deletes the
    /// hydrogens in `removed`, handing a lone pair the stereo place of the
    /// one hydrogen that goes when none comes, adds `added` new ones bonded
    /// to it, which take the place of implicit hydrogens in its stereo, and
    /// leaves it no implicit hydrogen: its count stays inferred when
    /// inference gives none and is fixed at zero otherwise, and it owes
    /// none. Returns the new hydrogens. The caller has checked
    /// [`Self::check_settled_stereo`].
    #[doc(hidden)]
    pub fn settle_hydrogens(
        &mut self,
        atom: AtomIndex,
        removed: &[AtomIndex],
        added: usize,
    ) -> Result<Vec<AtomIndex>, EditError> {
        if let ([hydrogen], 0) = (removed, added) {
            self.hand_carrier_to_lone_pair(atom, *hydrogen)?;
        }
        for &hydrogen in removed {
            self.remove_atom(hydrogen)?;
        }
        let origin = match self.require_atom(atom)?.hydrogens {
            ImplicitHydrogens::Fixed(_) => AddedHydrogenOrigin::Fixed,
            ImplicitHydrogens::Inferred => AddedHydrogenOrigin::Inferred,
        };
        let new = self
            .materialize_hydrogens(atom, added, origin)?
            .into_iter()
            .map(|(hydrogen, _)| hydrogen)
            .collect();
        let (implicit, _) = self.materializable_hydrogens(atom)?;
        let fixed = origin == AddedHydrogenOrigin::Fixed || implicit > 0;
        if fixed && self.require_atom(atom)?.hydrogens != ImplicitHydrogens::Fixed(0) {
            self.declare_transformed_hydrogens(atom, ImplicitHydrogens::Fixed(0))?;
        }
        self.hydrogen_deficits.remove(&atom);
        self.hydrogen_credits.remove(&atom);
        Ok(new)
    }

    /// Before `hydrogen`, bonded to `atom`, is deleted with no hydrogen in
    /// its place: a lone pair takes its place among the carriers of `atom`'s
    /// stereo, as it does when an implicit hydrogen goes. The stereo check
    /// judges whether that lone pair makes a center.
    #[doc(hidden)]
    pub fn hand_carrier_to_lone_pair(
        &mut self,
        atom: AtomIndex,
        hydrogen: AtomIndex,
    ) -> Result<(), EditError> {
        self.require_atom(atom)?;
        self.require_atom(hydrogen)?;
        let elements = self
            .stereo_elements()
            .filter_map(|(id, element)| match &element.kind {
                StereoElementKind::Tetrahedral(stereo)
                    if stereo.center == atom
                        && stereo.carriers.contains(&StereoCarrier::Atom(hydrogen))
                        && !stereo.carriers.contains(&StereoCarrier::ImplicitLonePair) =>
                {
                    let mut element = element.clone();
                    if let StereoElementKind::Tetrahedral(stereo) = &mut element.kind {
                        for carrier in &mut stereo.carriers {
                            if *carrier == StereoCarrier::Atom(hydrogen) {
                                *carrier = StereoCarrier::ImplicitLonePair;
                            }
                        }
                    }
                    Some((id, element))
                }
                _ => None,
            })
            .collect::<Vec<_>>();
        // The hydrogen goes next, so the element is complete again before
        // any other edit can prune it.
        for (id, element) in elements {
            self.set_stereo_element_unchecked(id, element);
        }
        Ok(())
    }

    /// Fuses new ring atoms onto the bond `plan.shared`: adds `plan.atoms`,
    /// bonds them as `plan.bonds` lists, gives the shared bond
    /// `plan.shared_order`, and deletes each end's replaced and removed
    /// explicit hydrogens. An end's one new bond takes the replaced
    /// hydrogen's place in represented stereo, or an implicit hydrogen's
    /// without one; stereo of the shared bond is dropped, as the ring fixes
    /// it, and listed in [`Self::pruned_stereo`]; fixed counts follow the
    /// whole edit, at the ends even when the draft added them. Returns the new atoms in plan order. The caller has
    /// checked the plan, so nothing changes on error.
    #[doc(hidden)]
    pub fn fuse_ring(&mut self, plan: &FusionPlan) -> Result<Vec<AtomIndex>, EditError> {
        let shared = self.require_bond(plan.shared)?.clone();
        let count = plan.atoms.len();
        let end_of = |index: usize| index.checked_sub(count);
        let mut changes = ValenceChanges::default();
        for &(a, b, order) in &plan.bonds {
            for end in [a, b].into_iter().filter_map(end_of) {
                changes.change(plan.ends[end].atom, None, Some(order));
            }
        }
        if shared.order != plan.shared_order {
            changes.bond(
                [shared.a(), shared.b()],
                Some(shared.order),
                Some(plan.shared_order),
            );
        }
        for end in &plan.ends {
            for &hydrogen in end.replaced.iter().chain(&end.removed) {
                let bond = self
                    .require_bond_between(end.atom, hydrogen)?
                    .ok_or_else(|| EditError::missing_atom(hydrogen))?;
                changes.change(end.atom, Some(self.require_bond(bond)?.order), None);
            }
        }
        // The ring takes the ends' hydrogens, so their counts follow even at
        // ends the draft added.
        let ends = plan.ends.iter().map(|end| end.atom).collect::<Vec<_>>();
        let counts = self.fixed_counts_settling(&changes, &ends)?;
        self.check_room(count, plan.bonds.len())?;
        let mut atoms = Vec::with_capacity(count);
        for atom in &plan.atoms {
            atoms.push(self.add_atom(atom.clone())?);
        }
        // The ring fixes the configuration of the double bond it shares, so
        // the bond's stereo is dropped and reported as pruned.
        let fixed = self
            .stereo_elements()
            .filter(|(_, element)| {
                matches!(&element.kind, StereoElementKind::DoubleBond(stereo) if stereo.bond == plan.shared)
            })
            .map(|(id, _)| id)
            .collect::<Vec<_>>();
        if !fixed.is_empty() {
            self.remove_pruned_stereo(fixed);
        }
        for &(a, b, order) in &plan.bonds {
            if end_of(a).is_none() && end_of(b).is_none() {
                // The fragment's counts already describe its own bonds.
                self.add_bond_unpruned(atoms[a], atoms[b], order)?;
            }
        }
        // Each end's hydrogens go as soon as its ring bond is in, so no edit
        // sees the end over its valence and prunes its stereo.
        for (end, plan_end) in plan.ends.iter().enumerate() {
            let &(a, b, order) = plan
                .bonds
                .iter()
                .find(|(a, b, _)| end_of(*a) == Some(end) || end_of(*b) == Some(end))
                .expect("each end has one new bond");
            let new = atoms[a.min(b)];
            self.bond_in_place_of_hydrogen(plan_end.atom, new, order, plan_end.replaced)?;
            for &hydrogen in plan_end.replaced.iter().chain(&plan_end.removed) {
                self.remove_atom(hydrogen)?;
            }
        }
        if shared.order != plan.shared_order {
            self.set_order_unsettled(plan.shared, plan.shared_order)?;
        }
        self.set_fixed_counts(counts)?;
        Ok(atoms)
    }

    /// Whether the represented configuration of the double bond `bond` puts
    /// the bonds that take a hydrogen's place at its two atoms on opposite
    /// sides; `None` when the bond has no specified configuration.
    #[doc(hidden)]
    pub fn hydrogen_places_opposite(&self, bond: BondIndex) -> Result<Option<bool>, EditError> {
        self.require_bond(bond)?;
        let is_hydrogen = |carrier: StereoCarrier| match carrier {
            StereoCarrier::ImplicitHydrogen => true,
            StereoCarrier::Atom(atom) => self
                .atom(atom)
                .is_some_and(|atom| atom.element.atomic_number() == 1),
            _ => false,
        };
        for (_, element) in self.stereo_elements() {
            let StereoElementKind::DoubleBond(stereo) = &element.kind else {
                continue;
            };
            if stereo.bond != bond {
                continue;
            }
            let Some(orientation) = stereo.orientation else {
                return Ok(None);
            };
            // A carrier other than a hydrogen stands opposite the hydrogen's
            // place at its atom.
            let flipped = is_hydrogen(stereo.left_carrier) != is_hydrogen(stereo.right_carrier);
            let opposite = orientation == DoubleBondOrientation::Opposite;
            return Ok(Some(opposite != flipped));
        }
        Ok(None)
    }

    /// Inverts the stereo stored at `focus`, keeping its group: the
    /// tetrahedral element of an atom, or the double-bond element of a bond.
    /// Returns whether there was one; an explicitly unknown configuration
    /// stays unknown.
    #[doc(hidden)]
    pub fn invert_stored_stereo(
        &mut self,
        focus: Result<AtomIndex, BondIndex>,
    ) -> Result<bool, EditError> {
        match focus {
            Ok(atom) => self.require_atom(atom).map(drop)?,
            Err(bond) => self.require_bond(bond).map(drop)?,
        }
        let found = self
            .stereo_elements()
            .find_map(|(id, element)| match (&element.kind, focus) {
                (StereoElementKind::Tetrahedral(stereo), Ok(atom)) if stereo.center == atom => {
                    Some((id, element.inverted()))
                }
                (StereoElementKind::DoubleBond(stereo), Err(bond)) if stereo.bond == bond => {
                    Some((id, element.inverted()))
                }
                _ => None,
            });
        let Some((id, inverted)) = found else {
            return Ok(false);
        };
        self.replace_stereo_element(id, inverted)?;
        Ok(true)
    }

    /// The specified tetrahedral stereo stored at `atom`; `None` when it has
    /// none or its configuration is unknown.
    #[doc(hidden)]
    pub fn stored_center(&self, atom: AtomIndex) -> Result<Option<StoredCenter>, EditError> {
        self.require_atom(atom)?;
        for (_, element) in self.stereo_elements() {
            let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
                continue;
            };
            if stereo.center != atom {
                continue;
            }
            return Ok(stereo.orientation.map(|orientation| StoredCenter {
                carriers: stereo.carriers,
                orientation,
            }));
        }
        Ok(None)
    }

    /// Collapses the ordinary explicit hydrogens bonded to each parent into
    /// its implicit count, as [`hydrogens::remove_hydrogens`] does, and
    /// reports one entry per parent in input order, leaving out selected
    /// hydrogens that the collapse deletes. `annotated` tells, from a
    /// hydrogen and its bond, whether the caller holds annotations on either
    /// that the draft does not see; such hydrogens are kept. The report's
    /// map is from draft indices to draft indices. Nothing changes on error.
    ///
    /// [`hydrogens::remove_hydrogens`]: crate::topology::hydrogens::remove_hydrogens
    #[doc(hidden)]
    pub fn collapse_hydrogens(
        &mut self,
        parents: &[AtomIndex],
        annotated: impl Fn(AtomIndex, BondIndex) -> Option<RetainedHydrogenReason>,
    ) -> Result<RemoveHydrogensReport, DraftHydrogenError> {
        struct Entry {
            parent: AtomIndex,
            removable: Vec<AtomIndex>,
            retained: Vec<(AtomIndex, RetainedHydrogenReason)>,
        }
        let mut entries = Vec::new();
        let mut seen = BTreeSet::new();
        for &parent in parents {
            self.require_atom(parent)
                .map_err(DraftHydrogenError::Topology)?;
            if seen.insert(parent) {
                entries.push(Entry {
                    parent,
                    removable: Vec::new(),
                    retained: Vec::new(),
                });
            }
        }
        let mut candidates = BTreeSet::new();
        for entry in &mut entries {
            for hydrogen in self
                .require_neighbors(entry.parent)
                .map_err(DraftHydrogenError::Topology)?
            {
                let atom = self.atom(hydrogen).expect("neighbors are live");
                if atom.element.atomic_number() != 1 {
                    continue;
                }
                let outcome = removable_hydrogen_in(&self.graph, &self.properties, hydrogen, atom)
                    .map_err(DraftHydrogenError::Topology)?
                    .and_then(|(_, bond)| annotated(hydrogen, bond).map_or(Ok(()), Err));
                match outcome {
                    Ok(()) => {
                        candidates.insert(hydrogen);
                        entry.removable.push(hydrogen);
                    }
                    Err(reason) => entry.retained.push((hydrogen, reason)),
                }
            }
        }
        let mut removable = BTreeSet::new();
        for entry in &mut entries {
            let mut kept = Vec::new();
            for &hydrogen in &entry.removable {
                if stereo_hydrogen_is_collapsible_in(
                    &self.graph,
                    // The draft has no perception; infer counts as
                    // materialization does.
                    &|atom| {
                        self.materializable_hydrogens(atom)
                            .ok()
                            .map(|(count, _)| count)
                    },
                    hydrogen,
                    entry.parent,
                    &candidates,
                ) {
                    removable.insert(hydrogen);
                    kept.push(hydrogen);
                } else {
                    entry
                        .retained
                        .push((hydrogen, RetainedHydrogenReason::UnsupportedStereoRole));
                }
            }
            entry.removable = kept;
            entry.retained.sort_by_key(|(hydrogen, _)| *hydrogen);
        }
        let mut totals = BTreeMap::new();
        let mut by_parent = BTreeMap::new();
        for entry in entries.iter().filter(|entry| !entry.removable.is_empty()) {
            let (implicit, _) = self
                .materializable_hydrogens(entry.parent)
                .map_err(DraftHydrogenError::Topology)?;
            let total = implicit + entry.removable.len();
            if u8::try_from(total).is_err() {
                return Err(DraftHydrogenError::Overflow(entry.parent, total));
            }
            totals.insert(entry.parent, total);
            by_parent.insert(entry.parent, entry.removable.clone());
        }
        let fixed = stereo_hydrogen_parents_in(&self.graph, &removable);
        let bindings = stereo_hydrogen_bindings(&self.graph, &removable);

        let mut atoms = (0..self.atom_rows())
            .map(|slot| {
                let atom = AtomIndex::from_index(slot);
                self.atom(atom).map(|_| atom)
            })
            .collect::<Vec<_>>();
        let mut bonds = (0..self.bond_rows())
            .map(|slot| {
                let bond = BondIndex::from_index(slot);
                self.bond(bond).map(|_| bond)
            })
            .collect::<Vec<_>>();
        for &hydrogen in &removable {
            self.collapse_stereo_hydrogen_carrier(
                hydrogen,
                bindings.get(&hydrogen).map(Vec::as_slice).unwrap_or(&[]),
            )
            .map_err(|_| DraftHydrogenError::Stereo(hydrogen))?;
            for (bond, _) in self
                .require_incident_bonds(hydrogen)
                .map_err(DraftHydrogenError::Topology)?
            {
                bonds[bond.index()] = None;
            }
            atoms[hydrogen.index()] = None;
            self.remove_atom(hydrogen)
                .map_err(DraftHydrogenError::Topology)?;
        }
        let adjustments = self
            .assign_collapsed_hydrogen_counts(&totals, &fixed)
            .expect("planned counts fit and name live parents")
            .into_iter()
            .map(|adjustment| (adjustment.parent, adjustment))
            .collect::<BTreeMap<_, _>>();
        let mut report = RemoveHydrogensReport {
            removed: Vec::new(),
            retained: Vec::new(),
            adjustments: Vec::new(),
            edit_map: EditMap::new(atoms, bonds, self.atom_rows(), self.atom_rows()),
        };
        // A selected hydrogen collapsed into its selected parent is reported
        // under that parent only.
        for entry in entries {
            if removable.contains(&entry.parent) {
                continue;
            }
            report
                .removed
                .extend(entry.removable.iter().map(|&hydrogen| RemovedHydrogen {
                    hydrogen,
                    parent: entry.parent,
                }));
            report.retained.extend(
                entry
                    .retained
                    .into_iter()
                    .map(|(hydrogen, reason)| RetainedHydrogen { hydrogen, reason }),
            );
            report
                .adjustments
                .extend(
                    adjustments
                        .get(&entry.parent)
                        .map(|adjustment| HydrogenCountAdjustment {
                            parent: entry.parent,
                            explicit_hydrogens: adjustment.explicit_hydrogens,
                            implicit_hydrogens: adjustment.implicit_hydrogens,
                            hydrogens: adjustment.hydrogens,
                        }),
                );
        }
        Ok(report)
    }
}
