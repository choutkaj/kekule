//! [`MoleculeEditor`], the draft that owns every structural change to a
//! molecule.
//!
//! The draft graph may be empty, disconnected, or hold deleted slots.
//! Structural edits invalidate perception and clear owner properties while
//! keeping annotations on surviving atoms and bonds; property edits leave
//! perception intact. Graph edits prune the represented stereo they
//! invalidate and record it ([`MoleculeEditor::pruned_stereo_elements`]);
//! stereo that chemistry edits made non-stereogenic is pruned when the draft
//! is checked ([`MoleculeEditor::prune_ineligible_stereo`]).
//! Publication validates the draft and renumbers it densely.
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::ops::{Deref, DerefMut};

use crate::failure::Countable;
use crate::fixed_u32_id::checked_id;
use crate::molecule::{MoleculeProperties, MoleculePropertiesMut};
use crate::properties::LiveRows;

use super::*;

mod pnictogens;
mod stereo;
mod storage;

pub use pnictogens::RepeatedSeparation;
pub(crate) use stereo::{stereo_violations, validate_represented_stereo};

/// Transactional construction and structural editing state.
///
/// The working graph may be empty, disconnected, or chemically incomplete.
/// [`Self::finish`] validates graph references, connectedness, stereochemistry,
/// and canonical represented chemistry before publishing a [`Molecule`]. A
/// failed finish returns structured errors and publishes nothing.
/// Use [`Self::try_finish`] when a failed draft must remain available for repair.
///
/// | Task | Operations |
/// | --- | --- |
/// | Start | [`Self::new`], [`Molecule::to_editor`], [`Molecule::into_editor`] |
/// | Inspect | [`Self::atoms`], [`Self::bonds`], [`Self::neighbors`] and the other graph reads it shares with [`Molecule`], [`Self::connected_components`] |
/// | Change graph | [`Self::add_atom`], [`Self::add_bond`], [`Self::replace_atom`], [`Self::replace_bond`], [`Self::delete_atoms`], [`Self::retain_atoms`] |
/// | Combine fragments | [`Self::append_molecule`] with returned ID mappings |
/// | Annotate | [`Self::properties_mut`] (rows are draft atom and bond slots) |
/// | Edit stereo | [`Self::add_stereo_element`], [`Self::replace_stereo_element`], [`Self::replace_stereo_group`] |
///
/// Draft atom and bond IDs remain stable until [`Self::clear`]; iteration
/// skips deleted slots. Publication renumbers every ID space densely, so a
/// published [`Molecule`] never contains deleted slots;
/// [`Self::finish_with_correspondence`] maps draft IDs to published IDs.
///
/// An unfinished editor cannot be passed to algorithms requiring a published molecule:
/// ```compile_fail
/// use kekule::molecule::{Molecule, MoleculeEditor};
/// fn published(editor: &MoleculeEditor) -> &Molecule { editor }
/// ```
///
/// # Example
///
/// ```
/// use kekule::molecule::{Atom, BondOrder, Element, MoleculeEditor};
///
/// let mut editor = MoleculeEditor::new();
/// let carbon = editor.add_atom(Atom::new(Element::from_symbol("C").unwrap()))?;
/// let oxygen = editor.add_atom(Atom::new(Element::from_symbol("O").unwrap()))?;
/// editor.add_bond(carbon, oxygen, BondOrder::Single)?;
/// let molecule = editor.finish()?;
///
/// assert_eq!(molecule.atom_count(), 2);
/// assert_eq!(molecule.bond_count(), 1);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct MoleculeEditor {
    pub(super) graph: DraftGraph,
    perception: Perception,
    properties: MoleculeProperties,
    /// Stereo elements that structural edits removed, in removal order.
    pruned_stereo: Vec<StereoElementId>,
    /// The removed elements of [`Self::pruned_stereo`], in the same order.
    pruned_values: Vec<StereoElement>,
    /// The graph before the first chemistry edit since stored stereo was last
    /// checked, when it held stereo: what the check compares against.
    baseline: Option<Box<DraftGraph>>,
}

impl Default for MoleculeEditor {
    fn default() -> Self {
        Self {
            graph: DraftGraph::default(),
            perception: Perception::default(),
            properties: MoleculeProperties::new(0, 0),
            pruned_stereo: Vec::new(),
            pruned_values: Vec::new(),
            baseline: None,
        }
    }
}

impl Molecule {
    /// Starts a detached transaction from this published molecule.
    pub fn to_editor(&self) -> MoleculeEditor {
        self.clone().into_editor()
    }

    /// Moves this molecule into an editor whose draft IDs equal its IDs,
    /// without cloning its atoms, bonds, or properties.
    pub fn into_editor(self) -> MoleculeEditor {
        MoleculeEditor {
            graph: self.graph.into_draft(),
            perception: self.perception,
            properties: self.properties,
            pruned_stereo: Vec::new(),
            pruned_values: Vec::new(),
            baseline: None,
        }
    }
}

/// Mutable access to one live atom of a draft, from
/// [`MoleculeEditor::atom_mut`].
///
/// Read the atom through `Deref`. Change one field with a setter, or replace
/// the whole atom through `DerefMut` (`*guard = atom`). Each setter call and
/// each `DerefMut` borrow clears installed perception and owner properties
/// at once, even when the value is unchanged; borrowing or reading the guard
/// clears nothing. Use [`MoleculeEditor::replace_atom`] to keep cached state
/// for an identical replacement. A changed element, isotope, charge, radical
/// or implicit-hydrogen count rechecks stored stereo when the draft is
/// checked ([`MoleculeEditor::prune_ineligible_stereo`]).
pub struct AtomMut<'a> {
    editor: &'a mut MoleculeEditor,
    id: AtomIndex,
    /// The atom before the first mutable borrow.
    before: Option<Atom>,
    /// Whether the first mutable borrow took the stereo baseline.
    took_baseline: bool,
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

impl DerefMut for AtomMut<'_> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        if self.before.is_none() {
            self.before = self.editor.graph.atom(self.id).cloned();
            self.took_baseline = self.editor.take_stereo_baseline();
        }
        self.editor.chemistry_changed();
        self.editor
            .graph
            .atom_mut(self.id)
            .expect("validated atom must remain live while borrowed")
    }
}

impl Drop for AtomMut<'_> {
    fn drop(&mut self) {
        if let Some(before) = self.before.take() {
            if self.took_baseline && !self.editor.atom_chemistry_changed(self.id, &before) {
                self.editor.baseline = None;
            }
        }
    }
}

impl AtomMut<'_> {
    /// Changes the element.
    pub fn set_element(&mut self, element: Element) {
        self.element = element;
    }

    /// Changes the mass number, or natural abundance for `None`.
    pub fn set_isotope(&mut self, isotope: Option<NonZeroU16>) {
        self.isotope = isotope;
    }

    /// Changes the formal charge.
    pub fn set_formal_charge(&mut self, formal_charge: i8) {
        self.formal_charge = formal_charge;
    }

    /// Changes the radical electrons, or removes them for `None`.
    pub fn set_radical(&mut self, radical: Option<AtomRadical>) {
        self.radical = radical;
    }

    /// Changes the implicit-hydrogen declaration.
    pub fn set_hydrogens(&mut self, hydrogens: ImplicitHydrogens) {
        self.hydrogens = hydrogens;
    }

    /// Changes the reaction atom map, or removes it for `None`.
    pub fn set_atom_map(&mut self, atom_map: Option<NonZeroU32>) {
        self.atom_map = atom_map;
    }
}

/// Order-only mutable access to one live bond of a draft, from
/// [`MoleculeEditor::bond_mut`].
///
/// Endpoints stay fixed so adjacency remains consistent; read the bond
/// through `Deref` and change its order with [`BondMut::set_order`].
pub struct BondMut<'a> {
    editor: &'a mut MoleculeEditor,
    id: BondIndex,
}

impl fmt::Debug for BondMut<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("BondMut")
            .field("id", &self.id)
            .field("bond", &**self)
            .finish_non_exhaustive()
    }
}

impl Deref for BondMut<'_> {
    type Target = Bond;

    fn deref(&self) -> &Self::Target {
        self.editor
            .graph
            .bond(self.id)
            .expect("validated bond must remain live while borrowed")
    }
}

impl BondMut<'_> {
    /// Changes represented order without exposing mutable bond endpoints.
    /// Use [`MoleculeEditor::set_bond_endpoints`] to maintain adjacency when rewiring.
    /// A changed order removes stereo assertions focused on this bond, and
    /// cumulene and allene assertions whose chain it breaks or lengthens,
    /// including their relation-group memberships, and records them as
    /// pruned; other stored stereo is rechecked when the draft is checked
    /// ([`MoleculeEditor::prune_ineligible_stereo`]). Assigning the current
    /// order is a no-op.
    pub fn set_order(&mut self, order: BondOrder) {
        if self.order == order {
            return;
        }
        self.editor.take_stereo_baseline();
        self.editor.chemistry_changed();
        let bond = self
            .editor
            .graph
            .bond_mut(self.id)
            .expect("validated bond must remain live while borrowed");
        bond.order = order;
        self.editor.prune_stereo_for_bond(self.id);
        self.editor.prune_invalid_cumulenes();
    }
}

impl MoleculeEditor {
    /// An empty draft with no atoms, perception, or properties.
    pub fn new() -> Self {
        Self::default()
    }

    /// The draft graph.
    pub(crate) fn graph(&self) -> &DraftGraph {
        &self.graph
    }

    /// Draft annotations; rows are draft atom and bond slots.
    pub fn properties(&self) -> &MoleculeProperties {
        &self.properties
    }

    /// Length-preserving mutable access to draft annotations. Rows are draft
    /// slots, so they follow draft IDs; rows of deleted atoms and bonds accept
    /// only missing values and are dropped at publication.
    pub fn properties_mut(&mut self) -> MoleculePropertiesMut<'_> {
        MoleculePropertiesMut::new(
            &mut self.properties,
            LiveRows::Slots(&self.graph.atoms),
            LiveRows::Slots(&self.graph.bonds),
        )
    }

    /// Whole-table access for interpreters and topology edits that assemble
    /// draft annotations from another owner's rows.
    pub(crate) fn properties_storage_mut(&mut self) -> &mut MoleculeProperties {
        &mut self.properties
    }

    /// The draft's installed perception. Chemical edits clear it.
    pub fn perception(&self) -> &Perception {
        &self.perception
    }

    /// See [`Molecule::explicit_hydrogens`].
    pub fn explicit_hydrogens(&self, atom: AtomIndex) -> Option<usize> {
        explicit_hydrogen_count(&self.graph, atom)
    }

    /// See [`Molecule::implicit_hydrogens`]. Chemical edits invalidate inference.
    pub fn implicit_hydrogens(&self, atom: AtomIndex) -> Option<usize> {
        implicit_hydrogen_count(&self.graph, &self.perception, atom)
    }

    /// See [`Molecule::total_hydrogens`].
    pub fn total_hydrogens(&self, atom: AtomIndex) -> Option<usize> {
        Some(self.explicit_hydrogens(atom)? + self.implicit_hydrogens(atom)?)
    }

    /// Removes all installed perception without changing represented chemistry.
    pub fn clear_perception(&mut self) {
        self.perception = Perception::default();
    }

    fn invalidate_cip(&mut self) {
        self.perception.cip = None;
    }

    /// Records a chemical edit: perception and owner properties no longer
    /// describe the draft.
    fn chemistry_changed(&mut self) {
        self.clear_perception();
        self.properties.owner_mut().clear();
    }

    /// Raw draft storage for interpreters that rewrite bond orders or atoms
    /// in bulk. Obtaining it clears perception and owner properties; writes
    /// skip stereo pruning, which publication's validation backs up.
    pub(crate) fn graph_mut(&mut self) -> &mut DraftGraph {
        self.chemistry_changed();
        &mut self.graph
    }

    /// Whether the draft has no live atoms.
    pub fn is_empty(&self) -> bool {
        self.graph.atom_count() == 0
    }

    /// Live connected components in stable atom order, including isolated atoms.
    pub fn connected_components(&self) -> Vec<Vec<AtomIndex>> {
        self.graph.connected_components()
    }

    /// Empty editing state is not a connected molecule.
    pub fn is_connected(&self) -> bool {
        self.graph.is_connected()
    }

    /// Mutable represented atom state. Mutable access through the guard
    /// invalidates perception and owner properties immediately, even if the
    /// guard is forgotten. Use [`Self::replace_atom`] when an identical
    /// replacement should preserve cached state.
    ///
    /// Returns `None` when `atom` names no live atom of this draft.
    pub fn atom_mut(&mut self, atom: AtomIndex) -> Option<AtomMut<'_>> {
        self.graph.atom(atom)?;
        Some(AtomMut {
            editor: self,
            id: atom,
            before: None,
            took_baseline: false,
        })
    }

    pub(crate) fn require_atom_mut(&mut self, atom: AtomIndex) -> Result<AtomMut<'_>, MoleculeError> {
        self.atom_mut(atom)
            .ok_or(MoleculeError::InvalidAtomId(atom))
    }

    /// Borrows a bond with checked order editing through [`BondMut::set_order`].
    /// Change connectivity with [`Self::set_bond_endpoints`] or [`Self::replace_bond`].
    ///
    /// ```compile_fail
    /// use kekule::molecule::{AtomIndex, Bond, BondIndex, BondOrder, MoleculeEditor};
    /// fn bypass(editor: &mut MoleculeEditor, id: BondIndex) {
    ///     *editor.bond_mut(id).unwrap() = Bond::new(AtomIndex::new(0), AtomIndex::new(99), BondOrder::Single);
    /// }
    /// ```
    ///
    /// Returns `None` when `bond` names no live bond of this draft.
    pub fn bond_mut(&mut self, bond: BondIndex) -> Option<BondMut<'_>> {
        self.graph.bond(bond)?;
        Some(BondMut {
            editor: self,
            id: bond,
        })
    }

    pub(crate) fn require_bond_mut(&mut self, bond: BondIndex) -> Result<BondMut<'_>, MoleculeError> {
        self.bond_mut(bond)
            .ok_or(MoleculeError::InvalidBondId(bond))
    }

    /// Adds an unbonded atom and returns its draft ID. Perception and owner
    /// properties are cleared.
    ///
    /// # Errors
    ///
    /// [`MoleculeError::CapacityExceeded`] when the draft already
    /// holds the maximum number of atom slots.
    pub fn add_atom(&mut self, atom: Atom) -> Result<AtomIndex, MoleculeError> {
        self.add_atom_at_slot(atom, self.graph.atom_slot_count())
    }

    /// Checks that `atoms` more atoms and `bonds` more bonds fit, so an edit
    /// that adds them can fail before it changes anything.
    ///
    /// # Errors
    ///
    /// [`MoleculeError::CapacityExceeded`] when they do not.
    pub(crate) fn check_room(&self, atoms: usize, bonds: usize) -> Result<(), MoleculeError> {
        if let Some(last) = atoms.checked_sub(1) {
            checked_id::<AtomIndex>(self.graph.atom_slot_count() + last, Countable::Atom)
                .map_err(MoleculeError::CapacityExceeded)?;
        }
        if let Some(last) = bonds.checked_sub(1) {
            checked_id::<BondIndex>(self.graph.bond_slot_count() + last, Countable::Bond)
                .map_err(MoleculeError::CapacityExceeded)?;
        }
        Ok(())
    }

    /// [`Self::add_atom`] into slot `slot`, which must be the next one; tests
    /// pass a larger slot to reach the capacity bound without allocating it.
    fn add_atom_at_slot(&mut self, atom: Atom, slot: usize) -> Result<AtomIndex, MoleculeError> {
        checked_id::<AtomIndex>(slot, Countable::Atom).map_err(MoleculeError::CapacityExceeded)?;
        debug_assert_eq!(slot, self.graph.atom_slot_count());
        let id = self.graph.push_atom(atom);
        self.properties
            .atoms_mut()
            .resize_missing(self.graph.atom_slot_count());
        self.chemistry_changed();
        Ok(id)
    }

    /// Deletes an atom and its bonds. At a neighbor it joins by a single
    /// bond, a stereo element that names it as a carrier, and no implicit
    /// hydrogen there yet, names the implicit hydrogen it leaves instead, so
    /// `F[C@](C)(Cl)CC` without its methyl is `F[C@H](Cl)CC`; the check after
    /// the edits removes it when the neighbor holds no such hydrogen then.
    /// Every other element that references the atom, and those its deleted
    /// bonds invalidate, are removed. See [`Self::pruned_stereo_elements`].
    pub fn delete_atom(&mut self, atom: AtomIndex) -> Result<Atom, MoleculeError> {
        self.graph.require_atom(atom)?;
        self.take_stereo_baseline();
        self.hand_places_to_implicit_hydrogens(atom);
        let incident = self.graph.adjacency[atom.index()].clone();
        for bond in incident {
            self.delete_bond(bond)?;
        }
        let removed = self
            .graph
            .take_atom(atom)
            .ok_or(MoleculeError::InvalidAtomId(atom))?;
        self.properties.atoms_mut().clear_index(atom.index());
        self.prune_stereo_for_atom(atom);
        self.chemistry_changed();
        Ok(removed)
    }

    /// Adds a bond. At an endpoint whose stereo has a lone pair carrier, the
    /// new neighbor takes the lone pair's place, as an amine alkylated or a
    /// phosphine oxidized keeps its configuration. Other stereo elements it
    /// invalidates are removed, such as a tetrahedral center that gains a
    /// neighbor its carriers do not list, or a double-bond endpoint that
    /// gains a third substituent; elements away from the bond's endpoints
    /// are untouched. See [`Self::pruned_stereo_elements`].
    pub fn add_bond(
        &mut self,
        a: AtomIndex,
        b: AtomIndex,
        order: BondOrder,
    ) -> Result<BondIndex, MoleculeError> {
        self.add_bond_replacing(a, b, order, false)
    }

    /// [`Self::add_bond`] where a single bond to an endpoint with exactly one
    /// implicit hydrogen takes that hydrogen's place in the endpoint's
    /// stereo, as an atom attached in a hydrogen's place does, rather than
    /// pruning it.
    pub(crate) fn add_bond_replacing_implicit_hydrogens(
        &mut self,
        a: AtomIndex,
        b: AtomIndex,
        order: BondOrder,
    ) -> Result<BondIndex, MoleculeError> {
        self.add_bond_replacing(a, b, order, true)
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
    ) -> Result<BondIndex, MoleculeError> {
        self.graph.require_atom(a)?;
        self.graph.require_atom(b)?;
        let mut replacements = Vec::new();
        if a != b && self.graph.bond_between(a, b).is_none() {
            for (atom, other) in [(a, b), (b, a)] {
                let mut replaced = Vec::new();
                if hydrogens && order == BondOrder::Single && self.one_implicit_hydrogen(atom) {
                    replaced =
                        self.carrier_replacements(atom, StereoCarrier::ImplicitHydrogen, other);
                }
                if replaced.is_empty() {
                    replaced =
                        self.carrier_replacements(atom, StereoCarrier::ImplicitLonePair, other);
                }
                replacements.extend(replaced);
            }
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
    /// judges the result.
    pub(crate) fn add_single_bond_in_place(
        &mut self,
        parent: AtomIndex,
        atom: AtomIndex,
        replaced: Option<AtomIndex>,
    ) -> Result<BondIndex, MoleculeError> {
        self.graph.require_atom(parent)?;
        self.graph.require_atom(atom)?;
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
        self.graph.atom(atom).is_some_and(|value| {
            let implicit = match value.hydrogens {
                ImplicitHydrogens::Fixed(count) => count,
                ImplicitHydrogens::Inferred => {
                    valence_model::rdkit_inferred_hydrogen_count(&self.graph, atom, value)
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
        self.graph
            .stereo_elements()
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

    /// [`Self::add_bond`] leaving existing stereo as it is, for transforms
    /// that rewrite the carriers of the new bond's endpoints themselves.
    pub(crate) fn add_bond_unpruned(
        &mut self,
        a: AtomIndex,
        b: AtomIndex,
        order: BondOrder,
    ) -> Result<BondIndex, MoleculeError> {
        self.graph.require_atom(a)?;
        self.graph.require_atom(b)?;
        if a == b {
            return Err(MoleculeError::SelfBond(a));
        }
        if self.graph.bond_between(a, b).is_some() {
            return Err(MoleculeError::DuplicateBond { a, b });
        }
        checked_id::<BondIndex>(self.graph.bond_slot_count(), Countable::Bond)
            .map_err(MoleculeError::CapacityExceeded)?;
        let id = self.graph.push_bond(Bond::new(a, b, order));
        self.properties
            .bonds_mut()
            .resize_missing(self.graph.bond_slot_count());
        self.chemistry_changed();
        Ok(id)
    }

    /// Deletes a bond. As for [`Self::add_bond`], stereo elements it
    /// invalidates are removed, such as an assertion whose carrier it bonded
    /// to the focus, and every other element is untouched. See
    /// [`Self::pruned_stereo_elements`].
    pub fn delete_bond(&mut self, bond: BondIndex) -> Result<Bond, MoleculeError> {
        self.graph.require_bond(bond)?;
        self.take_stereo_baseline();
        let removed = self
            .graph
            .take_bond(bond)
            .ok_or(MoleculeError::InvalidBondId(bond))?;
        // A deleted bond may connect a focus to a carrier even when it is not
        // itself a stereo focus. Ring opening can leave both atoms alive and
        // connected through another path, so live IDs alone are insufficient.
        self.prune_invalid_stereo_at([removed.a, removed.b], bond);
        self.properties.bonds_mut().clear_index(bond.index());
        self.chemistry_changed();
        Ok(removed)
    }

    /// Stereo elements that structural edits of this draft removed because
    /// they no longer described valid stereo, in removal order: those pruned
    /// by adding, deleting, or rewiring bonds, by changing a bond order, by
    /// deleting atoms, by oxohalogen normalization, and by
    /// [`Self::prune_ineligible_stereo`]. Explicit
    /// [`Self::remove_stereo_element`] calls are not listed. IDs are draft
    /// IDs, which are never reused within a draft.
    pub fn pruned_stereo_elements(&self) -> &[StereoElementId] {
        &self.pruned_stereo
    }

    /// [`Self::pruned_stereo_elements`], clearing the record without a check.
    pub(crate) fn take_pruned_record(&mut self) -> Vec<StereoElementId> {
        self.pruned_values.clear();
        std::mem::take(&mut self.pruned_stereo)
    }

    /// The draft graph before the first chemistry edit since stored stereo
    /// was last checked, when it held stereo.
    pub(crate) fn stereo_baseline(&self) -> Option<&DraftGraph> {
        self.baseline.as_deref()
    }

    /// Records that stored stereo was checked.
    pub(crate) fn clear_stereo_baseline(&mut self) {
        self.baseline = None;
    }

    /// The elements [`Self::take_pruned_stereo_elements`] would return, as
    /// they were before their removal, clearing the record.
    pub(crate) fn take_pruned_stereo(&mut self) -> Vec<StereoElement> {
        self.pruned_stereo.clear();
        std::mem::take(&mut self.pruned_values)
    }

    /// Replaces represented atom state while retaining its ID and properties.
    /// A chemical change rechecks stored stereo, as an [`AtomMut`] edit
    /// does.
    pub fn replace_atom(&mut self, id: AtomIndex, atom: Atom) -> Result<Atom, MoleculeError> {
        if self.graph.require_atom(id)? == &atom {
            return Ok(atom);
        }
        Ok(std::mem::replace(&mut *self.require_atom_mut(id)?, atom))
    }

    /// Replaces a bond's endpoints and order, retaining its ID and properties.
    /// Invalid endpoints, self-bonds, and duplicate bonds leave state unchanged.
    /// Rewiring removes stereo assertions referencing the bond or changed
    /// endpoints, whose chemical neighborhoods have changed.
    /// Changing only the order removes assertions focused on this bond.
    pub fn replace_bond(&mut self, id: BondIndex, replacement: Bond) -> Result<Bond, MoleculeError> {
        let previous = self.graph.require_bond(id)?.clone();
        let (a, b) = replacement.endpoints();
        self.graph.require_atom(a)?;
        self.graph.require_atom(b)?;
        if a == b {
            return Err(MoleculeError::SelfBond(a));
        }
        if self
            .graph
            .require_bond_between(a, b)?
            .is_some_and(|other| other != id)
        {
            return Err(MoleculeError::DuplicateBond { a, b });
        }
        if previous == replacement {
            return Ok(previous);
        }
        if previous.connects(a, b) {
            self.require_bond_mut(id)?.set_order(replacement.order);
            return Ok(previous);
        }
        self.take_stereo_baseline();
        self.graph.rewire_bond(id, replacement);
        let invalid = self
            .graph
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
        Ok(previous)
    }

    /// Changes represented order, removing stereo assertions focused on this bond.
    /// Assigning the current order leaves chemistry, stereo, and annotations intact.
    pub fn set_bond_order(&mut self, id: BondIndex, order: BondOrder) -> Result<(), MoleculeError> {
        self.require_bond_mut(id)?.set_order(order);
        Ok(())
    }

    /// Rewires a bond to new endpoints, keeping its order; see
    /// [`Self::replace_bond`] for the stereo it removes.
    ///
    /// # Errors
    ///
    /// As [`Self::replace_bond`]: [`MoleculeError::InvalidBondId`],
    /// [`MoleculeError::InvalidAtomId`], [`MoleculeError::SelfBond`], or
    /// [`MoleculeError::DuplicateBond`], leaving the draft unchanged.
    pub fn set_bond_endpoints(
        &mut self,
        id: BondIndex,
        a: AtomIndex,
        b: AtomIndex,
    ) -> Result<(), MoleculeError> {
        self.replace_bond(id, Bond::new(a, b, self.graph.require_bond(id)?.order))?;
        Ok(())
    }

    /// Deletes a set of live atoms and their incident bonds. IDs are validated
    /// before mutation; duplicates are ignored. Surviving IDs are never renumbered.
    pub fn delete_atoms(
        &mut self,
        atoms: impl IntoIterator<Item = AtomIndex>,
    ) -> Result<Vec<(AtomIndex, Atom)>, MoleculeError> {
        let atoms = atoms.into_iter().collect::<BTreeSet<_>>();
        for &id in &atoms {
            self.graph.require_atom(id)?;
        }
        atoms
            .into_iter()
            .map(|id| self.delete_atom(id).map(|atom| (id, atom)))
            .collect()
    }

    /// Deletes a set of live bonds after validating every ID. Duplicates are ignored.
    pub fn delete_bonds(
        &mut self,
        bonds: impl IntoIterator<Item = BondIndex>,
    ) -> Result<Vec<(BondIndex, Bond)>, MoleculeError> {
        let bonds = bonds.into_iter().collect::<BTreeSet<_>>();
        for &id in &bonds {
            self.graph.require_bond(id)?;
        }
        bonds
            .into_iter()
            .map(|id| self.delete_bond(id).map(|bond| (id, bond)))
            .collect()
    }

    /// Retains the induced graph on these atoms; an empty set leaves an empty editor.
    pub fn retain_atoms(
        &mut self,
        atoms: impl IntoIterator<Item = AtomIndex>,
    ) -> Result<Vec<(AtomIndex, Atom)>, MoleculeError> {
        let retained = atoms.into_iter().collect::<BTreeSet<_>>();
        for &id in &retained {
            self.graph.require_atom(id)?;
        }
        let removed = self
            .graph
            .atom_ids()
            .filter(|id| !retained.contains(id))
            .collect::<Vec<_>>();
        self.delete_atoms(removed)
    }

    /// Clears graph, properties, and perception, restarting the local ID space.
    pub fn clear(&mut self) {
        *self = Self::new();
    }

    /// Appends a published fragment transactionally and returns semantic ID maps.
    /// Copies live atom/bond properties and represented stereo, including groups.
    /// Source owner properties and perception are not transferred. Successful
    /// append clears target owner properties and perception as a structural edit.
    /// A temporary disconnected result is allowed; connect it before finishing.
    /// This compound operation stages a clone of the target for rollback on error.
    pub fn append_molecule(
        &mut self,
        source: &Molecule,
    ) -> Result<MoleculeCorrespondence, MoleculeError> {
        self.append_graph(&source.graph, &source.properties)
    }

    /// Appends another draft, as topology edits do when they join two
    /// instances that are both being edited.
    pub(crate) fn append_draft(
        &mut self,
        source: &MoleculeEditor,
    ) -> Result<MoleculeCorrespondence, MoleculeError> {
        self.append_graph(&source.graph, &source.properties)
    }

    fn append_graph<L: SlotLiveness>(
        &mut self,
        source: &Graph<L>,
        properties: &MoleculeProperties,
    ) -> Result<MoleculeCorrespondence, MoleculeError> {
        let mut staged = self.clone();
        let mut map = MoleculeCorrespondence::empty();
        for (id, atom) in source.atoms() {
            map.atoms.insert(id, staged.add_atom(atom.clone())?);
        }
        for (id, bond) in source.bonds() {
            map.bonds.insert(
                id,
                staged.add_bond(map.atoms[&bond.a()], map.atoms[&bond.b()], bond.order)?,
            );
        }
        // Property rows are slots. A draft source keeps rows for deleted slots,
        // so copy only live rows.
        let (live, atom_rows): (Vec<_>, Vec<_>) = map
            .atoms
            .iter()
            .map(|(source, draft)| (source.index(), draft.index()))
            .unzip();
        let atoms = properties
            .atoms()
            .raw()
            .select_indices(&live)
            .map_err(MoleculeError::Property)?;
        staged
            .properties
            .atoms_mut()
            .copy_rows_from(&atoms, &atom_rows)
            .map_err(MoleculeError::Property)?;
        let (live, bond_rows): (Vec<_>, Vec<_>) = map
            .bonds
            .iter()
            .map(|(source, draft)| (source.index(), draft.index()))
            .unzip();
        let bonds = properties
            .bonds()
            .raw()
            .select_indices(&live)
            .map_err(MoleculeError::Property)?;
        staged
            .properties
            .bonds_mut()
            .copy_rows_from(&bonds, &bond_rows)
            .map_err(MoleculeError::Property)?;
        for (id, element) in source.stereo_elements() {
            let mut element = StereoElement::new(element.kind.clone());
            element.map_references(|atom| map.atoms[&atom], |bond| map.bonds[&bond]);
            map.stereo_elements
                .insert(id, staged.add_stereo_element(element)?);
        }
        for (id, group) in source.stereo_groups() {
            let mut group = group.clone();
            for member in &mut group.members {
                *member = map.stereo_elements[member];
            }
            map.stereo_groups
                .insert(id, staged.add_stereo_group(group)?);
        }
        *self = staged;
        Ok(map)
    }
}

/// Identifier correspondence from one molecular graph to another.
///
/// Every source atom, bond, stereo element, and stereo group with a
/// counterpart has one entry; deleted sources have none. It is returned by
/// [`MoleculeEditor::append_molecule`] (fragment IDs to draft IDs),
/// [`MoleculeEditor::finish_with_correspondence`] (draft IDs to published IDs),
/// and hydrogen removal (input IDs to transformed IDs).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MoleculeCorrespondence {
    atoms: BTreeMap<AtomIndex, AtomIndex>,
    bonds: BTreeMap<BondIndex, BondIndex>,
    stereo_elements: BTreeMap<StereoElementId, StereoElementId>,
    stereo_groups: BTreeMap<StereoGroupId, StereoGroupId>,
}

impl MoleculeCorrespondence {
    pub(crate) const fn empty() -> Self {
        Self {
            atoms: BTreeMap::new(),
            bonds: BTreeMap::new(),
            stereo_elements: BTreeMap::new(),
            stereo_groups: BTreeMap::new(),
        }
    }

    pub(crate) fn from_compaction(compaction: &SlotCompaction) -> Self {
        fn entries<Id: Copy + Ord>(
            slots: &[Option<Id>],
            source: impl Fn(u32) -> Id,
        ) -> BTreeMap<Id, Id> {
            (0..=u32::MAX)
                .zip(slots)
                .filter_map(|(raw, target)| target.map(|target| (source(raw), target)))
                .collect()
        }
        Self {
            atoms: entries(&compaction.atoms, AtomIndex::new),
            bonds: entries(&compaction.bonds, BondIndex::new),
            stereo_elements: entries(&compaction.stereo_elements, StereoElementId::new),
            stereo_groups: entries(&compaction.stereo_groups, StereoGroupId::new),
        }
    }

    /// Maps every entity of `molecule` to itself.
    pub(crate) fn identity(molecule: &Molecule) -> Self {
        Self {
            atoms: molecule.atom_ids().map(|id| (id, id)).collect(),
            bonds: molecule.bond_ids().map(|id| (id, id)).collect(),
            stereo_elements: molecule.stereo_element_ids().map(|id| (id, id)).collect(),
            stereo_groups: molecule.stereo_groups().map(|(id, _)| (id, id)).collect(),
        }
    }

    /// The counterpart of a source atom, or `None` when it has none.
    pub fn atom(&self, source: AtomIndex) -> Option<AtomIndex> {
        self.atoms.get(&source).copied()
    }
    /// The counterpart of a source bond, or `None` when it has none.
    pub fn bond(&self, source: BondIndex) -> Option<BondIndex> {
        self.bonds.get(&source).copied()
    }
    /// The counterpart of a source stereo element, or `None` when it has none.
    pub fn stereo_element(&self, source: StereoElementId) -> Option<StereoElementId> {
        self.stereo_elements.get(&source).copied()
    }
    /// The counterpart of a source stereo group, or `None` when it has none.
    pub fn stereo_group(&self, source: StereoGroupId) -> Option<StereoGroupId> {
        self.stereo_groups.get(&source).copied()
    }
    /// Every atom entry, keyed by source ID.
    pub fn atoms(&self) -> &BTreeMap<AtomIndex, AtomIndex> {
        &self.atoms
    }
    /// Every bond entry, keyed by source ID.
    pub fn bonds(&self) -> &BTreeMap<BondIndex, BondIndex> {
        &self.bonds
    }
    /// Every stereo element entry, keyed by source ID.
    pub fn stereo_elements(&self) -> &BTreeMap<StereoElementId, StereoElementId> {
        &self.stereo_elements
    }
    /// Every stereo group entry, keyed by source ID.
    pub fn stereo_groups(&self) -> &BTreeMap<StereoGroupId, StereoGroupId> {
        &self.stereo_groups
    }
}

#[cfg(test)]
mod tests;
