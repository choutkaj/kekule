use crate::failure::{Capitalized, LimitExceeded, Resource};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use crate::molecule::{implicit_hydrogen_count, AlleneStereo, Atom, BondOrder, DoubleBondStereo, Element, Graph, ImplicitHydrogens, MoleculeCorrespondence, MoleculeProperties, Perception, SlotLiveness, StereoCarrier, StereoElementId, StereoElementKind};
use crate::topology::Topology;
use crate::topology::{TopologyEditor, TopologyEditError, TopologyEditError};
use crate::topology::{AtomIndex, BondIndex};

use crate::molecule::valence_model::rdkit_inferred_hydrogen_count;

/// Which implicit hydrogen counts [`Topology::add_hydrogens`] materializes.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum AddHydrogensScope {
    /// Fixed and inferred counts; inferred counts need installed valence.
    #[default]
    All,
    /// Only fixed counts, leaving inferred counts implicit; this needs no
    /// perception.
    FixedOnly,
}

/// Controls which encoded hydrogens are materialized and bounds graph growth.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AddHydrogensOptions {
    scope: AddHydrogensScope,
    max_added_hydrogens: usize,
}

impl AddHydrogensOptions {
    /// Which implicit counts are materialized.
    pub const fn scope(&self) -> AddHydrogensScope {
        self.scope
    }

    /// Sets [`Self::scope`].
    #[must_use]
    pub const fn with_scope(mut self, scope: AddHydrogensScope) -> Self {
        self.scope = scope;
        self
    }

    const fn fixed_only(&self) -> bool {
        match self.scope {
            AddHydrogensScope::All => false,
            AddHydrogensScope::FixedOnly => true,
        }
    }

    /// Bound topology growth before any mutation is committed.
    pub const fn max_added_hydrogens(&self) -> usize {
        self.max_added_hydrogens
    }

    /// Sets [`Self::max_added_hydrogens`].
    #[must_use]
    pub const fn with_max_added_hydrogens(mut self, max_added_hydrogens: usize) -> Self {
        self.max_added_hydrogens = max_added_hydrogens;
        self
    }
}

impl AddHydrogensOptions {
    /// The [`Default`] bound of [`Self::max_added_hydrogens`].
    pub const DEFAULT_MAX_ADDED_HYDROGENS: usize = 1_000_000;
}

impl Default for AddHydrogensOptions {
    fn default() -> Self {
        Self {
            scope: AddHydrogensScope::All,
            max_added_hydrogens: Self::DEFAULT_MAX_ADDED_HYDROGENS,
        }
    }
}

/// Identifies the count representation consumed for an added hydrogen.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum AddedHydrogenOrigin {
    /// The implicit hydrogen came from a fixed count.
    Fixed,
    /// The implicit hydrogen came from valence inference.
    Inferred,
}

/// One materialized hydrogen and its parent.
///
/// `A` is the atom ID of the level that added it: [`AtomIndex`] for
/// [`Topology::add_hydrogens`] and
/// [`AtomIndex`](crate::topology::edit::AtomIndex) for
/// [`StructureEditor::add_hydrogens`](crate::structure::StructureEditor::add_hydrogens).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AddedHydrogen<A = AtomIndex> {
    pub(crate) hydrogen: A,
    pub(crate) parent: A,
    pub(crate) origin: AddedHydrogenOrigin,
}

impl<A: Copy> AddedHydrogen<A> {
    /// The new hydrogen atom.
    pub const fn hydrogen(&self) -> A {
        self.hydrogen
    }

    /// The atom whose implicit hydrogen it materializes; its ID is the same
    /// before and after addition.
    pub const fn parent(&self) -> A {
        self.parent
    }

    /// Whether the materialized hydrogen came from a fixed or inferred count.
    pub const fn origin(&self) -> AddedHydrogenOrigin {
        self.origin
    }
}

/// What a hydrogen addition did, at the molecule level ([`AtomIndex`]) or the
/// editor level ([`AtomIndex`](crate::topology::edit::AtomIndex)).
///
/// Addition deletes nothing: existing atom IDs are unchanged, and the added
/// hydrogens are listed in the order they were created, parent by parent, so
/// each parent's hydrogens are adjacent.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AddHydrogensReport<A = AtomIndex> {
    pub(crate) added: Vec<AddedHydrogen<A>>,
}

impl<A: Copy + PartialEq> AddHydrogensReport<A> {
    /// Every added hydrogen.
    pub fn added(&self) -> &[AddedHydrogen<A>] {
        &self.added
    }

    /// The hydrogens added to `parent`, in the order they were created.
    pub fn hydrogens_of(&self, parent: A) -> impl ExactSizeIterator<Item = A> + '_ {
        // Each parent's hydrogens are added together, so they are one run.
        let start = self
            .added
            .iter()
            .position(|added| added.parent == parent)
            .unwrap_or(self.added.len());
        let count = self.added[start..]
            .iter()
            .take_while(|added| added.parent == parent)
            .count();
        self.added[start..start + count]
            .iter()
            .map(|added| added.hydrogen)
    }
}

/// One collapsed hydrogen and its parent, both named as before the removal.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RemovedHydrogen<A = AtomIndex> {
    pub(crate) hydrogen: A,
    pub(crate) parent: A,
}

impl<A: Copy> RemovedHydrogen<A> {
    /// The removed hydrogen atom, which no longer exists.
    pub const fn hydrogen(&self) -> A {
        self.hydrogen
    }

    /// The atom whose implicit count absorbed it.
    pub const fn parent(&self) -> A {
        self.parent
    }
}

/// Explains why a graph hydrogen could not be collapsed losslessly.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RetainedHydrogenReason {
    /// The hydrogen carries an isotope label.
    Isotopic,
    /// The hydrogen carries an atom map number.
    Mapped,
    /// The hydrogen carries a formal charge.
    Charged,
    /// The hydrogen carries radical electrons.
    Radical,
    /// The hydrogen itself declares a nonzero implicit hydrogen count.
    EncodedHydrogenCount,
    /// The hydrogen carries atom property data.
    AtomProperties,
    /// The hydrogen has no bonded neighbor.
    NoHeavyAtomNeighbor,
    /// The hydrogen has more than one bonded neighbor.
    MultipleNeighbors,
    /// The hydrogen's only neighbor is another hydrogen.
    HydrogenNeighbor,
    /// The hydrogen's bond is not single.
    NonSingleBond,
    /// The hydrogen's bond carries bond property data.
    BondProperties,
    /// The hydrogen is a stereo carrier that cannot become implicit, or the
    /// caller asked to keep it.
    UnsupportedStereoRole,
}

/// A hydrogen deliberately retained by conservative removal.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RetainedHydrogen<A = AtomIndex> {
    pub(crate) hydrogen: A,
    pub(crate) reason: RetainedHydrogenReason,
}

impl<A: Copy> RetainedHydrogen<A> {
    /// The retained hydrogen atom, named as before the removal.
    pub const fn hydrogen(&self) -> A {
        self.hydrogen
    }

    /// Why it could not be removed losslessly.
    pub const fn reason(&self) -> RetainedHydrogenReason {
        self.reason
    }
}

/// Implicit hydrogens chosen for a parent after graph-hydrogen collapse.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HydrogenCountAdjustment<A = AtomIndex> {
    pub(crate) parent: A,
    pub(crate) removed_graph_hydrogens: usize,
    pub(crate) explicit_hydrogens: usize,
    pub(crate) implicit_hydrogens: usize,
    pub(crate) hydrogens: ImplicitHydrogens,
}

impl<A: Copy> HydrogenCountAdjustment<A> {
    /// The parent atom, named as before the removal.
    pub const fn parent(&self) -> A {
        self.parent
    }

    /// Graph hydrogens collapsed into the parent's implicit count.
    pub const fn removed_graph_hydrogens(&self) -> usize {
        self.removed_graph_hydrogens
    }

    /// Explicit graph hydrogen neighbors retained on the parent.
    pub const fn explicit_hydrogens(&self) -> usize {
        self.explicit_hydrogens
    }

    /// Complete implicit count after suppression.
    pub const fn implicit_hydrogens(&self) -> usize {
        self.implicit_hydrogens
    }

    /// The parent's resulting declaration. Inference is kept only when it
    /// reproduces the complete implicit count; otherwise the count is fixed.
    pub const fn hydrogens(&self) -> ImplicitHydrogens {
        self.hydrogens
    }
}

/// What a hydrogen removal did, at the molecule level ([`AtomIndex`]) or the
/// editor level ([`AtomIndex`](crate::topology::edit::AtomIndex)).
///
/// IDs in `removed`, `retained`, and `adjustments` name atoms as they were
/// before the removal. An editor keeps the handles of surviving atoms; a
/// molecule is published with dense IDs, so surviving atoms after a removed
/// hydrogen are renumbered, and
/// [`correspondence`](RemoveHydrogensReport::correspondence) maps every
/// surviving input ID to its ID in the transformed molecule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RemoveHydrogensReport<A = AtomIndex> {
    pub(crate) removed: Vec<RemovedHydrogen<A>>,
    pub(crate) retained: Vec<RetainedHydrogen<A>>,
    pub(crate) adjustments: Vec<HydrogenCountAdjustment<A>>,
    /// Set by the molecule level only.
    pub(crate) correspondence: Option<MoleculeCorrespondence>,
}

impl<A> RemoveHydrogensReport<A> {
    /// Every removed hydrogen.
    pub fn removed(&self) -> &[RemovedHydrogen<A>] {
        &self.removed
    }

    /// Every graph hydrogen that was kept, with its reason.
    pub fn retained(&self) -> &[RetainedHydrogen<A>] {
        &self.retained
    }

    /// The new implicit hydrogen declaration of every parent that lost a
    /// graph hydrogen.
    pub fn adjustments(&self) -> &[HydrogenCountAdjustment<A>] {
        &self.adjustments
    }
}

impl RemoveHydrogensReport<AtomIndex> {
    /// Maps every surviving input atom ID to its ID in the transformed
    /// molecule.
    pub fn correspondence(&self) -> &MoleculeCorrespondence {
        self.correspondence
            .as_ref()
            .expect("molecule-level removal records its correspondence")
    }
}

/// Failure from planning or committing a transactional hydrogen transform.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub enum HydrogenTransformError {
    /// Inferred hydrogen counts are needed but valence perception is not
    /// current.
    MissingValencePerception,
    /// The transform would add more hydrogens than
    /// [`AddHydrogensOptions::max_added_hydrogens`] allows.
    LimitExceeded(LimitExceeded),
    /// An atom would carry more hydrogens than its count can encode.
    HydrogenCountOverflow {
        /// The atom.
        atom: AtomIndex,
        /// The required count.
        count: usize,
    },
    /// A stereo element names an implicit hydrogen inconsistent with its
    /// atom's hydrogen count.
    InconsistentStereoHydrogen {
        /// The stereo element.
        element: StereoElementId,
        /// The atom.
        atom: AtomIndex,
    },
    /// An axis cannot materialize an implicit-hydrogen carrier.
    UnsupportedImplicitAxisHydrogen {
        /// The stereo element.
        element: StereoElementId,
    },
    /// Editing the molecule failed; see the source.
    Topology(TopologyEditError),
    /// Publishing the transformed molecule failed; see the source.
    Publication(TopologyEditError),
}

impl fmt::Display for HydrogenTransformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingValencePerception => {
                f.write_str("Hydrogen counts are not perceived. Perceive valence first.")
            }
            Self::LimitExceeded(limit) => {
                write!(f, "Adding hydrogens exceeded its {}.", limit.describe())
            }
            Self::HydrogenCountOverflow { atom, count } => write!(
                f,
                "{} needs {count} hydrogens. That count is too large to store.",
                Capitalized(atom)
            ),
            Self::InconsistentStereoHydrogen { element, atom } => write!(
                f,
                "{} names an implicit hydrogen on {atom}. The hydrogen count of {atom} does not match.",
                Capitalized(element)
            ),
            Self::UnsupportedImplicitAxisHydrogen { element } => write!(
                f,
                "Cannot make the implicit hydrogen carrier of the axis {element} explicit."
            ),
            Self::Topology(_) => f.write_str("Cannot edit the molecule."),
            Self::Publication(_) => f.write_str("Cannot publish the transformed molecule."),
        }
    }
}

impl std::error::Error for HydrogenTransformError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Topology(error) => Some(error),
            Self::Publication(error) => Some(error),
            _ => None,
        }
    }
}

impl From<TopologyEditError> for HydrogenTransformError {
    fn from(error: TopologyEditError) -> Self {
        Self::Topology(error)
    }
}

impl From<TopologyEditError> for HydrogenTransformError {
    fn from(error: TopologyEditError) -> Self {
        Self::Publication(error)
    }
}

impl Topology {
    /// Convert resolved implicit hydrogens into explicit graph atoms under the
    /// count and growth policy of `options`.
    /// Fixed counts require no perception; inference-enabled counts must be
    /// perceived first. Success invalidates perception but preserves composition.
    pub fn add_hydrogens(
        &mut self,
        options: AddHydrogensOptions,
    ) -> Result<AddHydrogensReport, HydrogenTransformError> {
        add_hydrogens_to_molecule(self, options)
    }

    /// Collapse ordinary graph hydrogens and report retained protected atoms.
    /// Parents that permit inference require an installed hydrogen count; fixed
    /// declarations need no perception. A graph with nothing removable is unchanged.
    /// The result has dense IDs, so atoms after a removed hydrogen are renumbered;
    /// [`RemoveHydrogensReport::correspondence`] translates the input IDs.
    pub fn remove_hydrogens(&mut self) -> Result<RemoveHydrogensReport, HydrogenTransformError> {
        remove_hydrogens_from_molecule(self)
    }
}

fn add_hydrogens_to_molecule(
    molecule: &mut Topology,
    options: AddHydrogensOptions,
) -> Result<AddHydrogensReport, HydrogenTransformError> {
    let plan = molecule
        .atoms()
        .map(|(parent, atom)| {
            let (count, origin) = match atom.hydrogens {
                ImplicitHydrogens::Fixed(count) => (usize::from(count), AddedHydrogenOrigin::Fixed),
                ImplicitHydrogens::Inferred if options.fixed_only() => {
                    (0, AddedHydrogenOrigin::Inferred)
                }
                ImplicitHydrogens::Inferred => (
                    molecule
                        .implicit_hydrogens(parent)
                        .ok_or(HydrogenTransformError::MissingValencePerception)?,
                    AddedHydrogenOrigin::Inferred,
                ),
            };
            Ok((parent, count, origin))
        })
        .collect::<Result<Vec<_>, HydrogenTransformError>>()?;
    let requested_hydrogens = plan.iter().map(|(_, count, _)| count).sum::<usize>();
    if requested_hydrogens > options.max_added_hydrogens {
        return Err(HydrogenTransformError::LimitExceeded(LimitExceeded::new(
            Resource::Hydrogens,
            options.max_added_hydrogens,
            requested_hydrogens,
        )));
    }

    validate_materialized_stereo_hydrogens(molecule, &plan, options.fixed_only())?;

    let mut editor = molecule.to_editor();
    let hydrogen = Element::from_atomic_number(1).expect("hydrogen is a periodic-table element");
    let mut report = AddHydrogensReport { added: Vec::new() };
    let mut added_by_parent = BTreeMap::<AtomIndex, Vec<AtomIndex>>::new();

    for (parent, count, origin) in plan {
        for _ in 0..count {
            let hydrogen_id = editor.add_atom(Atom::new(hydrogen))?;
            // The parent's stereo still lists an implicit hydrogen until
            // materialize_stereo_hydrogen_carriers names this atom instead,
            // so insert without pruning.
            editor.add_bond_unpruned(parent, hydrogen_id, BondOrder::Single)?;
            added_by_parent.entry(parent).or_default().push(hydrogen_id);
            report.added.push(AddedHydrogen {
                hydrogen: hydrogen_id,
                parent,
                origin,
            });
        }
        if origin == AddedHydrogenOrigin::Fixed && count > 0 {
            editor.declare_transformed_hydrogens(parent, ImplicitHydrogens::Fixed(0))?;
        }
    }

    materialize_stereo_hydrogen_carriers(&mut editor, &added_by_parent)?;
    let published = editor.finish()?;
    *molecule = published;
    Ok(report)
}

fn remove_hydrogens_from_molecule(
    molecule: &mut Topology,
) -> Result<RemoveHydrogensReport, HydrogenTransformError> {
    remove_hydrogens_keeping(molecule, &BTreeSet::new())
}

/// Removes hydrogens as [`remove_hydrogens_from_molecule`] does, but retains
/// those in `keep` (reported as [`RetainedHydrogenReason::UnsupportedStereoRole`]).
pub(crate) fn remove_hydrogens_keeping(
    molecule: &mut Topology,
    keep: &BTreeSet<AtomIndex>,
) -> Result<RemoveHydrogensReport, HydrogenTransformError> {
    let mut report = RemoveHydrogensReport {
        removed: Vec::new(),
        retained: Vec::new(),
        adjustments: Vec::new(),
        correspondence: None,
    };
    let mut candidates = Vec::<(AtomIndex, AtomIndex, BondIndex)>::new();
    for (hydrogen, atom) in molecule
        .atoms()
        .filter(|(_, atom)| atom.element.atomic_number() == 1)
    {
        if keep.contains(&hydrogen) {
            report.retained.push(RetainedHydrogen {
                hydrogen,
                reason: RetainedHydrogenReason::UnsupportedStereoRole,
            });
            continue;
        }
        match removable_hydrogen(molecule.graph(), molecule.properties(), hydrogen, atom)? {
            Ok((parent, bond)) => candidates.push((hydrogen, parent, bond)),
            Err(reason) => report.retained.push(RetainedHydrogen { hydrogen, reason }),
        }
    }

    let candidate_ids = candidates
        .iter()
        .map(|(hydrogen, _, _)| *hydrogen)
        .collect::<BTreeSet<_>>();
    let mut removable = BTreeSet::new();
    for (hydrogen, parent, _) in &candidates {
        let stereo_is_collapsible = stereo_hydrogen_is_collapsible(
            molecule.graph(),
            molecule.perception(),
            *hydrogen,
            *parent,
            &candidate_ids,
        );
        if stereo_is_collapsible {
            removable.insert(*hydrogen);
        } else {
            report.retained.push(RetainedHydrogen {
                hydrogen: *hydrogen,
                reason: RetainedHydrogenReason::UnsupportedStereoRole,
            });
        }
    }

    let mut by_parent = BTreeMap::<AtomIndex, Vec<AtomIndex>>::new();
    for (hydrogen, parent, _) in candidates {
        if removable.contains(&hydrogen) {
            by_parent.entry(parent).or_default().push(hydrogen);
        }
    }

    if by_parent.is_empty() {
        report.retained.sort_by_key(|entry| entry.hydrogen);
        report.correspondence = Some(MoleculeCorrespondence::identity(molecule));
        return Ok(report);
    }

    let mut expected_totals = BTreeMap::<AtomIndex, usize>::new();
    for (parent, hydrogens) in &by_parent {
        let implicit = molecule
            .implicit_hydrogens(*parent)
            .ok_or(HydrogenTransformError::MissingValencePerception)?;
        expected_totals.insert(*parent, implicit + hydrogens.len());
    }

    let mut fixed_count_parents = stereo_hydrogen_parents(molecule.graph(), &removable);
    fixed_count_parents.extend(by_parent.keys().copied().filter(|parent| {
        molecule.atom(*parent).is_some_and(|atom| {
            atom.element.symbol() == "N"
                && atom.formal_charge == 0
                && molecule
                    .perception()
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(*parent))
                    == Some(true)
        })
    }));
    let stereo_bindings = stereo_hydrogen_bindings(molecule.graph(), &removable);
    let mut editor = molecule.to_editor();
    for (parent, hydrogens) in &by_parent {
        for hydrogen in hydrogens {
            collapse_stereo_hydrogen_carrier(
                &mut editor,
                *hydrogen,
                stereo_bindings
                    .get(hydrogen)
                    .map(Vec::as_slice)
                    .unwrap_or(&[]),
            )?;
            editor.delete_atom(*hydrogen)?;
            report.removed.push(RemovedHydrogen {
                hydrogen: *hydrogen,
                parent: *parent,
            });
        }
    }

    report.adjustments = assign_collapsed_hydrogen_counts(
        &mut editor,
        &expected_totals,
        &by_parent,
        &fixed_count_parents,
    )?;
    report.removed.sort_by_key(|entry| entry.hydrogen);
    report.retained.sort_by_key(|entry| entry.hydrogen);
    report.adjustments.sort_by_key(|entry| entry.parent);
    let (published, correspondence) = editor.finish_with_correspondence()?;
    *molecule = published;
    report.correspondence = Some(correspondence);
    Ok(report)
}

fn validate_materialized_stereo_hydrogens(
    molecule: &Topology,
    plan: &[(AtomIndex, usize, AddedHydrogenOrigin)],
    fixed_only: bool,
) -> Result<(), HydrogenTransformError> {
    let totals = plan
        .iter()
        .map(|(atom, count, _)| (*atom, *count))
        .collect::<BTreeMap<_, _>>();
    for (element_id, element) in molecule.stereo_elements() {
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                let implicit = stereo
                    .carriers
                    .iter()
                    .filter(|carrier| matches!(carrier, StereoCarrier::ImplicitHydrogen))
                    .count();
                validate_implicit_stereo_count(
                    element_id,
                    stereo.center,
                    implicit,
                    totals.get(&stereo.center).copied().unwrap_or(0),
                    fixed_only,
                )?;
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
                for (parent, carrier) in [(*left, *left_carrier), (*right, *right_carrier)] {
                    let implicit = usize::from(matches!(carrier, StereoCarrier::ImplicitHydrogen));
                    validate_implicit_stereo_count(
                        element_id,
                        parent,
                        implicit,
                        totals.get(&parent).copied().unwrap_or(0),
                        fixed_only,
                    )?;
                }
            }
            StereoElementKind::Axis(stereo) => {
                if stereo
                    .carriers
                    .iter()
                    .any(|carrier| matches!(carrier, StereoCarrier::ImplicitHydrogen))
                {
                    return Err(HydrogenTransformError::UnsupportedImplicitAxisHydrogen {
                        element: element_id,
                    });
                }
            }
        }
    }
    Ok(())
}

fn validate_implicit_stereo_count(
    element: StereoElementId,
    atom: AtomIndex,
    implicit_carriers: usize,
    added_hydrogens: usize,
    fixed_only: bool,
) -> Result<(), HydrogenTransformError> {
    if implicit_carriers > 1
        || (implicit_carriers == 1
            && ((!fixed_only && added_hydrogens != 1) || (fixed_only && added_hydrogens > 1)))
    {
        return Err(HydrogenTransformError::InconsistentStereoHydrogen { element, atom });
    }
    Ok(())
}

pub(crate) fn materialize_stereo_hydrogen_carriers(
    editor: &mut TopologyEditor,
    added_by_parent: &BTreeMap<AtomIndex, Vec<AtomIndex>>,
) -> Result<(), TopologyEditError> {
    let replacements = editor
        .stereo_elements()
        .filter_map(|(id, element)| {
            let mut replacement = element.clone();
            let mut changed = false;
            match &mut replacement.kind {
                StereoElementKind::Tetrahedral(stereo) => {
                    if let Some(hydrogen) = added_by_parent
                        .get(&stereo.center)
                        .and_then(|hydrogens| hydrogens.first())
                    {
                        for carrier in &mut stereo.carriers {
                            if matches!(carrier, StereoCarrier::ImplicitHydrogen) {
                                *carrier = StereoCarrier::Atom(*hydrogen);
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
                        if matches!(carrier, StereoCarrier::ImplicitHydrogen) {
                            if let Some(hydrogen) = added_by_parent
                                .get(&end)
                                .and_then(|hydrogens| hydrogens.first())
                            {
                                *carrier = StereoCarrier::Atom(*hydrogen);
                                changed = true;
                            }
                        }
                    }
                }
                StereoElementKind::Axis(_) => {}
            }
            changed.then_some((id, replacement))
        })
        .collect::<Vec<_>>();
    for (id, replacement) in replacements {
        editor.replace_stereo_element(id, replacement)?;
    }
    Ok(())
}

pub(crate) fn removable_hydrogen<L: SlotLiveness>(
    molecule: &Graph<L>,
    properties: &MoleculeProperties,
    hydrogen: AtomIndex,
    atom: &Atom,
) -> Result<Result<(AtomIndex, BondIndex), RetainedHydrogenReason>, TopologyEditError> {
    if atom.isotope.is_some() {
        return Ok(Err(RetainedHydrogenReason::Isotopic));
    }
    if atom.atom_map.is_some() {
        return Ok(Err(RetainedHydrogenReason::Mapped));
    }
    if atom.formal_charge != 0 {
        return Ok(Err(RetainedHydrogenReason::Charged));
    }
    if atom.radical.is_some() {
        return Ok(Err(RetainedHydrogenReason::Radical));
    }
    if atom.hydrogens.represented_count() != 0 {
        return Ok(Err(RetainedHydrogenReason::EncodedHydrogenCount));
    }
    if properties
        .atoms()
        .row_has_data(hydrogen)
        .expect("live atom has a property-table row")
    {
        return Ok(Err(RetainedHydrogenReason::AtomProperties));
    }
    let incident = molecule
        .require_incident_bonds(hydrogen)?
        .collect::<Vec<_>>();
    if incident.is_empty() {
        return Ok(Err(RetainedHydrogenReason::NoHeavyAtomNeighbor));
    }
    if incident.len() != 1 {
        return Ok(Err(RetainedHydrogenReason::MultipleNeighbors));
    }
    let (bond_id, bond) = incident[0];
    let parent = bond.other_atom(hydrogen);
    if molecule.require_atom(parent)?.element.atomic_number() == 1 {
        return Ok(Err(RetainedHydrogenReason::HydrogenNeighbor));
    }
    if bond.order != BondOrder::Single {
        return Ok(Err(RetainedHydrogenReason::NonSingleBond));
    }
    if properties
        .bonds()
        .row_has_data(bond_id)
        .expect("live bond has a property-table row")
    {
        return Ok(Err(RetainedHydrogenReason::BondProperties));
    }
    Ok(Ok((parent, bond_id)))
}

pub(crate) fn stereo_hydrogen_is_collapsible<L: SlotLiveness>(
    molecule: &Graph<L>,
    perception: &Perception,
    hydrogen: AtomIndex,
    parent: AtomIndex,
    candidates: &BTreeSet<AtomIndex>,
) -> bool {
    molecule.stereo_elements().all(|(_, element)| match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            if stereo.center == hydrogen {
                return false;
            }
            let referenced = stereo
                .carriers
                .iter()
                .filter(|carrier| matches!(carrier, StereoCarrier::Atom(atom) if *atom == hydrogen))
                .count();
            referenced == 0
                || (referenced == 1
                    && stereo.center == parent
                    && !stereo
                        .carriers
                        .iter()
                        .any(|carrier| matches!(carrier, StereoCarrier::ImplicitHydrogen))
                    && stereo
                        .carriers
                        .iter()
                        .filter(|carrier| {
                            matches!(carrier, StereoCarrier::Atom(atom) if candidates.contains(atom))
                        })
                        .count()
                        == 1)
        }
        StereoElementKind::DoubleBond(DoubleBondStereo {
            left: left_end,
            right: right_end,
            left_carrier,
            right_carrier,
            ..
        })
        | StereoElementKind::Allene(AlleneStereo {
            left: left_end,
            right: right_end,
            left_carrier,
            right_carrier,
            ..
        }) => {
            if *left_end == hydrogen || *right_end == hydrogen {
                return false;
            }
            let left = matches!(left_carrier, StereoCarrier::Atom(atom) if *atom == hydrogen);
            let right = matches!(right_carrier, StereoCarrier::Atom(atom) if *atom == hydrogen);
            match (left, right) {
                (false, false) => true,
                (true, false) => {
                    *left_end == parent
                        && collapses_to_sole_implicit_hydrogen(
                            molecule, perception, hydrogen, parent, candidates,
                        )
                }
                (false, true) => {
                    *right_end == parent
                        && collapses_to_sole_implicit_hydrogen(
                            molecule, perception, hydrogen, parent, candidates,
                        )
                }
                (true, true) => false,
            }
        }
        StereoElementKind::Axis(stereo) => !stereo
            .carriers
            .iter()
            .any(|carrier| matches!(carrier, StereoCarrier::Atom(atom) if *atom == hydrogen)),
    })
}

/// An implicit double-bond reference names one hydrogen only while it is the
/// endpoint's sole implicit hydrogen. Collapsing a reference beside another
/// implicit or collapsible hydrogen, as on a terminal `=CH2`, would lose which
/// ligand the assertion names, so that reference stays a graph atom. An
/// unknown count is rejected afterwards as missing valence perception.
fn collapses_to_sole_implicit_hydrogen<L: SlotLiveness>(
    molecule: &Graph<L>,
    perception: &Perception,
    hydrogen: AtomIndex,
    parent: AtomIndex,
    candidates: &BTreeSet<AtomIndex>,
) -> bool {
    matches!(
        implicit_hydrogen_count(molecule, perception, parent),
        None | Some(0)
    ) && molecule.neighbors(parent).is_some_and(|mut neighbors| {
        neighbors.all(|neighbor| neighbor == hydrogen || !candidates.contains(&neighbor))
    })
}

pub(crate) fn stereo_hydrogen_bindings<L: SlotLiveness>(
    molecule: &Graph<L>,
    removable: &BTreeSet<AtomIndex>,
) -> BTreeMap<AtomIndex, Vec<StereoElementId>> {
    let mut bindings = BTreeMap::<AtomIndex, Vec<StereoElementId>>::new();
    for (id, element) in molecule.stereo_elements() {
        let mut bind = |carrier| {
            if let StereoCarrier::Atom(atom) = carrier {
                if removable.contains(&atom) {
                    bindings.entry(atom).or_default().push(id);
                }
            }
        };
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                stereo.carriers.iter().copied().for_each(bind)
            }
            StereoElementKind::DoubleBond(DoubleBondStereo {
                left_carrier,
                right_carrier,
                ..
            })
            | StereoElementKind::Allene(AlleneStereo {
                left_carrier,
                right_carrier,
                ..
            }) => {
                bind(*left_carrier);
                bind(*right_carrier);
            }
            StereoElementKind::Axis(_) => {}
        }
    }
    bindings
}

pub(crate) fn collapse_stereo_hydrogen_carrier(
    editor: &mut TopologyEditor,
    hydrogen: AtomIndex,
    elements: &[StereoElementId],
) -> Result<(), HydrogenTransformError> {
    for &id in elements {
        let mut replacement = editor.require_stereo_element(id)?.clone();
        let collapse = |carrier: &mut StereoCarrier| {
            if *carrier == StereoCarrier::Atom(hydrogen) {
                *carrier = StereoCarrier::ImplicitHydrogen;
            }
        };
        match &mut replacement.kind {
            StereoElementKind::Tetrahedral(stereo) => stereo.carriers.iter_mut().for_each(collapse),
            StereoElementKind::DoubleBond(DoubleBondStereo {
                left_carrier,
                right_carrier,
                ..
            })
            | StereoElementKind::Allene(AlleneStereo {
                left_carrier,
                right_carrier,
                ..
            }) => {
                collapse(left_carrier);
                collapse(right_carrier);
            }
            StereoElementKind::Axis(_) => {}
        }
        // Keep the implicit reference until its graph hydrogen is deleted.
        // Canonicalizing now can select that same hydrogen as the endpoint's
        // only explicit reference, causing deletion to prune the assertion.
        // The caller deletes this H immediately, restoring complete carrier
        // coverage before any other graph edit can prune incomplete stereo.
        // Publication then performs normal canonicalization and validation.
        editor.set_stereo_element_unchecked(id, replacement);
    }
    Ok(())
}

pub(crate) fn stereo_hydrogen_parents<L: SlotLiveness>(
    molecule: &Graph<L>,
    removable: &BTreeSet<AtomIndex>,
) -> BTreeSet<AtomIndex> {
    let mut parents = BTreeSet::new();
    for (_, element) in molecule.stereo_elements() {
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                if stereo.carriers.iter().any(
                    |carrier| matches!(carrier, StereoCarrier::Atom(atom) if removable.contains(atom)),
                ) {
                    parents.insert(stereo.center);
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
                for (end, carrier) in [(*left, *left_carrier), (*right, *right_carrier)] {
                    if matches!(carrier, StereoCarrier::Atom(atom) if removable.contains(&atom)) {
                        parents.insert(end);
                    }
                }
            }
            StereoElementKind::Axis(_) => {}
        }
    }
    parents
}

/// Chooses each parent's declaration after its graph hydrogens are deleted.
///
/// A parent keeps inference only when inference on the collapsed graph
/// reproduces its complete implicit count. Every other parent, including fixed
/// declarations and parents whose count must not move with later edits, receives
/// that count as a fixed declaration. Either way the total is preserved exactly.
pub(crate) fn assign_collapsed_hydrogen_counts(
    editor: &mut TopologyEditor,
    expected_totals: &BTreeMap<AtomIndex, usize>,
    by_parent: &BTreeMap<AtomIndex, Vec<AtomIndex>>,
    fixed_count_parents: &BTreeSet<AtomIndex>,
) -> Result<Vec<HydrogenCountAdjustment>, HydrogenTransformError> {
    let mut adjustments = Vec::with_capacity(expected_totals.len());
    for (parent, expected) in expected_totals {
        let atom = editor.require_atom(*parent)?;
        let keeps_inference = atom.hydrogens.is_inferred()
            && !fixed_count_parents.contains(parent)
            && usize::from(rdkit_inferred_hydrogen_count(editor.graph(), *parent, atom))
                == *expected;
        let hydrogens = if keeps_inference {
            ImplicitHydrogens::Inferred
        } else {
            let count = u8::try_from(*expected).map_err(|_| {
                HydrogenTransformError::HydrogenCountOverflow {
                    atom: *parent,
                    count: *expected,
                }
            })?;
            ImplicitHydrogens::Fixed(count)
        };
        let explicit_hydrogens = editor
            .explicit_hydrogens(*parent)
            .ok_or(TopologyEditError::InvalidAtom(*parent))?;
        editor.declare_transformed_hydrogens(*parent, hydrogens)?;
        adjustments.push(HydrogenCountAdjustment {
            parent: *parent,
            removed_graph_hydrogens: by_parent[parent].len(),
            explicit_hydrogens,
            implicit_hydrogens: *expected,
            hydrogens,
        });
    }
    Ok(adjustments)
}

#[cfg(test)]
mod tests;
