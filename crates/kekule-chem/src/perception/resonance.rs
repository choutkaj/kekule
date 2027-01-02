//! Resonance delocalization perception, a section of default perception,
//! and explicit RDKit-like contributor enumeration.
// Resonance delocalization perception and explicit RDKit-like contributor
// enumeration over connected conjugated groups.
//
// The enumeration search follows RDKit 2026.03.3 (Paolo Tosco, 2015), distributed under
// the BSD 3-Clause license reproduced in LICENSE-RDKit in this crate.
use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use crate::perception::PerceptionStep;
use crate::perception::{Perceived, Perception};
use kekule_core::diagnostics::{
    Cancellation, Countable, IndexOutOfRange, LimitExceeded, ProgressCallback,
};
use kekule_core::molecule::{BondOrder, ImplicitHydrogens};
use kekule_core::topology::Topology;
use kekule_core::topology::{AtomIndex, BondIndex};
use std::collections::{BTreeMap, BTreeSet};

mod delocalization;
mod kekule;
mod search;

pub(crate) use kekule::canonical_kekule_ranks;

/// RDKit resonance contributor policies. Combine constants with `|`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ResonanceFlags(u8);
impl ResonanceFlags {
    /// Keep contributors with less complete octets than the most
    /// octet-complete one.
    pub const ALLOW_INCOMPLETE_OCTETS: Self = Self(1);
    /// Keep charge-separated contributors even when uncharged ones exist.
    pub const ALLOW_CHARGE_SEPARATION: Self = Self(2);
    /// Enumerate every degenerate Kekulé structure instead of one.
    pub const KEKULE_ALL: Self = Self(4);
    /// Do not restrict which atoms may carry a positive charge; implies
    /// [`Self::ALLOW_INCOMPLETE_OCTETS`] and [`Self::ALLOW_CHARGE_SEPARATION`].
    pub const UNCONSTRAINED_CATIONS: Self = Self(8);
    /// Do not restrict which atoms may carry a negative charge; implies
    /// [`Self::ALLOW_CHARGE_SEPARATION`].
    pub const UNCONSTRAINED_ANIONS: Self = Self(16);
    /// Constructs flags, rejecting unknown bits.
    pub const fn from_bits(bits: u8) -> Option<Self> {
        if bits < 32 {
            Some(Self(bits))
        } else {
            None
        }
    }
    /// The raw flag bits, as accepted by [`Self::from_bits`].
    pub const fn bits(self) -> u8 {
        self.0
    }
    /// Whether every bit of `flag` is set.
    pub const fn contains(self, flag: Self) -> bool {
        self.0 & flag.0 == flag.0
    }
    /// Adds the flags implied by [`Self::UNCONSTRAINED_CATIONS`] and
    /// [`Self::UNCONSTRAINED_ANIONS`], as RDKit does.
    /// [`enumerate_resonance`] applies this itself.
    pub const fn effective(self) -> Self {
        Self(self.0 | if self.0 & 8 != 0 { 3 } else { 0 } | if self.0 & 16 != 0 { 2 } else { 0 })
    }
}
impl std::ops::BitOr for ResonanceFlags {
    type Output = Self;
    fn bitor(self, other: Self) -> Self {
        Self(self.0 | other.0)
    }
}

/// Bounds and contributor policy for explicit enumeration.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResonanceOptions {
    /// Contributor policy; empty by default.
    pub flags: ResonanceFlags,
    /// Maximum returned contributors, clamped to RDKit's ceiling of 1,000,000.
    /// Zero returns an empty collection. The pinned reference cannot produce a
    /// valid conjugated contributor at a limit of one; use at least two.
    pub max_structures: usize,
    /// Bounds search visits, copied state, and permutation construction/sorting.
    /// Exhaustion returns an error without a partial result.
    pub max_total_work: usize,
    /// Stops the search, polled as it works; `None` by default.
    pub cancellation: Option<Cancellation>,
    /// Follows the work units spent, of [`Self::max_total_work`], a bound
    /// the search may end below; `None` by default.
    pub progress: Option<ProgressCallback>,
}

impl ResonanceOptions {
    /// The [`Default`] bound of [`Self::max_structures`].
    pub const DEFAULT_MAX_STRUCTURES: usize = 1_000;
    /// The ceiling every [`Self::max_structures`] is clamped to, RDKit's.
    pub const MAX_STRUCTURES: usize = 1_000_000;
    /// The [`Default`] bound of [`Self::max_total_work`].
    pub const DEFAULT_MAX_TOTAL_WORK: usize = 100_000_000;
}

impl Default for ResonanceOptions {
    fn default() -> Self {
        Self {
            flags: ResonanceFlags::default(),
            max_structures: Self::DEFAULT_MAX_STRUCTURES,
            max_total_work: Self::DEFAULT_MAX_TOTAL_WORK,
            cancellation: None,
            progress: None,
        }
    }
}

/// Installs resonance delocalization: which bonds resonance delocalizes, in
/// connected groups.
///
/// Perception moves each mobile formal charge of ±1 along simple paths of
/// alternately raised and lowered bond orders to an atom that can carry the
/// same kind of charge, and marks every bond of such a path. Aromatic bonds are
/// left to aromaticity, so groups never contain them. Neutral push-pull systems
/// such as amides stay localized. See `docs/resonance.md` for the rules. No
/// contributor is enumerated. Only charged atoms start a search, so a neutral
/// molecule costs one scan of its formal charges.
///
/// Success replaces resonance; failure leaves all state intact.
///
/// # Errors
///
/// A [`ChemistryError`] of step [`Resonance`](PerceptionStep::Resonance):
/// - [`ChemistryErrorKind::TopologyMismatch`] when `perception` was
///   computed for another topology layout.
/// - [`ChemistryErrorKind::MissingPerception`] when aromaticity is not installed.
/// - [`ChemistryErrorKind::UnknownHydrogenCount`] for the first atom the
///   search reads whose implicit hydrogen count is unknown.
/// - [`ChemistryErrorKind::Limit`] when the path search exceeds
///   its work bound.
///
/// ```
/// use kekule::{perception::resonance::perceive_resonance, smiles};
/// use kekule::perception::Perception;
/// let acetate = smiles::read("CC(=O)[O-]")?;
/// let mut perception = Perception::perceive(&acetate)?;
/// let resonance = perception.resonance().expect("default perception");
/// assert_eq!(resonance.groups().len(), 1);
/// assert_eq!(resonance.bonds().len(), 2);
/// perceive_resonance(&acetate, &mut perception)?;
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn perceive_resonance(
    mol: &Topology,
    perception: &mut Perception,
) -> Result<(), ChemistryError> {
    perception.check_fits(mol, PerceptionStep::Resonance)?;
    perceive_resonance_unchecked(mol, perception)
}

/// [`perceive_resonance`] for a `perception` known to fit `mol`.
pub(crate) fn perceive_resonance_unchecked(
    mol: &Topology,
    perception: &mut Perception,
) -> Result<(), ChemistryError> {
    let view = Perceived::unchecked(mol, perception);
    let groups = delocalization::delocalized_groups(view)?;
    perception.default_profile = false;
    perception.resonance = Some(ResonancePerception::new(groups));
    Ok(())
}

fn conjugated_groups(mol: Perceived<'_>) -> Result<Vec<ResonanceGroup>, ChemistryError> {
    let state = mol
        .perception()
        .conjugation()
        .ok_or(PerceptionStep::ResonanceStructures.missing(PerceptionStep::Conjugation))?;
    let mut remaining: BTreeSet<_> = state.bonds().collect();
    let mut groups = Vec::new();
    while let Some(&root) = remaining.first() {
        let mut atoms = BTreeSet::new();
        let mut bonds = BTreeSet::new();
        let mut stack = vec![root];
        while let Some(id) = stack.pop() {
            if !remaining.remove(&id) {
                continue;
            }
            bonds.insert(id);
            let bond = mol.bond(id).expect("installed live bond");
            for atom in [bond.a(), bond.b()] {
                if atoms.insert(atom) {
                    stack.extend(
                        mol.incident_bonds(atom)
                            .expect("live atom")
                            .map(|(id, _)| id)
                            .filter(|id| remaining.contains(id)),
                    );
                }
            }
        }
        groups.push(ResonanceGroup {
            atoms: atoms.into_iter().collect(),
            bonds: bonds.into_iter().collect(),
        });
    }
    Ok(groups)
}

/// One complete indexed contributor. Atom and bond identity is retained.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResonanceContributor {
    charges: BTreeMap<AtomIndex, i8>,
    orders: BTreeMap<BondIndex, BondOrder>,
}
impl ResonanceContributor {
    /// The formal charge of every atom of the source, in ascending atom ID
    /// order.
    pub fn formal_charges(&self) -> impl ExactSizeIterator<Item = (AtomIndex, i8)> + '_ {
        self.charges.iter().map(|(&id, &q)| (id, q))
    }
    /// The localized order of every bond of the source, in ascending bond ID
    /// order.
    pub fn bond_orders(&self) -> impl ExactSizeIterator<Item = (BondIndex, BondOrder)> + '_ {
        self.orders.iter().map(|(&id, &o)| (id, o))
    }
}

/// Enumerated contributors bound by borrowing the exact source molecule. The
/// source's represented chemistry, perception, properties and stereo are
/// untouched.
#[derive(Debug)]
pub struct ResonanceStructures<'a> {
    source: Perceived<'a>,
    groups: Vec<ResonanceGroup>,
    contributors: Vec<ResonanceContributor>,
    options: ResonanceOptions,
    limit_reached: bool,
}
impl ResonanceStructures<'_> {
    /// The connected conjugated groups the contributors vary over, which
    /// differ from installed resonance delocalization.
    pub fn groups(&self) -> &[ResonanceGroup] {
        &self.groups
    }
    /// The enumerated contributors, in deterministic order.
    pub fn contributors(&self) -> &[ResonanceContributor] {
        &self.contributors
    }
    /// The options used, with [`ResonanceFlags::effective`] flags and the
    /// structure limit clamped to [`ResonanceOptions::MAX_STRUCTURES`].
    pub const fn options(&self) -> &ResonanceOptions {
        &self.options
    }
    /// The configured structure limit was reached; completeness is not claimed.
    pub const fn limit_reached(&self) -> bool {
        self.limit_reached
    }
    /// Materializes one contributor, fixes hydrogen counts and clears derived state.
    /// Bond edits prune invalid represented stereo through the ordinary editor.
    ///
    /// # Errors
    ///
    /// A [`ChemistryError`] of step
    /// [`ResonanceStructures`](PerceptionStep::ResonanceStructures):
    /// [`ChemistryErrorKind::IndexOutOfRange`] for an index beyond
    /// [`Self::contributors`], [`ChemistryErrorKind::InvalidElectronCount`]
    /// when an implicit hydrogen count does not fit a fixed count, and
    /// [`ChemistryErrorKind::Edit`] when publishing the
    /// contributor fails.
    pub fn to_topology(&self, index: usize) -> Result<Topology, ChemistryError> {
        let contributor = self.contributors.get(index).ok_or_else(|| {
            crate::perception::error::contributor_out_of_range(IndexOutOfRange::new(
                Countable::ResonanceContributor,
                index,
                self.contributors.len(),
            ))
        })?;
        let mut editor = self.source.edit();
        // The contributor states every hydrogen count itself.
        editor.set_settles(false);
        for (id, _) in self.source.atoms() {
            let h = self
                .source
                .implicit_hydrogens(id)
                .ok_or(PerceptionStep::ResonanceStructures.unknown_hydrogens(id))?;
            let mut atom = editor.atom_mut(id).expect("a source atom");
            atom.set_formal_charge(contributor.charges[&id]);
            atom.set_hydrogens(ImplicitHydrogens::Fixed(u8::try_from(h).map_err(|_| {
                PerceptionStep::ResonanceStructures.invalid_electron_count()
            })?));
        }
        for (&id, &order) in &contributor.orders {
            editor
                .set_bond_order(id, order)
                .expect("a source bond takes a contributor order");
        }
        crate::normalization::finish_draft(editor)
            .map(|(topology, _)| topology)
            .map_err(crate::perception::error::contributor_publication)
    }
}

/// Enumerates RDKit-like resonance contributors on an immutable source.
///
/// Uses the default options; [`enumerate_resonance_with()`] takes others.
///
/// Requires installed conjugation; contributors vary over its connected groups,
/// prepared here. All five RDKit flags are supported. Graph-indexed structures
/// preserve localized bond orders, even on aromatic atoms. This operation is
/// never run by default perception. Resource exhaustion returns no partial
/// result. At a contributor cutoff, exact ties use deterministic indexed
/// ordering; the selected subset can differ from RDKit's platform-dependent tie
/// ordering.
///
/// # Errors
///
/// [`TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
/// when `perception` was computed for another topology. Otherwise:
///
/// A [`ChemistryError`] of step
/// [`ResonanceStructures`](PerceptionStep::ResonanceStructures):
/// - [`ChemistryErrorKind::MissingPerception`] when conjugation is not installed.
/// - [`ChemistryErrorKind::InvalidOption`] when the structure limit
///   is one and the molecule has a conjugated group.
/// - [`ChemistryErrorKind::UnknownHydrogenCount`] for the first atom whose
///   implicit hydrogen count is unknown.
/// - [`ChemistryErrorKind::Limit`] when the search exceeds
///   [`ResonanceOptions::max_total_work`].
/// - [`ChemistryErrorKind::Cancelled`] once
///   [`ResonanceOptions::cancellation`] is requested.
/// - [`ChemistryErrorKind::UnsupportedBond`] or
///   [`ChemistryErrorKind::InvalidElectronCount`] when a group holds a bond or
///   electron count the search cannot represent.
///
/// ```
/// use kekule::{smiles, perception::resonance::enumerate_resonance};
/// let acetate = smiles::read("CC(=O)[O-]")?;
/// let perception = kekule::perception::Perception::perceive(&acetate)?;
/// let forms = enumerate_resonance(&acetate, &perception)?;
/// assert_eq!(forms.contributors().len(), 2);
/// let localized = forms.to_topology(0)?;
/// assert_eq!(localized.atom_count(), acetate.atom_count());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn enumerate_resonance<'a>(
    topology: &'a Topology,
    perception: &'a Perception,
) -> Result<ResonanceStructures<'a>, ChemistryError> {
    enumerate_resonance_with(topology, perception, &Default::default())
}

/// [`enumerate_resonance()`] under `options`.
///
/// # Errors
///
/// As [`enumerate_resonance()`].
pub fn enumerate_resonance_with<'a>(
    topology: &'a Topology,
    perception: &'a Perception,
    options: &ResonanceOptions,
) -> Result<ResonanceStructures<'a>, ChemistryError> {
    let mol = Perceived::paired(topology, perception)?;
    let mut options = options.clone();
    options.flags = options.flags.effective();
    options.max_structures = options.max_structures.min(ResonanceOptions::MAX_STRUCTURES);
    let groups = conjugated_groups(mol)?;
    if options.max_structures == 1 && !groups.is_empty() {
        return Err(crate::perception::error::invalid_structure_limit());
    }
    for id in mol.atom_indices() {
        if mol.implicit_hydrogens(id).is_none() {
            return Err(PerceptionStep::ResonanceStructures.unknown_hydrogens(id));
        }
    }
    let contributors = search::enumerate(mol, &groups, &options)?;
    let limit_reached = contributors.len() == options.max_structures;
    Ok(ResonanceStructures {
        source: mol,
        groups,
        contributors,
        options,
        limit_reached,
    })
}

/// Connected atoms and bonds: one delocalized group of installed resonance
/// perception, or one connected component of conjugated bonds that
/// contributor enumeration varies.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResonanceGroup {
    pub(crate) atoms: Vec<AtomIndex>,
    pub(crate) bonds: Vec<BondIndex>,
}

impl ResonanceGroup {
    /// A group of `bonds` and their endpoints `atoms`, both in ascending ID
    /// order, checked when a perception of a molecule takes it.
    pub const fn new(atoms: Vec<AtomIndex>, bonds: Vec<BondIndex>) -> Self {
        Self { atoms, bonds }
    }

    /// The endpoints of the group's bonds, in ascending ID order.
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.atoms
    }

    /// The group's bonds, in ascending ID order.
    pub fn bonds(&self) -> &[BondIndex] {
        &self.bonds
    }
}

/// Installed resonance delocalization: the bonds whose order differs between
/// the contributors of their group, partitioned into connected groups.
/// Contributors move one formal charge along an alternating path of
/// non-aromatic bonds, keep every octet as it is, and add no charge; see
/// [`perceive_resonance`].
///
/// Contributors are never enumerated or stored. Aromatic bonds are left to
/// aromaticity and never belong to a group.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResonancePerception {
    pub(crate) groups: Vec<ResonanceGroup>,
    pub(crate) atom_groups: BTreeMap<AtomIndex, usize>,
    pub(crate) bond_groups: BTreeMap<BondIndex, usize>,
}

impl ResonancePerception {
    /// Orders `groups` by smallest bond ID and indexes their members.
    pub(crate) fn new(mut groups: Vec<ResonanceGroup>) -> Self {
        groups.sort_by_key(|group| group.bonds.first().copied());
        let mut atom_groups = BTreeMap::new();
        let mut bond_groups = BTreeMap::new();
        for (index, group) in groups.iter().enumerate() {
            atom_groups.extend(group.atoms.iter().map(|&atom| (atom, index)));
            bond_groups.extend(group.bonds.iter().map(|&bond| (bond, index)));
        }
        Self {
            groups,
            atom_groups,
            bond_groups,
        }
    }
    /// Returns the delocalized groups, ordered by their smallest bond ID.
    pub fn groups(&self) -> &[ResonanceGroup] {
        &self.groups
    }
    /// Whether resonance delocalizes one bond.
    pub fn bond_is_delocalized(&self, bond: BondIndex) -> bool {
        self.bond_groups.contains_key(&bond)
    }
    /// Iterates the delocalized bonds in ascending ID order.
    pub fn bonds(&self) -> impl ExactSizeIterator<Item = BondIndex> + DoubleEndedIterator + '_ {
        self.bond_groups.keys().copied()
    }
    /// Returns the index of the group containing an atom, or `None` when no
    /// delocalized bond ends at it.
    pub fn atom_group(&self, atom: AtomIndex) -> Option<usize> {
        self.atom_groups.get(&atom).copied()
    }
    /// Returns the index of the group containing a bond, or `None` when the
    /// bond is not delocalized.
    pub fn bond_group(&self, bond: BondIndex) -> Option<usize> {
        self.bond_groups.get(&bond).copied()
    }
}
