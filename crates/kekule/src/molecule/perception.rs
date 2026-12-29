use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use super::{AtomIndex, BondIndex, StereoDescriptor, StereoElementId};
mod error;
mod merge;
pub use error::{PerceptionError, PerceptionErrorKind, PerceptionStep};
pub(crate) use merge::PerceptionPart;

use super::{ConjugationPerception, ResonancePerception};

/// The valence model used to produce installed valence state.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ValenceModel {
    /// RDKit-like allowed valences and hydrogen inference on localized chemistry.
    ///
    /// Zero-order and dative bonds contribute zero at both endpoints. Dative
    /// acceptor valence therefore differs from RDKit's directional bond model.
    /// Unlike RDKit, alkali, alkaline-earth, and p-block metals (Li, Be, Na,
    /// Mg, Al, K, Ca, Ga, Rb, Sr, In, Sn, Cs, Ba, Tl, Pb, Bi, Po, Fr, Ra)
    /// infer no hydrogens: a lone sodium is Na, not NaH. Nor does a hydrogen
    /// atom joined only by zero-order or dative bonds, as a hydride on iron.
    RdkitLike,
}

/// The aromaticity model used to produce installed aromaticity state.
///
/// Both models count electrons as RDKit 2026.03.3 does, over single rings and
/// connected fused subsets of up to six rings (components above 300 rings
/// only up to pairs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum AromaticityModel {
    /// RDKit's default aromaticity model, with fused systems aromatic whole:
    /// a ring subset that passes Hückel's rule makes every bond of its rings
    /// aromatic, fusion bonds included, with the endpoints of its single and
    /// double bonds. RDKit marks only the subset's perimeter, so a fusion bond
    /// whose rings are aromatic only together, such as azulene's, is aromatic
    /// here and not in RDKit. Aromatic atoms agree, except an atom in three or
    /// more rings of such a subset, which RDKit can leave out.
    RdkitLike,
    /// MDL model exactly as RDKit implements it (the OpenFF OEAroModel_MDL
    /// profile), perimeters only, so that force-field typing matches the
    /// reference toolkit.
    Mdl,
}

/// How valence perception treats states RDKit's strict property cache rejects.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum ValenceValidation {
    /// Reject invalid valence and implicit-hydrogen states.
    #[default]
    Strict,
    /// Follow RDKit's permissive rules: excess valence implies zero
    /// additional hydrogens instead of an error.
    Permissive,
}

/// The requested algorithm for selecting an installed ring set.
///
/// Whether the selection fell back to depth-first cycles is recorded
/// separately, by [`RingBasisState::used_depth_first_fallback`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RingBasisModel {
    /// RDKit-like Figueras selection and symmetrization. When the candidate
    /// search is incomplete, a deterministic depth-first cycle fallback
    /// chooses the rings instead.
    ///
    /// This follows the selected-ring model rather than promising a minimum
    /// cycle basis or that the selected rings span the complete cycle space.
    FiguerasSssrLike,
}

impl ValenceModel {
    /// The revision of this model's output that this Kekule perceives. It
    /// rises whenever the output changes for any input.
    pub const fn revision(self) -> u16 {
        match self {
            Self::RdkitLike => 1,
        }
    }
}

impl RingBasisModel {
    /// The revision of this model's output that this Kekule perceives. It
    /// rises whenever the output changes for any input.
    pub const fn revision(self) -> u16 {
        match self {
            Self::FiguerasSssrLike => 1,
        }
    }
}

impl AromaticityModel {
    /// The revision of this model's output that this Kekule perceives. It
    /// rises whenever the output changes for any input.
    pub const fn revision(self) -> u16 {
        match self {
            Self::RdkitLike | Self::Mdl => 1,
        }
    }

    /// Whether the model applies the MDL candidate and electron-count rules.
    pub(crate) const fn is_mdl(self) -> bool {
        match self {
            Self::RdkitLike => false,
            Self::Mdl => true,
        }
    }
}

/// Cycle membership indexed by a molecule's atom and bond IDs.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RingMembership {
    pub(crate) atom_flags: Vec<bool>,
    pub(crate) bond_flags: Vec<bool>,
}

impl RingMembership {
    /// Constructs detached ring membership with one flag per atom and bond ID.
    ///
    /// Lengths and references are checked when the containing [`Perception`]
    /// is installed on a molecule.
    pub fn from_flags(atom_flags: Vec<bool>, bond_flags: Vec<bool>) -> Self {
        Self {
            atom_flags,
            bond_flags,
        }
    }

    /// Returns one ring-membership flag per atom, indexed by [`AtomIndex::index`].
    pub fn atom_flags(&self) -> &[bool] {
        &self.atom_flags
    }

    /// Returns one ring-membership flag per bond, indexed by [`BondIndex::index`].
    pub fn bond_flags(&self) -> &[bool] {
        &self.bond_flags
    }

    /// Whether an atom is in a ring; `false` for an ID beyond the flags.
    pub fn atom_in_ring(&self, atom: AtomIndex) -> bool {
        self.atom_flags.get(atom.index()).copied().unwrap_or(false)
    }

    /// Whether a bond is in a ring; `false` for an ID beyond the flags.
    pub fn bond_in_ring(&self, bond: BondIndex) -> bool {
        self.bond_flags.get(bond.index()).copied().unwrap_or(false)
    }

    /// Ring atoms in ascending ID order.
    pub fn ring_atom_ids(&self) -> impl Iterator<Item = AtomIndex> + '_ {
        (0..=u32::MAX)
            .zip(self.atom_flags.iter())
            .filter_map(|(raw, in_ring)| in_ring.then_some(AtomIndex::new(raw)))
    }

    /// Ring bonds in ascending ID order.
    pub fn ring_bond_ids(&self) -> impl Iterator<Item = BondIndex> + '_ {
        (0..=u32::MAX)
            .zip(self.bond_flags.iter())
            .filter_map(|(raw, in_ring)| in_ring.then_some(BondIndex::new(raw)))
    }
}

/// One ring in an installed deterministic selected ring set.
///
/// An installed ring is one simple cycle of at least three atoms, with as many
/// bonds as atoms.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Ring {
    pub(crate) atoms: Vec<AtomIndex>,
    pub(crate) bonds: Vec<BondIndex>,
}

impl Ring {
    /// A ring of `atoms` in order around the cycle and `bonds` in ascending ID
    /// order, checked when its [`Perception`] is installed on a molecule.
    pub const fn new(atoms: Vec<AtomIndex>, bonds: Vec<BondIndex>) -> Self {
        Self { atoms, bonds }
    }

    /// The ring atoms; perception lists them in order around the cycle.
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.atoms
    }

    /// The ring bonds; perception lists them in ascending ID order.
    pub fn bonds(&self) -> &[BondIndex] {
        &self.bonds
    }
}

/// A deterministic selected ring set installed in molecule perception state.
///
/// The RDKit-like model adds symmetric alternatives to its Figueras selection
/// and may fall back to depth-first cycles. The result is not guaranteed to be
/// a minimum cycle basis or to span the complete cycle space. Cycle membership
/// is available separately through [`RingMembership`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RingSet {
    pub(crate) rings: Vec<Ring>,
}

impl RingSet {
    /// Constructs a detached selected ring set.
    ///
    /// Ring references and graph coherence are checked when the containing
    /// [`Perception`] is installed on a molecule.
    pub fn from_rings(rings: Vec<Ring>) -> Self {
        Self { rings }
    }

    /// The selected rings.
    pub fn rings(&self) -> &[Ring] {
        &self.rings
    }

    /// The number of selected rings.
    pub fn len(&self) -> usize {
        self.rings.len()
    }

    /// Whether no rings are selected, as for an acyclic molecule.
    pub fn is_empty(&self) -> bool {
        self.rings.is_empty()
    }
}

/// One installed ring basis and its provenance: the requested selection model
/// and whether the depth-first fallback replaced an incomplete candidate
/// search.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingBasisState {
    pub(crate) model: RingBasisModel,
    pub(crate) revision: u16,
    pub(crate) depth_first_fallback: bool,
    pub(crate) rings: RingSet,
}

/// Installed valence: the inferred implicit-hydrogen counts and the model and
/// validation policy that produced them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ValencePerception {
    pub(crate) model: ValenceModel,
    pub(crate) revision: u16,
    pub(crate) validation: ValenceValidation,
    pub(crate) inferred_hydrogens: BTreeMap<AtomIndex, u8>,
}

/// Installed ring membership and, when requested, a selected ring basis.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingPerception {
    pub(crate) membership: RingMembership,
    pub(crate) basis: Option<RingBasisState>,
}

/// Installed aromatic atoms and bonds and the model that perceived them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AromaticityPerception {
    pub(crate) model: AromaticityModel,
    pub(crate) revision: u16,
    pub(crate) atoms: BTreeSet<AtomIndex>,
    pub(crate) bonds: BTreeSet<BondIndex>,
}

/// Installed stereo-derived perception, currently CIP descriptor assignments.
///
/// Presence of this section records that CIP derivation completed, including
/// when no descriptors were assigned. It holds descriptors alone:
/// [`assign_rankable_cip_descriptors`](crate::stereo::cip::assign_rankable_cip_descriptors)
/// reports the elements it could not rank, and they are absent here as
/// nonstereogenic ones are.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CipPerception {
    pub(crate) revision: u16,
    pub(crate) cip_descriptors: BTreeMap<StereoElementId, StereoDescriptor>,
}

impl Default for CipPerception {
    fn default() -> Self {
        Self {
            revision: Self::REVISION,
            cip_descriptors: BTreeMap::new(),
        }
    }
}

/// Reconstructible chemistry derived from a molecule's represented graph.
///
/// Each perception step installs one section, and each section owns its
/// queries and records the model or policy that produced it:
/// [`Self::valence`], [`Self::rings`], [`Self::aromaticity`],
/// [`Self::conjugation`], [`Self::resonance`], and the CIP state
/// [`Self::cip`]. An absent section has not been perceived, or a chemical
/// edit invalidated it.
///
/// ```
/// use kekule::smiles;
/// let mut benzene = smiles::to_topology("c1ccccc1")?;
/// benzene.perceive()?;
/// let perception = benzene.perception();
/// let aromaticity = perception.aromaticity().expect("perceived");
/// assert_eq!(aromaticity.atoms().len(), 6);
/// assert_eq!(perception.rings().and_then(|rings| rings.ring_set()).map(|set| set.len()), Some(1));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Perception {
    pub(crate) valence: Option<ValencePerception>,
    pub(crate) rings: Option<RingPerception>,
    pub(crate) aromaticity: Option<AromaticityPerception>,
    pub(crate) conjugation: Option<ConjugationPerception>,
    pub(crate) resonance: Option<ResonancePerception>,
    pub(crate) cip: Option<CipPerception>,
}

impl ValencePerception {
    /// The valence model that inferred these counts.
    pub const fn model(&self) -> ValenceModel {
        self.model
    }

    /// The revision of the model that inferred these counts. Perception
    /// installs [`ValenceModel::revision`]; a native file keeps the revision
    /// it stores.
    pub const fn revision(&self) -> u16 {
        self.revision
    }

    /// The validation policy the counts were inferred under: strict
    /// perception rejected invalid valence states, permissive perception
    /// gave them zero additional hydrogens.
    pub const fn validation(&self) -> ValenceValidation {
        self.validation
    }

    /// The model's inferred count for one atom. It is the implicit count of
    /// an atom whose count is inferred and zero for a fixed count; chemical
    /// callers use
    /// [`Topology::implicit_hydrogens`](crate::topology::Topology::implicit_hydrogens), which resolves both.
    pub fn inferred_hydrogen_count(&self, atom: AtomIndex) -> Option<u8> {
        self.inferred_hydrogens.get(&atom).copied()
    }

    /// Iterates every installed inferred-hydrogen assignment.
    pub fn inferred_hydrogens(
        &self,
    ) -> impl ExactSizeIterator<Item = (AtomIndex, u8)> + DoubleEndedIterator + '_ {
        self.inferred_hydrogens
            .iter()
            .map(|(atom, count)| (*atom, *count))
    }
}

impl RingPerception {
    /// Returns complete ring membership over stable atom and bond slots.
    pub const fn membership(&self) -> &RingMembership {
        &self.membership
    }

    /// Returns the selected ring basis and its provenance, when installed.
    pub const fn basis(&self) -> Option<&RingBasisState> {
        self.basis.as_ref()
    }

    /// Returns the installed deterministic ring basis, when present.
    pub const fn ring_set(&self) -> Option<&RingSet> {
        match &self.basis {
            Some(basis) => Some(&basis.rings),
            None => None,
        }
    }
}

impl RingBasisState {
    /// A ring basis selected by `model` from a complete candidate search.
    pub const fn new(model: RingBasisModel, rings: RingSet) -> Self {
        Self {
            model,
            revision: model.revision(),
            depth_first_fallback: false,
            rings,
        }
    }

    /// A ring basis requested from `model` whose incomplete candidate search
    /// fell back to deterministic depth-first cycles.
    pub const fn with_depth_first_fallback(model: RingBasisModel, rings: RingSet) -> Self {
        Self {
            model,
            revision: model.revision(),
            depth_first_fallback: true,
            rings,
        }
    }

    /// The requested basis-selection model.
    pub const fn model(&self) -> RingBasisModel {
        self.model
    }

    /// The revision of the model that selected the rings. Perception
    /// installs [`RingBasisModel::revision`]; a native file keeps the
    /// revision it stores.
    pub const fn revision(&self) -> u16 {
        self.revision
    }

    /// Whether the candidate search was incomplete and the depth-first
    /// fallback chose the rings. A fallback basis is unsuitable for MDL
    /// aromaticity and exact SMARTS ring counts.
    pub const fn used_depth_first_fallback(&self) -> bool {
        self.depth_first_fallback
    }

    /// Returns the selected deterministic ring set.
    pub const fn ring_set(&self) -> &RingSet {
        &self.rings
    }

    /// Whether the selected rings follow the SSSR-like selection that MDL
    /// aromaticity and SMARTS ring counts require.
    pub(crate) const fn is_sssr_like(&self) -> bool {
        match self.model {
            RingBasisModel::FiguerasSssrLike => !self.depth_first_fallback,
        }
    }
}

impl AromaticityPerception {
    /// Returns the model that perceived this semantic aromaticity membership.
    pub const fn model(&self) -> AromaticityModel {
        self.model
    }

    /// The revision of the model that perceived this membership. Perception
    /// installs [`AromaticityModel::revision`]; a native file keeps the
    /// revision it stores.
    pub const fn revision(&self) -> u16 {
        self.revision
    }

    /// Whether one atom is aromatic.
    pub fn atom_is_aromatic(&self, atom: AtomIndex) -> bool {
        self.atoms.contains(&atom)
    }

    /// Whether one bond is aromatic.
    pub fn bond_is_aromatic(&self, bond: BondIndex) -> bool {
        self.bonds.contains(&bond)
    }

    /// Iterates every installed aromatic atom.
    pub fn atoms(&self) -> impl ExactSizeIterator<Item = AtomIndex> + DoubleEndedIterator + '_ {
        self.atoms.iter().copied()
    }

    /// Iterates every installed aromatic bond.
    pub fn bonds(&self) -> impl ExactSizeIterator<Item = BondIndex> + DoubleEndedIterator + '_ {
        self.bonds.iter().copied()
    }
}

impl CipPerception {
    /// The revision of Kekule's CIP rules that this Kekule assigns. It rises
    /// whenever the assigned descriptors change for any input.
    pub const REVISION: u16 = 2;

    /// The revision of the CIP rules that assigned these descriptors;
    /// perception installs [`Self::REVISION`].
    pub const fn revision(&self) -> u16 {
        self.revision
    }

    /// Iterates every installed CIP descriptor assignment.
    pub fn cip_descriptors(
        &self,
    ) -> impl ExactSizeIterator<Item = (StereoElementId, StereoDescriptor)> + DoubleEndedIterator + '_
    {
        self.cip_descriptors
            .iter()
            .map(|(element, descriptor)| (*element, *descriptor))
    }

    /// Returns the installed descriptor for one stereo element, when assigned.
    pub fn cip_descriptor(&self, element: StereoElementId) -> Option<StereoDescriptor> {
        self.cip_descriptors.get(&element).copied()
    }
}

impl Perception {
    /// Installed valence, or `None` before valence perception.
    pub const fn valence(&self) -> Option<&ValencePerception> {
        self.valence.as_ref()
    }

    /// Installed ring membership and basis, or `None` before ring perception.
    pub const fn rings(&self) -> Option<&RingPerception> {
        self.rings.as_ref()
    }

    /// Installed aromaticity, or `None` before aromaticity perception.
    pub const fn aromaticity(&self) -> Option<&AromaticityPerception> {
        self.aromaticity.as_ref()
    }

    /// Installed conjugation, including a successfully computed empty set.
    pub const fn conjugation(&self) -> Option<&ConjugationPerception> {
        self.conjugation.as_ref()
    }

    /// Installed resonance delocalization, or `None` before resonance
    /// perception: the bonds whose order differs between contributors, in
    /// connected groups. Default perception installs it.
    pub const fn resonance(&self) -> Option<&ResonancePerception> {
        self.resonance.as_ref()
    }

    /// Installed CIP state, including a successful derivation that assigned
    /// no descriptors.
    pub const fn cip(&self) -> Option<&CipPerception> {
        self.cip.as_ref()
    }

    /// The limits of the installed sections: perception that succeeded but
    /// is less complete than its model intends. Empty for complete
    /// perception. Applications show these beside the perceived results.
    pub fn warnings(&self) -> Vec<PerceptionWarning> {
        let mut warnings = Vec::new();
        if self
            .rings
            .as_ref()
            .and_then(RingPerception::basis)
            .is_some_and(RingBasisState::used_depth_first_fallback)
        {
            warnings.push(PerceptionWarning::RingBasisFallback);
        }
        warnings
    }
}

/// A limit of installed perception that leaves it valid but incomplete, as
/// [`Perception::warnings`] reports.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum PerceptionWarning {
    /// The smallest-ring search was incomplete, as in some cage compounds,
    /// and the ring set is depth-first cycles
    /// ([`RingBasisState::used_depth_first_fallback`]). RDKit-like
    /// aromaticity, canonical ranking, and stereo perception read that set,
    /// so a ring outside it is not perceived aromatic. MDL aromaticity and
    /// SMARTS ring counts refuse the set.
    RingBasisFallback,
}

impl fmt::Display for PerceptionWarning {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::RingBasisFallback => formatter.write_str(
                "The smallest-ring search did not finish. The ring set is depth-first cycles.",
            ),
        }
    }
}

#[cfg(test)]
mod tests;
