use super::*;
use crate::failure::{LimitExceeded, Resource};
use std::borrow::Cow;
use std::fmt;

/// Bounds for exact graph-symmetry searches used by stereo perception.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StereoSearchOptions {
    max_atoms: usize,
    max_search_states: usize,
}

impl StereoSearchOptions {
    /// Maximum analysis vertices, including non-graph hydrogens.
    pub const fn max_atoms(&self) -> usize {
        self.max_atoms
    }

    /// Sets [`Self::max_atoms`].
    ///
    /// # Errors
    ///
    /// [`StereoSearchError::InvalidLimit`] when `max_atoms` is zero.
    pub fn with_max_atoms(mut self, max_atoms: usize) -> Result<Self, StereoSearchError> {
        if max_atoms == 0 {
            return Err(StereoSearchError::InvalidLimit {
                resource: Resource::Atoms,
                limit: max_atoms,
            });
        }
        self.max_atoms = max_atoms;
        Ok(self)
    }

    /// Maximum trial atom mappings across all sites and refinement rounds.
    pub const fn max_search_states(&self) -> usize {
        self.max_search_states
    }

    /// Sets [`Self::max_search_states`].
    ///
    /// # Errors
    ///
    /// [`StereoSearchError::InvalidLimit`] when `max_search_states` is zero.
    pub fn with_max_search_states(
        mut self,
        max_search_states: usize,
    ) -> Result<Self, StereoSearchError> {
        if max_search_states == 0 {
            return Err(StereoSearchError::InvalidLimit {
                resource: Resource::SearchStates,
                limit: max_search_states,
            });
        }
        self.max_search_states = max_search_states;
        Ok(self)
    }
}

impl StereoSearchOptions {
    /// The [`Default`] bound of [`Self::max_atoms`].
    pub const DEFAULT_MAX_ATOMS: usize = 4_096;
    /// The [`Default`] bound of [`Self::max_search_states`].
    pub const DEFAULT_MAX_SEARCH_STATES: usize = 1_000_000;
}

impl Default for StereoSearchOptions {
    fn default() -> Self {
        Self {
            max_atoms: Self::DEFAULT_MAX_ATOMS,
            max_search_states: Self::DEFAULT_MAX_SEARCH_STATES,
        }
    }
}

/// Why a bounded stereo symmetry search failed.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum StereoSearchError {
    /// A configured bound is zero.
    InvalidLimit {
        /// The bounded resource.
        resource: Resource,
        /// The configured bound.
        limit: usize,
    },
    /// Perceiving the analysed molecule failed; see the source.
    Perception(crate::algorithms::PerceptionError),
    /// Represented stereo is invalid; see the source.
    InvalidStereo(StereoValidationError),
    /// The search exceeded [`StereoSearchOptions::max_atoms`] or
    /// [`StereoSearchOptions::max_search_states`].
    LimitExceeded(LimitExceeded),
}

impl fmt::Display for StereoSearchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidLimit { resource, limit } => write!(
                f,
                "The stereo search limit on {resource} is {limit}. Set a positive limit."
            ),
            Self::Perception(_) => {
                f.write_str("Cannot perceive the molecule for the stereo search.")
            }
            Self::InvalidStereo(_) => f.write_str("The represented stereo is invalid."),
            Self::LimitExceeded(limit) => {
                write!(f, "The stereo search exceeded its {}.", limit.describe())
            }
        }
    }
}

impl std::error::Error for StereoSearchError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Perception(error) => Some(error),
            Self::InvalidStereo(error) => Some(error),
            _ => None,
        }
    }
}

/// `mol` with the default profile's valence, rings and aromaticity: itself
/// when they are installed at this Kekule's revisions, otherwise a perceived
/// copy.
pub(crate) fn prepared(mol: &Molecule) -> Result<Cow<'_, Molecule>, StereoSearchError> {
    let perception = mol.perception();
    if crate::algorithms::has_default_valence(perception)
        && crate::algorithms::has_default_aromaticity(perception)
        && crate::algorithms::default_ring_set(perception).is_some()
    {
        Ok(Cow::Borrowed(mol))
    } else {
        let mut perceived = mol.clone();
        perceived
            .perceive()
            .map_err(StereoSearchError::Perception)?;
        Ok(Cow::Owned(perceived))
    }
}

/// Finds tetrahedral and double-bond candidates using exact symmetry checks
/// bounded by `options`. This operation never modifies represented chemistry
/// or installs perception on the source molecule.
///
/// Installed valence, rings and aromaticity are reused when they are the
/// default profile's at this Kekule's revisions; otherwise the default profile
/// is computed on a temporary copy. Graph hydrogens and known
/// non-graph hydrogens are equivalent in the analysis. Atom maps are ignored.
///
/// Neutral, closed-shell three-coordinate nitrogen requires three single-bond,
/// non-aromatic ligand directions and either a bridgehead of a small cage
/// (as below), whatever its neighbors (Tröger's base, 2-quinuclidone), or,
/// without a conjugated attachment, the RDKit-like bridgehead criterion on
/// the selected ring set or a three-membered ring. This models inversion eligibility, not kinetic stability. A
/// protonated nitrogen with a hydrogen ligand (`R3NH+`) exchanges it and
/// inverts, so it is a candidate only where its neutral amine would be. A
/// hydrogen ligand is treated identically whether declared, inferred, or
/// represented as an atom. Three-coordinate charged/radical nitrogen remains
/// outside the lone-pair model.
///
/// Terminal O, S, Se or Te ligands of a P, As, Sb, S, Se or Te center that
/// differ only by a single or double bond, charge 0 or -1, and at most one
/// hydrogen or metal are one ligand, as proton transfer, resonance and ionic
/// metal bonds interchange them: phosphates, phosphonates, phosphinic and sulfinic acids and their
/// anions have no stereocenter there, while phosphorothioates, isotope
/// labels, sulfoxides and sulfinate esters keep theirs.
///
/// A site is excluded only after proving an orientation-reversing automorphism
/// that preserves other stereo constraints. Unspecified sites are held fixed,
/// including their local orientation, so dependent ring stereo is retained.
/// Bridgeheads of a small cage are the exception: two bridgeheads joined by
/// three bridges, every two of which close a ring of at most eight atoms, or
/// by a bond and two paths closing rings of at most four atoms, invert only
/// together, so testing one leaves the other free, and a proof removes the
/// whole cage. The bridgeheads of quinuclidine, DABCO, norbornane,
/// bicyclo[2.2.2]octane, adamantane and cubane are therefore no candidates;
/// bridgeheads that only a symmetry exchanging them relates (tropane) keep
/// their candidates.
/// Removed sites cease to constrain subsequent rounds. Specified absolute
/// centers can be exchanged only with matching configuration; this distinguishes
/// homomorphic and enantiomorphic ligands. Enhanced groups may be exchanged only
/// as whole groups of the same kind, with a consistent joint inversion. The group
/// containing the tested site remains fixed while testing that site's redundancy.
/// Axial assertions and groups containing unclassified members are conservatively
/// held fixed; these cannot provide a proof based on only part of a relationship.
/// Exhaustion is an error, never evidence of equivalence or stereogenicity.
///
/// Cumulenes whose chain atoms are carbon with no hydrogens, whose chain
/// bonds lie in no ring smaller than eight atoms, and whose ends bear two
/// substituents each, are candidates as double bonds are: an odd number of
/// cumulated double bonds (butatriene) has cis/trans stereo named by its
/// middle bond, an even number (allene, pentatetraene) an axis named by its
/// middle atom.
///
/// Candidates are tetrahedral centers in atom order, then double bonds in
/// bond order, then odd cumulenes by middle bond and allenes in the order of
/// their chains' first bonds.
///
/// # Errors
///
/// - [`StereoSearchError::LimitExceeded`] when the molecule has more than
///   [`StereoSearchOptions::max_atoms`] atoms or the symmetry search exceeds
///   [`StereoSearchOptions::max_search_states`].
/// - [`StereoSearchError::InvalidStereo`] when represented stereo fails
///   stereo validation.
/// - [`StereoSearchError::Perception`] when perceiving the temporary copy
///   fails.
pub fn detect_stereo_candidates(
    mol: &Molecule,
    options: StereoSearchOptions,
) -> Result<Vec<StereoCandidate>, StereoSearchError> {
    if mol.atom_count() > options.max_atoms {
        return Err(StereoSearchError::LimitExceeded(LimitExceeded::new(
            Resource::Atoms,
            options.max_atoms,
            mol.atom_count(),
        )));
    }
    crate::molecule::validate_represented_stereo(mol.graph())
        .map_err(StereoSearchError::InvalidStereo)?;
    let perceived = prepared(mol)?;
    let mol = perceived.as_ref();
    let mut candidates = tetrahedral_candidates(mol);
    candidates.extend(double_bond_candidates(mol));
    candidates.extend(cumulene_candidates(mol));
    super::symmetry::filter(mol, candidates, options)
}

/// Stereo assertions removed by explicit chemical cleanup.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StereoCleanupReport {
    pub(crate) removed_elements: Vec<StereoElementId>,
    pub(crate) unclassified_elements: Vec<StereoElementId>,
}

impl StereoCleanupReport {
    /// The removed stereo elements, in element order. Their IDs refer to the
    /// editor before cleanup.
    pub fn removed_elements(&self) -> &[StereoElementId] {
        &self.removed_elements
    }

    /// Assertions whose local geometry is outside this cleanup model. These
    /// are preserved, not classified as chemically invalid from their absence
    /// in the candidate set.
    pub fn unclassified_elements(&self) -> &[StereoElementId] {
        &self.unclassified_elements
    }
}

/// Removes chemically ineligible or symmetry-degenerate tetrahedral,
/// double-bond and allene assertions in an explicit, transactional editor
/// operation.
///
/// Surviving assertions retain their carrier ordering and configuration. Group
/// membership is pruned by the normal checked editor operations. Unsupported
/// local geometries and axial assertions are reported as unclassified and
/// preserved. Default perception and parsing never invoke this operation.
/// Failure leaves the editor, its properties and installed perception untouched.
///
/// # Errors
///
/// The errors of [`detect_stereo_candidates`] for the editor's working
/// molecule.
pub fn cleanup_stereo(
    editor: &mut MoleculeEditor,
    options: StereoSearchOptions,
) -> Result<StereoCleanupReport, StereoSearchError> {
    let report = stereo_cleanup_plan(editor, options)?;
    if !report.removed_elements.is_empty() {
        let mut staged = editor.clone();
        for &id in &report.removed_elements {
            staged
                .remove_stereo_element(id)
                .expect("collected live stereo element");
        }
        *editor = staged;
    }
    Ok(report)
}

/// The assertions [`cleanup_stereo`] removes from `editor` and those it
/// leaves unclassified, without changing the editor.
pub(crate) fn stereo_cleanup_plan(
    editor: &MoleculeEditor,
    options: StereoSearchOptions,
) -> Result<StereoCleanupReport, StereoSearchError> {
    let (snapshot, compaction) = editor.snapshot();
    let candidates = detect_stereo_candidates(&snapshot, options)?;
    let perceived = prepared(&snapshot)?;
    let mut unclassified_elements = Vec::new();
    let removed_elements: Vec<_> = editor
        .stereo_elements()
        .filter_map(|(id, element)| {
            let eligible = match &element.kind {
                StereoElementKind::Tetrahedral(stereo)
                    if unclassified_tetrahedral_geometry(&perceived, compaction.atom(stereo.center)) =>
                {
                    unclassified_elements.push(id);
                    true
                }
                StereoElementKind::Tetrahedral(stereo) => candidates.iter().any(|candidate| {
                    matches!(candidate,
                StereoCandidate::Tetrahedral { center, .. } if *center == compaction.atom(stereo.center))
                }),
                StereoElementKind::DoubleBond(stereo) => candidates.iter().any(|candidate| {
                    matches!(candidate,
                StereoCandidate::DoubleBond { bond, .. } if *bond == compaction.bond(stereo.bond))
                }),
                StereoElementKind::Allene(stereo) => candidates.iter().any(|candidate| {
                    matches!(candidate,
                StereoCandidate::Allene { center, .. } if *center == compaction.atom(stereo.center))
                }),
                StereoElementKind::Axis(_) => {
                    unclassified_elements.push(id);
                    true
                }
            };
            (!eligible).then_some(id)
        })
        .collect();
    Ok(StereoCleanupReport {
        removed_elements,
        unclassified_elements,
    })
}
