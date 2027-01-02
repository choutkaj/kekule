use super::*;
use crate::perception::Perceived;
use crate::perception::Perception;
use kekule_core::diagnostics::{LimitExceeded, Resource};
use kekule_core::stereo::StereoElementId;
use kekule_core::stereo::StereoElementKind;
use kekule_core::topology::Rewrite;

/// Bounds for exact graph-symmetry searches used by stereo perception.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StereoSearchOptions {
    /// Maximum analysis vertices, including non-graph hydrogens. Must not be
    /// zero.
    pub max_atoms: usize,
    /// Maximum trial atom mappings across all sites and refinement rounds.
    /// Must not be zero.
    pub max_search_states: usize,
}

impl StereoSearchOptions {
    /// Fails with
    /// [`ChemistryErrorKind::InvalidOption`](crate::diagnostics::ChemistryErrorKind::InvalidOption)
    /// for a zero bound.
    pub(crate) fn check(&self) -> Result<(), ChemistryError> {
        if self.max_atoms == 0 {
            return Err(crate::stereo::cleanup::error::invalid_limit(
                Resource::Atoms,
                self.max_atoms,
            ));
        }
        if self.max_search_states == 0 {
            return Err(crate::stereo::cleanup::error::invalid_limit(
                Resource::SearchStates,
                self.max_search_states,
            ));
        }
        Ok(())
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

/// Options of [`detect_stereo_candidates`]: the symmetry search bounds and
/// the perception it reads.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct StereoDetectionOptions<'a> {
    /// Bounds of the symmetry search.
    pub search: StereoSearchOptions,
    /// The perception of the molecule, which a caller that already
    /// perceived it passes to skip perceiving it again. It is read as given,
    /// so its models decide aromaticity and ring membership. One without
    /// valence, aromaticity or a complete ring set is not read: the molecule
    /// is perceived as without one.
    pub perception: Option<&'a Perception>,
}

/// The default profile's perception of `mol`, which stereo perception reads.
pub(crate) fn prepared(mol: &Topology) -> Result<Perception, ChemistryError> {
    Perception::perceive(mol).map_err(crate::stereo::cleanup::error::perception)
}

/// Finds tetrahedral and double-bond candidates using exact symmetry checks
/// bounded by the options. This operation never modifies represented chemistry.
///
/// Uses the default options; [`detect_stereo_candidates_with()`] takes others.
///
/// Valence, rings and aromaticity are read from
/// [`StereoDetectionOptions::perception`], or perceived with
/// [`Perception::perceive`] for the analysis and then dropped. Graph hydrogens and
/// known non-graph hydrogens are equivalent in the analysis. Atom maps are ignored.
///
/// Neutral, closed-shell three-coordinate nitrogen requires three single-bond,
/// non-aromatic ligand directions and either a bridgehead of a small cage (as
/// below), whatever its neighbors (Tröger's base, 2-quinuclidone), or, without
/// a conjugated attachment, the RDKit-like bridgehead criterion on the selected
/// ring set or a three-membered ring. This models inversion eligibility, not
/// kinetic stability. A protonated nitrogen with a hydrogen ligand (`R3NH+`)
/// exchanges it and inverts, so it is a candidate only where its neutral amine
/// would be. A hydrogen ligand is treated identically whether declared,
/// inferred, or represented as an atom. Three-coordinate charged/radical
/// nitrogen remains outside the lone-pair model.
///
/// Terminal O, S, Se or Te ligands of a P, As, Sb, S, Se or Te center that
/// differ only by a single or double bond, charge 0 or -1, and at most one
/// hydrogen or metal are one ligand, as proton transfer, resonance and ionic
/// metal bonds interchange them: phosphates, phosphonates, phosphinic and
/// sulfinic acids and their anions have no stereocenter there, while
/// phosphorothioates, isotope labels, sulfoxides and sulfinate esters keep
/// theirs.
///
/// A site is excluded only after proving an orientation-reversing automorphism
/// that preserves other stereo constraints. Unspecified sites are held fixed,
/// including their local orientation, so dependent ring stereo is retained.
/// Bridgeheads of a small cage are the exception: two bridgeheads joined by
/// three bridges, every two of which close a ring of at most eight atoms, or by
/// a bond and two paths closing rings of at most four atoms, invert only
/// together, so testing one leaves the other free, and a proof removes the
/// whole cage. The bridgeheads of quinuclidine, DABCO, norbornane,
/// bicyclo[2.2.2]octane, adamantane and cubane are therefore no candidates;
/// bridgeheads that only a symmetry exchanging them relates (tropane) keep
/// their candidates. Removed sites cease to constrain subsequent rounds.
/// Specified absolute centers can be exchanged only with matching
/// configuration; this distinguishes homomorphic and enantiomorphic ligands.
/// Enhanced groups may be exchanged only as whole groups of the same kind, with
/// a consistent joint inversion. The group containing the tested site remains
/// fixed while testing that site's redundancy. Axial assertions and groups
/// containing unclassified members are conservatively held fixed; these cannot
/// provide a proof based on only part of a relationship. Exhaustion is an
/// error, never evidence of equivalence or stereogenicity.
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
/// - [`ChemistryErrorKind::InvalidOption`](crate::diagnostics::ChemistryErrorKind::InvalidOption)
///   when a bound of [`StereoDetectionOptions::search`] is zero.
/// - [`ChemistryErrorKind::TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
///   when the options' perception was computed for another topology layout.
/// - [`ChemistryErrorKind::Limit`](crate::diagnostics::ChemistryErrorKind::Limit)
///   when the molecule has more than [`StereoSearchOptions::max_atoms`] atoms
///   or the symmetry search exceeds [`StereoSearchOptions::max_search_states`].
/// - [`ChemistryErrorKind::InvalidStereo`](crate::diagnostics::ChemistryErrorKind::InvalidStereo)
///   when represented stereo fails stereo validation.
/// - [`ChemistryErrorKind::Perception`](crate::diagnostics::ChemistryErrorKind::Perception)
///   when perceiving the molecule fails.
pub fn detect_stereo_candidates(mol: &Topology) -> Result<Vec<StereoCandidate>, ChemistryError> {
    detect_stereo_candidates_with(mol, &Default::default())
}

/// [`detect_stereo_candidates()`] under `options`.
///
/// # Errors
///
/// As [`detect_stereo_candidates()`].
pub fn detect_stereo_candidates_with(
    mol: &Topology,
    options: &StereoDetectionOptions<'_>,
) -> Result<Vec<StereoCandidate>, ChemistryError> {
    options.search.check()?;
    let supplied = options
        .perception
        .map(|perception| {
            Perceived::new(mol, perception).map_err(ChemistryError::topology_mismatch)
        })
        .transpose()?;
    let options = options.search;
    if mol.atom_count() > options.max_atoms {
        return Err(crate::stereo::cleanup::error::limit_exceeded(
            LimitExceeded::new(Resource::Atoms, options.max_atoms, mol.atom_count()),
        ));
    }
    kekule_core::topology::validate_represented_stereo(mol)
        .map_err(crate::stereo::cleanup::error::invalid_stereo)?;
    let complete = supplied.filter(|supplied| {
        let perception = supplied.perception();
        perception.valence().is_some()
            && perception.aromaticity().is_some()
            && crate::perception::complete_ring_set(perception).is_some()
    });
    let computed;
    let mol = match complete {
        Some(supplied) => supplied,
        None => {
            computed = prepared(mol)?;
            Perceived::unchecked(mol, &computed)
        }
    };
    super::symmetry::filter(mol, local_candidates(mol), options)
}

/// The candidates of `mol` by the local rules alone, in the order
/// [`detect_stereo_candidates`] lists them, before its symmetry analysis.
fn local_candidates(mol: Perceived<'_>) -> Vec<StereoCandidate> {
    let mut candidates = tetrahedral_candidates(mol);
    candidates.extend(double_bond_candidates(mol));
    candidates.extend(cumulene_candidates(mol));
    candidates
}

/// Stereo assertions removed by explicit chemical cleanup.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StereoCleanupReport {
    /// The removed stereo elements, in element order. Their IDs refer to the
    /// molecule before cleanup.
    pub removed_elements: Vec<StereoElementId>,
    /// Assertions whose local geometry is outside this cleanup model, by
    /// their IDs in the molecule before cleanup. These are preserved, not
    /// classified as chemically invalid from their absence in the candidate
    /// set.
    pub unclassified_elements: Vec<StereoElementId>,
}

/// Removes chemically ineligible or symmetry-degenerate tetrahedral,
/// double-bond and allene assertions, into a new topology.
///
/// Uses the default options; [`cleanup_stereo_with()`] takes others.
///
/// Surviving assertions retain their carrier ordering and configuration. Group
/// membership is pruned by the normal checked editor operations. Unsupported
/// local geometries and axial assertions are reported as unclassified and
/// preserved. Default perception and parsing never invoke this operation.
///
/// # Errors
///
/// The errors of [`detect_stereo_candidates`] for `molecule`, and
/// [`ChemistryErrorKind::Edit`](crate::diagnostics::ChemistryErrorKind::Edit)
/// when the topology without the removed assertions cannot be finished.
pub fn cleanup_stereo(molecule: &Topology) -> Result<Rewrite<StereoCleanupReport>, ChemistryError> {
    cleanup_stereo_with(molecule, &Default::default())
}

/// [`cleanup_stereo()`] under `options`.
///
/// # Errors
///
/// As [`cleanup_stereo()`].
pub fn cleanup_stereo_with(
    molecule: &Topology,
    options: &StereoSearchOptions,
) -> Result<Rewrite<StereoCleanupReport>, ChemistryError> {
    options.check()?;
    let report = plan_stereo_cleanup(molecule, options)?;
    let (published, map) = apply_stereo_cleanup(molecule, &report)?;
    Ok(Rewrite {
        topology: published,
        edit_map: map,
        report,
    })
}

/// `molecule` without the elements `report` removes, as [`cleanup_stereo`]
/// publishes it.
pub(crate) fn apply_stereo_cleanup(
    molecule: &Topology,
    report: &StereoCleanupReport,
) -> Result<(Topology, EditMap), ChemistryError> {
    let mut editor = molecule.edit();
    for &id in &report.removed_elements {
        editor
            .remove_stereo_element(id)
            .expect("collected live stereo element");
    }
    crate::normalization::finish_draft(editor)
        .map_err(crate::stereo::cleanup::error::could_not_finish)
}

/// What [`cleanup_stereo`] removes from `molecule` and what it leaves
/// unclassified, without removing it: the plan a caller applies through
/// [`TopologyEditor::remove_stereo_element`](kekule_core::topology::TopologyEditor::remove_stereo_element),
/// as readers do for a draft's [working
/// state](kekule_core::topology::TopologyEditor::as_topology).
///
/// ```
/// use kekule::smiles;
/// use kekule::stereo::cleanup::plan_stereo_cleanup;
///
/// // Neopentane's central carbon has four methyl groups: no stereocenter.
/// let neopentane = smiles::read("C[C@](C)(C)C")?;
/// let plan = plan_stereo_cleanup(&neopentane, &Default::default())?;
/// assert_eq!(plan.removed_elements.len(), neopentane.stereo_elements().count());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// The errors of [`detect_stereo_candidates`] for `molecule`.
pub fn plan_stereo_cleanup(
    molecule: &Topology,
    options: &StereoSearchOptions,
) -> Result<StereoCleanupReport, ChemistryError> {
    plan(molecule, None, *options, false)
}

/// What identity outputs leave out of `molecule`: the elements
/// [`plan_stereo_cleanup`] removes under the default bounds, as its report
/// lists them, or nothing where its search cannot remove anything.
///
/// The plan removes a stated element whose focus the local rules refuse, or
/// whose symmetry site the search proves reversible, with the sites of its
/// cage ([`super::symmetry::filter`]). The search starts only from a site
/// whose carriers refining the constitution leaves tied, so when every
/// stated element has a local candidate whose site refining tells apart,
/// caged with no tied site, nothing is removed and no search runs. Then
/// the report lists no removals, even where the search would have exceeded
/// its bounds; an error of the plan likewise removes nothing.
///
/// `perception` is read when [`Perception::perceive`] computed it for `molecule`,
/// the profile the plan perceives; otherwise the plan perceives.
pub(crate) fn plan_for_identity(
    molecule: &Topology,
    perception: Option<&Perception>,
) -> Result<StereoCleanupReport, ChemistryError> {
    plan(molecule, perception, StereoSearchOptions::default(), true)
}

/// The identity plan of `molecule` ([`plan_for_identity`]) with its
/// default perception, and whether it settled without the symmetry search.
#[cfg(feature = "test-support")]
#[doc(hidden)]
pub fn identity_plan(molecule: &Topology) -> Result<(StereoCleanupReport, bool), ChemistryError> {
    let perception =
        Perception::perceive(molecule).map_err(crate::stereo::cleanup::error::perception)?;
    let report = plan_for_identity(molecule, Some(&perception))?;
    let analysed = Perceived::unchecked(molecule, &perception);
    let settled = settled_without_search(analysed, StereoSearchOptions::default())?.is_some();
    Ok((report, settled))
}

/// [`plan_stereo_cleanup`], reading `given` when it is the default profile
/// of `molecule`, and with `settle_without_search`, as
/// [`plan_for_identity`].
fn plan(
    molecule: &Topology,
    given: Option<&Perception>,
    options: StereoSearchOptions,
    settle_without_search: bool,
) -> Result<StereoCleanupReport, ChemistryError> {
    options.check()?;
    let atom = |atom| atom;
    let snapshot_bond = |bond| bond;
    // Detection's own checks come before perception, as they do there, so
    // that detection can read the default perception computed here.
    if molecule.atom_count() > options.max_atoms {
        return Err(crate::stereo::cleanup::error::limit_exceeded(
            LimitExceeded::new(Resource::Atoms, options.max_atoms, molecule.atom_count()),
        ));
    }
    kekule_core::topology::validate_represented_stereo(molecule)
        .map_err(crate::stereo::cleanup::error::invalid_stereo)?;
    let computed;
    let perception = match given.filter(|given| given.default_profile && given.fits(molecule)) {
        Some(given) => given,
        None => {
            computed = prepared(molecule)?;
            &computed
        }
    };
    let candidates = if settle_without_search {
        // Detection with the default profile as its perception, up to its
        // symmetry analysis.
        let complete = perception.valence().is_some()
            && perception.aromaticity().is_some()
            && crate::perception::complete_ring_set(perception).is_some();
        let recomputed;
        let analysed = if complete {
            Perceived::unchecked(molecule, perception)
        } else {
            recomputed = prepared(molecule)?;
            Perceived::unchecked(molecule, &recomputed)
        };
        match settled_without_search(analysed, options)? {
            Some(candidates) => candidates,
            None => super::symmetry::filter(analysed, local_candidates(analysed), options)?,
        }
    } else {
        detect_stereo_candidates_with(
            molecule,
            &StereoDetectionOptions {
                search: options,
                perception: Some(perception),
            },
        )?
    };
    let perceived = Perceived::unchecked(molecule, perception);
    let mut unclassified_elements = Vec::new();
    let removed_elements: Vec<_> = molecule
        .stereo_elements()
        .filter_map(|(id, element)| {
            let eligible = match &element.kind {
                StereoElementKind::Tetrahedral(stereo)
                    if unclassified_tetrahedral_geometry(perceived, atom(stereo.center)) =>
                {
                    unclassified_elements.push(id);
                    true
                }
                StereoElementKind::Tetrahedral(stereo) => candidates.iter().any(|candidate| {
                    matches!(candidate,
                StereoCandidate::Tetrahedral { center, .. } if *center == atom(stereo.center))
                }),
                StereoElementKind::DoubleBond(stereo) => candidates.iter().any(|candidate| {
                    matches!(candidate,
                StereoCandidate::DoubleBond { bond, .. } if *bond == snapshot_bond(stereo.bond))
                }),
                StereoElementKind::Allene(stereo) => candidates.iter().any(|candidate| {
                    matches!(candidate,
                StereoCandidate::Allene { center, .. } if *center == atom(stereo.center))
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

/// Candidates that keep every stated element of `mol`, when the symmetry
/// search provably removes none of them
/// ([`super::symmetry::keeps_without_search`]): the local candidates of the
/// stated centers, or of every atom when a stated center could lie in a
/// cage, with every double-bond and cumulene candidate. `None` when the
/// search must decide.
fn settled_without_search(
    mol: Perceived<'_>,
    options: StereoSearchOptions,
) -> Result<Option<Vec<StereoCandidate>>, ChemistryError> {
    let centers: Vec<_> = (mol.stereo_elements())
        .filter_map(|(_, element)| match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => Some(stereo.center),
            _ => None,
        })
        .collect();
    let candidates = if (centers.iter()).any(|&center| super::symmetry::may_be_caged(mol, center)) {
        local_candidates(mol)
    } else {
        let mut candidates: Vec<_> = (centers.iter())
            .filter_map(|&center| tetrahedral_candidate(mol, center))
            .collect();
        candidates.extend(double_bond_candidates(mol));
        candidates.extend(cumulene_candidates(mol));
        candidates
    };
    Ok(match stated_sites(mol, &candidates) {
        Some(stated)
            if super::symmetry::keeps_without_search(mol, &candidates, &stated, options)? =>
        {
            Some(candidates)
        }
        _ => None,
    })
}

/// The candidates among `candidates` that the plan keeps the stated elements
/// of `mol` by: for each element it judges by candidates, every candidate of
/// its focus. `None` when some such element has no candidate, which the plan
/// removes whatever the search finds.
fn stated_sites(mol: Perceived<'_>, candidates: &[StereoCandidate]) -> Option<Vec<usize>> {
    let mut sites = Vec::new();
    for (_, element) in mol.stereo_elements() {
        let matches = |candidate: &StereoCandidate| match (&element.kind, candidate) {
            (
                StereoElementKind::Tetrahedral(stereo),
                StereoCandidate::Tetrahedral { center, .. },
            ) => *center == stereo.center,
            (StereoElementKind::DoubleBond(stereo), StereoCandidate::DoubleBond { bond, .. }) => {
                *bond == stereo.bond
            }
            (StereoElementKind::Allene(stereo), StereoCandidate::Allene { center, .. }) => {
                *center == stereo.center
            }
            _ => false,
        };
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo)
                if unclassified_tetrahedral_geometry(mol, stereo.center) => {}
            StereoElementKind::Axis(_) => {}
            _ => {
                let before = sites.len();
                sites.extend((0..candidates.len()).filter(|&i| matches(&candidates[i])));
                if sites.len() == before {
                    return None;
                }
            }
        }
    }
    Some(sites)
}
