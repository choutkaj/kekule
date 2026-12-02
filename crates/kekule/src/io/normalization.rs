use crate::diagnostics::{LimitExceeded, Resource};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use crate::algorithms::StereoViolation;
use crate::molecule::{
    canonicalize_represented_chemistry, Atom, AtomId, BondId, BondOrder, Graph, ImplicitHydrogens,
    MoleculeEditor, MoleculeError, SlotLiveness,
};
use crate::stereo::StereoElementId;

use super::source_stereo::{
    normalize_source_stereo, SourceStereoBondMark, SourceStereoBondMarkKind,
};

const MAX_AROMATIC_LOCALIZATION_MATCHING_STATES: usize = 100_000;

/// Failure to publish Kekule's canonical represented chemistry.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum NormalizationError {
    /// Source-aromatic bonds cannot be localized under the fixed rules.
    InvalidAromaticRepresentation(AtomId),
    /// Imported aromatic localization exhausted its deterministic search budget.
    AromaticLocalizationLimit {
        /// The first atom of the component being localized.
        atom: AtomId,
        /// The exceeded bound of examined matching states.
        limit: LimitExceeded,
    },
    /// Source-declared stereo could not be represented canonically.
    SourceStereo(SourceStereoNormalizationError),
}

/// Successful sidecar output from representation normalization.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct NormalizationReport {
    /// Canonical stereo elements created from source bond marks.
    pub created_stereo_elements: Vec<StereoElementId>,
    /// Nonfatal source-representation diagnostics.
    pub warnings: Vec<NormalizationWarning>,
}

/// Nonfatal source-representation diagnostic emitted during normalization.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum NormalizationWarning {
    /// Wedge marks have missing/degenerate geometry or conflicting orientations.
    /// No configuration is invented; even a single mark can be ambiguous.
    AmbiguousTetrahedralWedgeMarks { center: AtomId, mark_count: usize },
    /// Axis wedge marks assert incompatible configurations. Connectivity and
    /// unrelated stereo are retained, but no axis configuration is invented.
    ConflictingAtropisomericWedgeMarks { axis: BondId, mark_count: usize },
    /// A wedge, hash, or wavy mark on this bond marks no stereo center or
    /// axis, as one drawn from a methyl, methylene, or trigonal atom does.
    /// The mark is dropped.
    StrayWedge { bond: BondId },
    /// The wedge, hash, or wavy mark on `bond` marks stereo at `atom` that
    /// kekule cannot represent. The mark is dropped, and the stereo is lost.
    UnrepresentableWedgeStereo {
        atom: AtomId,
        bond: BondId,
        reason: UnrepresentableStereoReason,
    },
    /// The directional mark on this bond has no partner across a double bond
    /// that can have E/Z. The mark is dropped.
    UnpairedDirectionalBondMark { bond: BondId },
}

/// Why kekule cannot represent the stereo a wedge marks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum UnrepresentableStereoReason {
    /// The atom has a zero-order or dative bond, as a phosphine bound to a
    /// metal by a coordination bond does. A stereocenter's carriers are
    /// joined by covalent bonds.
    ZeroOrDativeBond,
    /// The atom has more than four neighbors, as an octahedral or
    /// trigonal-bipyramidal center does. Kekule represents tetrahedral
    /// centers only.
    MoreThanFourNeighbors,
    /// The marked atom is the endpoint of more than one bond that could be
    /// the atropisomeric axis the wedge marks.
    SeveralCandidateAxes,
}

/// Writes the reason as a sentence, such as `The marked atom has more than
/// four neighbors.`
impl fmt::Display for UnrepresentableStereoReason {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::ZeroOrDativeBond => "The marked atom has a zero-order or dative bond.",
            Self::MoreThanFourNeighbors => "The marked atom has more than four neighbors.",
            Self::SeveralCandidateAxes => {
                "The marked atom has several bonds that could be the marked axis."
            }
        })
    }
}

/// One concrete source-stereo normalization issue.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum SourceStereoNormalizationIssue {
    MissingSourceBondMark {
        bond: BondId,
    },
    InvalidSourceBondMarkEndpoint {
        bond: BondId,
        from: AtomId,
    },
    AmbiguousDirectionalBondMarks {
        double_bond: BondId,
        endpoint: AtomId,
        mark_count: usize,
    },
    UnsupportedSourceBondMark {
        bond: BondId,
        kind: SourceStereoBondMarkKind,
    },
    /// Directional marks at both ends of a cumulene with an odd number of
    /// double bonds assert its cis/trans configuration.
    CumuleneStereo {
        first: AtomId,
        last: AtomId,
    },
    InvalidStereo(StereoViolation),
    CouldNotCreateStereoElement(MoleculeError),
}

/// Collected failure to canonicalize source-declared stereochemistry.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct SourceStereoNormalizationError {
    pub issues: Vec<SourceStereoNormalizationIssue>,
}

/// Writes the first issue; [`Self::issues`] holds them all.
impl fmt::Display for SourceStereoNormalizationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.issues.first() {
            None => formatter.write_str("The source stereo cannot be represented."),
            Some(issue) => write!(formatter, "{issue}"),
        }
    }
}

impl fmt::Display for SourceStereoNormalizationIssue {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingSourceBondMark { bond } => {
                write!(f, "A stereo mark names a missing {bond}.")
            }
            Self::InvalidSourceBondMarkEndpoint { bond, from } => write!(
                f,
                "The stereo mark on {bond} starts at {from}, not at an endpoint of the bond."
            ),
            Self::AmbiguousDirectionalBondMarks {
                double_bond,
                endpoint,
                mark_count,
            } => write!(
                f,
                "{} has {mark_count} conflicting directional marks next to the double {double_bond}.",
                crate::diagnostics::Capitalized(endpoint)
            ),
            Self::UnsupportedSourceBondMark { bond, kind } => {
                write!(f, "The {} on {bond} is not supported.", mark_name(*kind))
            }
            Self::CumuleneStereo { first, last } => write!(
                f,
                "Cis/trans stereo of the cumulene from {first} to {last} is not supported."
            ),
            Self::InvalidStereo(issue) => write!(f, "{issue}"),
            Self::CouldNotCreateStereoElement(_) => f.write_str("Cannot create the stereo element."),
        }
    }
}

/// The name of a source bond mark, such as `wedge`.
fn mark_name(kind: SourceStereoBondMarkKind) -> &'static str {
    match kind {
        SourceStereoBondMarkKind::DirectionalUp => "up-directional mark",
        SourceStereoBondMarkKind::DirectionalDown => "down-directional mark",
        SourceStereoBondMarkKind::WedgeUp => "wedge",
        SourceStereoBondMarkKind::WedgeDown => "hash",
        SourceStereoBondMarkKind::WedgeEither => "wavy mark",
        SourceStereoBondMarkKind::DoubleBondEither => "unspecified double-bond mark",
        SourceStereoBondMarkKind::MolfileDoubleBondGeometry => "double-bond drawing",
    }
}

/// The source is the molecule error of the first issue, when that issue
/// failed to create a stereo element.
impl std::error::Error for SourceStereoNormalizationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self.issues.first() {
            Some(SourceStereoNormalizationIssue::CouldNotCreateStereoElement(error)) => Some(error),
            _ => None,
        }
    }
}

impl fmt::Display for NormalizationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidAromaticRepresentation(atom) => {
                write!(f, "The aromatic bonds at {atom} cannot be localized.")
            }
            Self::AromaticLocalizationLimit { atom, limit } => write!(
                f,
                "Localizing the aromatic bonds at {atom} exceeded its {}.",
                limit.describe()
            ),
            Self::SourceStereo(error) => write!(f, "{error}"),
        }
    }
}

impl std::error::Error for NormalizationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::SourceStereo(error) => std::error::Error::source(error),
            _ => None,
        }
    }
}

impl NormalizationError {
    pub(crate) fn atom_location_hint(&self) -> Option<AtomId> {
        match self {
            Self::InvalidAromaticRepresentation(atom)
            | Self::AromaticLocalizationLimit { atom, .. } => Some(*atom),
            Self::SourceStereo(error) => error.atom_location_hint(),
        }
    }

    pub(crate) fn bond_location_hint(&self) -> Option<BondId> {
        match self {
            Self::SourceStereo(error) => error.bond_location_hint(),
            _ => None,
        }
    }
}

impl SourceStereoNormalizationError {
    fn atom_location_hint(&self) -> Option<AtomId> {
        self.issues.iter().find_map(|issue| match issue {
            SourceStereoNormalizationIssue::InvalidSourceBondMarkEndpoint { from, .. } => {
                Some(*from)
            }
            SourceStereoNormalizationIssue::AmbiguousDirectionalBondMarks { endpoint, .. } => {
                Some(*endpoint)
            }
            SourceStereoNormalizationIssue::CumuleneStereo { first, .. } => Some(*first),
            SourceStereoNormalizationIssue::InvalidStereo(
                StereoViolation::MissingStereoAtom { atom, .. }
                | StereoViolation::InvalidTetrahedralCarrierCount { center: atom, .. }
                | StereoViolation::DuplicateTetrahedralCarrier { center: atom, .. }
                | StereoViolation::TetrahedralCarrierNotAdjacent { center: atom, .. }
                | StereoViolation::DoubleBondCarrierIsFocusAtom { endpoint: atom, .. }
                | StereoViolation::DoubleBondCarrierNotAdjacent { endpoint: atom, .. }
                | StereoViolation::UnsupportedDoubleBondCarrier { endpoint: atom, .. },
            ) => Some(*atom),
            _ => None,
        })
    }

    fn bond_location_hint(&self) -> Option<BondId> {
        self.issues.iter().find_map(|issue| match issue {
            SourceStereoNormalizationIssue::MissingSourceBondMark { bond }
            | SourceStereoNormalizationIssue::InvalidSourceBondMarkEndpoint { bond, .. }
            | SourceStereoNormalizationIssue::UnsupportedSourceBondMark { bond, .. } => Some(*bond),
            SourceStereoNormalizationIssue::AmbiguousDirectionalBondMarks {
                double_bond, ..
            } => Some(*double_bond),
            SourceStereoNormalizationIssue::InvalidStereo(
                StereoViolation::MissingStereoBond { bond, .. }
                | StereoViolation::InvalidDoubleBondOrder { bond, .. }
                | StereoViolation::DoubleBondFocusMismatch { bond, .. }
                | StereoViolation::AxisCarrierIsFocusAtom { axis: bond, .. }
                | StereoViolation::AxisCarrierNotAdjacent { axis: bond, .. }
                | StereoViolation::UnsupportedAxisCarrier { axis: bond, .. },
            ) => Some(*bond),
            _ => None,
        })
    }
}

/// Canonicalize an interpreter-owned staging graph before publication.
///
/// Callers must discard the staging graph on failure. Successful
/// canonicalization clears all derived perception state so interpretation
/// publishes represented chemistry only.
pub(crate) fn canonicalize_molecule_for_publication(
    molecule: &mut MoleculeEditor,
    geometry: Option<&dyn crate::io::AtomPositionSource>,
    source_stereo: &[SourceStereoBondMark],
) -> Result<NormalizationReport, NormalizationError> {
    canonicalize_represented_chemistry(molecule);
    // Source-stereo normalization must not observe arbitrary installed
    // perception. Representation rewrites above already invalidate it
    // conceptually, so clear it before decoding any source marks.
    molecule.clear_perception();
    let report = normalize_source_stereo(molecule, geometry, source_stereo)
        .map_err(NormalizationError::SourceStereo)?;
    // Adding represented stereo invalidates only stereo-derived state. The
    // publication contract clears the complete perception state.
    molecule.clear_perception();
    Ok(report)
}

/// Localize source-aromatic bonds before an interpreter publishes a molecule.
///
/// Interpreters identify each source-aromatic edge here by ID. Localization
/// alone decides the order of these bonds: each counts as one unit of valence
/// whatever order it holds, and ends single or double. This keeps source
/// syntax outside [`BondOrder`] while reusing the deterministic
/// representation-localization rules.
pub(crate) fn localize_source_aromatic_bonds(
    molecule: &mut MoleculeEditor,
    aromatic_bonds: &BTreeSet<BondId>,
) -> Result<(), NormalizationError> {
    for component in source_aromatic_bond_components(molecule, aromatic_bonds) {
        if !try_localize_aromatic_component_with_limit(
            molecule,
            &component,
            aromatic_bonds,
            MAX_AROMATIC_LOCALIZATION_MATCHING_STATES,
        )? {
            return Err(NormalizationError::InvalidAromaticRepresentation(
                component[0],
            ));
        }
    }
    debug_assert!(aromatic_bonds.iter().all(|bond_id| molecule
        .bond(*bond_id)
        .is_some_and(|bond| matches!(bond.order, BondOrder::Single | BondOrder::Double))));
    Ok(())
}

/// Localize one imported aromatic-bond component using only represented state.
///
/// Aromatic source bonds contribute one unit of baseline valence. The fixed
/// rules below reserve source-form implicit hydrogens before matching atoms
/// that require one additional bond-order unit. They intentionally do not
/// consult installed perception or any selectable chemical model.
fn try_localize_aromatic_component_with_limit(
    molecule: &mut MoleculeEditor,
    component: &[AtomId],
    aromatic_bonds: &BTreeSet<BondId>,
    max_matching_states: usize,
) -> Result<bool, NormalizationError> {
    let component_atoms = component.iter().copied().collect::<BTreeSet<_>>();
    let mut demand = BTreeSet::new();
    for atom_id in component {
        let Some(atom) = molecule.atom(*atom_id) else {
            return Ok(false);
        };
        let mut baseline_bond_valence = 0usize;
        let mut stated_multiple_bond = false;
        for (bond_id, bond) in molecule.incident_bonds(*atom_id).into_iter().flatten() {
            let source_aromatic = aromatic_bonds.contains(&bond_id);
            baseline_bond_valence += if source_aromatic {
                1
            } else {
                represented_bond_valence(bond.order)
            };
            stated_multiple_bond |=
                !source_aromatic && matches!(bond.order, BondOrder::Double | BondOrder::Triple);
        }
        let Some(target_valence) =
            aromatic_localization_target_valence(atom, baseline_bond_valence)
        else {
            return Ok(false);
        };
        let explicit_valence =
            baseline_bond_valence.saturating_add(usize::from(atom.hydrogens.represented_count()));
        let inferred_hydrogens = source_aromatic_inferred_hydrogens(
            atom,
            explicit_valence,
            stated_multiple_bond,
            target_valence,
        );
        let occupied_valence = explicit_valence
            .saturating_add(inferred_hydrogens)
            .saturating_add(usize::from(
                atom.radical.map_or(0, |radical| radical.electron_count()),
            ));
        match target_valence.checked_sub(occupied_valence) {
            Some(0) => {}
            Some(1) => {
                demand.insert(*atom_id);
            }
            _ => return Ok(false),
        }
    }
    if demand.len() % 2 != 0 {
        return Ok(false);
    }

    let mut adjacency = BTreeMap::<AtomId, Vec<(AtomId, BondId)>>::new();
    for (bond_id, bond) in molecule.bonds().filter(|(bond_id, bond)| {
        aromatic_bonds.contains(bond_id)
            && component_atoms.contains(&bond.a())
            && component_atoms.contains(&bond.b())
    }) {
        if demand.contains(&bond.a()) && demand.contains(&bond.b()) {
            adjacency
                .entry(bond.a())
                .or_default()
                .push((bond.b(), bond_id));
            adjacency
                .entry(bond.b())
                .or_default()
                .push((bond.a(), bond_id));
        }
    }
    for neighbors in adjacency.values_mut() {
        neighbors.sort_unstable();
    }

    let mut stack = vec![(demand, Vec::<BondId>::new())];
    let mut examined_states = 0usize;
    let selected_double_bonds = loop {
        let Some((unmatched, selected)) = stack.pop() else {
            return Ok(false);
        };
        examined_states = examined_states.saturating_add(1);
        if examined_states > max_matching_states {
            return Err(NormalizationError::AromaticLocalizationLimit {
                atom: component[0],
                limit: LimitExceeded::new(
                    Resource::SearchStates,
                    max_matching_states,
                    examined_states,
                ),
            });
        }
        if unmatched.is_empty() {
            break selected;
        }
        let Some(atom_id) = unmatched.iter().copied().min_by_key(|atom_id| {
            adjacency
                .get(atom_id)
                .map(|neighbors| {
                    neighbors
                        .iter()
                        .filter(|(neighbor, _)| unmatched.contains(neighbor))
                        .count()
                })
                .unwrap_or(0)
        }) else {
            return Ok(false);
        };
        let candidates = adjacency
            .get(&atom_id)
            .into_iter()
            .flatten()
            .filter(|(neighbor, _)| unmatched.contains(neighbor))
            .copied()
            .collect::<Vec<_>>();
        for (neighbor, bond_id) in candidates.into_iter().rev() {
            let mut next_unmatched = unmatched.clone();
            next_unmatched.remove(&atom_id);
            next_unmatched.remove(&neighbor);
            let mut next_selected = selected.clone();
            next_selected.push(bond_id);
            stack.push((next_unmatched, next_selected));
        }
    };

    let selected_double_bonds = selected_double_bonds.into_iter().collect::<BTreeSet<_>>();
    let component_bonds = molecule
        .bonds()
        .filter(|(bond_id, bond)| {
            aromatic_bonds.contains(bond_id)
                && component_atoms.contains(&bond.a())
                && component_atoms.contains(&bond.b())
        })
        .map(|(bond_id, _)| bond_id)
        .collect::<Vec<_>>();
    let graph = molecule.graph_mut();
    for bond_id in component_bonds {
        graph
            .bond_mut(bond_id)
            .expect("component bond is live")
            .order = if selected_double_bonds.contains(&bond_id) {
            BondOrder::Double
        } else {
            BondOrder::Single
        };
    }
    Ok(true)
}

fn source_aromatic_bond_components<L: SlotLiveness>(
    molecule: &Graph<L>,
    aromatic_bonds: &BTreeSet<BondId>,
) -> Vec<Vec<AtomId>> {
    let mut adjacency = BTreeMap::<AtomId, Vec<AtomId>>::new();
    for (_, bond) in molecule
        .bonds()
        .filter(|(bond_id, _)| aromatic_bonds.contains(bond_id))
    {
        adjacency.entry(bond.a()).or_default().push(bond.b());
        adjacency.entry(bond.b()).or_default().push(bond.a());
    }
    for neighbors in adjacency.values_mut() {
        neighbors.sort_unstable();
    }

    let mut components = Vec::new();
    let mut visited = BTreeSet::new();
    for start in adjacency.keys().copied() {
        if !visited.insert(start) {
            continue;
        }
        let mut component = Vec::new();
        let mut stack = vec![start];
        while let Some(atom_id) = stack.pop() {
            component.push(atom_id);
            if let Some(neighbors) = adjacency.get(&atom_id) {
                for neighbor in neighbors.iter().rev().copied() {
                    if visited.insert(neighbor) {
                        stack.push(neighbor);
                    }
                }
            }
        }
        component.sort_unstable();
        components.push(component);
    }
    components
}

fn represented_bond_valence(order: BondOrder) -> usize {
    match order {
        BondOrder::Zero | BondOrder::Dative => 0,
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
    }
}

/// The hydrogens of a source-aromatic atom without a hydrogen declaration:
/// those that complete its aromatic valence, which counts each aromatic bond
/// once. Where the atom's localization `target_valence` keeps one unit more
/// for a pi bond, a double or triple bond the source states is that pi bond,
/// so `c1=cc=cc=c1` is benzene. Otherwise the stated bond already fills the
/// atom, as at the charged carbon of a phenyl cation or anion. A positive
/// nitrogen with two ring bonds takes a hydrogen, as pyridinium does; a
/// positive chalcogen takes none, as pyrylium's oxygen does.
fn source_aromatic_inferred_hydrogens(
    atom: &Atom,
    explicit_valence: usize,
    stated_multiple_bond: bool,
    target_valence: usize,
) -> usize {
    if !atom.hydrogens.is_inferred() {
        return 0;
    }
    let target = match atom.element.symbol() {
        "B" | "C" => 3,
        "N" if atom.formal_charge > 0 => 3,
        "N" | "O" | "S" | "Se" | "Te" => 2,
        _ => return 0,
    };
    let stated_pi_bond = stated_multiple_bond && target_valence == target + 1;
    (target + usize::from(stated_pi_bond)).saturating_sub(explicit_valence)
}

fn aromatic_localization_target_valence(
    atom: &Atom,
    baseline_bond_valence: usize,
) -> Option<usize> {
    let target = match (atom.element.symbol(), atom.formal_charge) {
        ("B", -1) => 4,
        ("B", 0) => 3,
        ("B", 1) => 2,
        ("C", -1 | 1) => 3,
        ("C", 0) if atom.hydrogens == ImplicitHydrogens::Fixed(0) && baseline_bond_valence == 2 => {
            3
        }
        ("C", 0) => 4,
        ("N" | "P" | "As", -1) => 2,
        ("N" | "P" | "As", 0) => 3,
        ("N" | "P" | "As", 1) => 4,
        ("O" | "S" | "Se" | "Te", -1) => 1,
        ("O" | "S" | "Se" | "Te", 0) => 2,
        ("O" | "S" | "Se" | "Te", 1) => 3,
        _ => return None,
    };
    Some(target)
}

#[cfg(test)]
mod tests;
