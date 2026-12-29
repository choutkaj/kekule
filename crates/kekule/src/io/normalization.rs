use std::fmt;

use crate::algorithms::canonicalize_represented_chemistry;
use crate::molecule::{StereoElementId, StereoViolation};
use crate::topology::{AtomIndex, BondIndex};
use crate::topology::{TopologyEditError, TopologyEditor};

use super::source_stereo::{
    normalize_source_stereo, SourceStereoBondMark, SourceStereoBondMarkKind,
};

/// Failure to publish Kekule's canonical represented chemistry.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum NormalizationError {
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
    AmbiguousTetrahedralWedgeMarks {
        center: AtomIndex,
        mark_count: usize,
    },
    /// Axis wedge marks assert incompatible configurations. Connectivity and
    /// unrelated stereo are retained, but no axis configuration is invented.
    ConflictingAtropisomericWedgeMarks { axis: BondIndex, mark_count: usize },
    /// Wedge marks at the ends of the allene centered at `center` have
    /// degenerate geometry or conflict. No configuration is invented.
    AmbiguousAlleneWedgeMarks {
        center: AtomIndex,
        mark_count: usize,
    },
    /// A wedge, hash, or wavy mark on this bond marks no stereo center or
    /// axis, as one drawn from a methyl, methylene, or trigonal atom does.
    /// The mark is dropped.
    StrayWedge { bond: BondIndex },
    /// The wedge, hash, or wavy mark on `bond` marks stereo at `atom` that
    /// kekule cannot represent. The mark is dropped, and the stereo is lost.
    UnrepresentableWedgeStereo {
        atom: AtomIndex,
        bond: BondIndex,
        reason: UnrepresentableStereoReason,
    },
    /// The directional mark on this bond has no partner across a double bond
    /// that can have E/Z. The mark is dropped.
    UnpairedDirectionalBondMark { bond: BondIndex },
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
        bond: BondIndex,
    },
    InvalidSourceBondMarkEndpoint {
        bond: BondIndex,
        from: AtomIndex,
    },
    AmbiguousDirectionalBondMarks {
        double_bond: BondIndex,
        endpoint: AtomIndex,
        mark_count: usize,
    },
    UnsupportedSourceBondMark {
        bond: BondIndex,
        kind: SourceStereoBondMarkKind,
    },
    InvalidStereo(StereoViolation),
    CouldNotCreateStereoElement(TopologyEditError),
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
            Self::SourceStereo(error) => write!(f, "{error}"),
        }
    }
}

impl std::error::Error for NormalizationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::SourceStereo(error) => std::error::Error::source(error),
        }
    }
}

impl NormalizationError {
    pub(crate) fn atom_location_hint(&self) -> Option<AtomIndex> {
        match self {
            Self::SourceStereo(error) => error.atom_location_hint(),
        }
    }

    pub(crate) fn bond_location_hint(&self) -> Option<BondIndex> {
        match self {
            Self::SourceStereo(error) => error.bond_location_hint(),
        }
    }
}

impl SourceStereoNormalizationError {
    fn atom_location_hint(&self) -> Option<AtomIndex> {
        self.issues.iter().find_map(|issue| match issue {
            SourceStereoNormalizationIssue::InvalidSourceBondMarkEndpoint { from, .. } => {
                Some(*from)
            }
            SourceStereoNormalizationIssue::AmbiguousDirectionalBondMarks { endpoint, .. } => {
                Some(*endpoint)
            }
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

    fn bond_location_hint(&self) -> Option<BondIndex> {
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
    molecule: &mut TopologyEditor,
    geometry: Option<&dyn crate::algorithms::AtomPositionSource>,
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

#[cfg(test)]
mod tests;
