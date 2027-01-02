//! CIP descriptor assignment and the descriptors a perception holds.
//!
//! CIP descriptors remain opt-in derived state. Assignment requires known
//! implicit hydrogen counts: run valence perception first, or it reports
//! [`CipAssignmentFailure::UnknownHydrogenCount`] instead of ranking with none.
use crate::diagnostics::ChemistryError;
use crate::perception::Perception;
use kekule_core::diagnostics::EditError;
use kekule_core::diagnostics::LimitExceeded;
use kekule_core::stereo::StereoDescriptor;
use kekule_core::stereo::StereoElementId;
use kekule_core::{diagnostics::UnknownHydrogenCount, stereo::StereoViolation};
use std::collections::BTreeMap;
use std::fmt;

use kekule_core::topology::Topology;

mod ranking;

type CipResult<T> = Result<T, CipAssignmentFailure>;
type RankingResult<T> = Result<T, RankingError>;

/// Failure to compare rooted ligands without assigning a stereo descriptor,
/// which the public API reports as a
/// [`ChemistryError`](crate::diagnostics::ChemistryError). A resource limit or
/// unresolved comparison is never an equal-priority result.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum RankingError {
    LimitExceeded(LimitExceeded),
    UnresolvedPriority,
    /// The first violation of the molecule's stereo elements.
    InvalidStereo {
        violation: StereoViolation,
    },
    UnknownHydrogenCount(UnknownHydrogenCount),
}

impl RankingError {
    /// The stereo failure this ranking failure is reported as, applied
    /// explicitly where a ranking failure becomes a chemistry error.
    pub(crate) fn into_stereo(self) -> ChemistryError {
        use crate::stereo::cleanup::error as stereo_error;
        match self {
            Self::LimitExceeded(limit) => stereo_error::limit_exceeded(limit),
            Self::UnresolvedPriority => stereo_error::unresolved_priority(),
            Self::InvalidStereo { violation } => {
                stereo_error::invalid_stereo(EditError::invalid_stereo(violation))
            }
            Self::UnknownHydrogenCount(error) => ChemistryError::unknown_hydrogen_count(error),
        }
    }

    fn for_element(self, element: StereoElementId) -> CipAssignmentFailure {
        match self {
            Self::LimitExceeded(limit) => CipAssignmentFailure::LimitExceeded { element, limit },
            Self::InvalidStereo { violation } => CipAssignmentFailure::InvalidStereo { violation },
            Self::UnknownHydrogenCount(error) => CipAssignmentFailure::UnknownHydrogenCount(error),
            Self::UnresolvedPriority => CipAssignmentFailure::UnresolvedPriority { element },
        }
    }
}

pub(crate) use ranking::bond_reference_atoms;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
/// Explicit bounds on rooted ligand expansion.
pub struct CipAssignmentOptions {
    /// Maximum number of bonds explored beyond a carrier atom.
    ///
    /// Constitutional comparisons retain their digraphs and compare at
    /// increasing depths, also checking the last available shell before a
    /// bound prevents expansion. Rule 1a can prove an ordering without a
    /// complete digraph. A tied, truncated digraph cannot advance to
    /// later sequence rules or establish that a center is nonstereogenic.
    /// Defaults to 64; the independent node bound also applies.
    pub max_depth: usize,
    /// Maximum nodes in one ligand expansion or shared auxiliary digraph.
    pub max_nodes: usize,
}

impl CipAssignmentOptions {
    /// The [`Default`] bound of [`Self::max_depth`].
    pub const DEFAULT_MAX_DEPTH: usize = 64;
    /// The [`Default`] bound of [`Self::max_nodes`].
    pub const DEFAULT_MAX_NODES: usize = 100_000;
}

impl Default for CipAssignmentOptions {
    fn default() -> Self {
        Self {
            max_depth: Self::DEFAULT_MAX_DEPTH,
            max_nodes: Self::DEFAULT_MAX_NODES,
        }
    }
}

/// The outcome of [`assign_cip_descriptors`] or
/// [`assign_rankable_cip_descriptors`]: every stereo element of the molecule
/// is assigned, skipped, or unranked.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CipAssignmentReport {
    /// The installed descriptors, in stereo element order.
    pub assigned: Vec<CipAssignment>,
    /// The stereo elements that have no descriptor to assign, in stereo
    /// element order.
    pub skipped: Vec<CipSkipped>,
    /// Why each stereo element that could not be ranked was not, in stereo
    /// element order; [`CipAssignmentFailure::element`] names the element.
    /// Whether it has a descriptor is unknown. Always empty from
    /// [`assign_cip_descriptors`], which fails instead.
    pub unranked: Vec<CipAssignmentFailure>,
}

/// A CIP descriptor installed on one stereo element.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CipAssignment {
    /// The stereo element that received the descriptor.
    pub element: StereoElementId,
    /// The assigned descriptor.
    pub descriptor: StereoDescriptor,
}

/// A stereo element that has no CIP descriptor to assign, and why.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CipSkipped {
    /// The skipped stereo element.
    pub element: StereoElementId,
    /// Why no descriptor was assigned.
    pub reason: CipSkippedReason,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
/// Why a stereo element received no CIP descriptor.
pub enum CipSkippedReason {
    /// The element asserts stereo whose local configuration is unknown.
    UnknownConfiguration,
    /// CIP ranking shows the element is not stereogenic: its configurations
    /// are equivalent.
    NotStereogenic,
}

/// One reason CIP descriptor assignment failed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CipAssignmentFailure {
    /// The molecule's stereo elements fail validation.
    InvalidStereo {
        /// The violation.
        violation: StereoViolation,
    },
    /// The element's ligands or stereo carriers could not be ordered.
    UnresolvedPriority {
        /// The stereo element being assigned.
        element: StereoElementId,
    },
    /// Ranking the element's ligands exceeded a digraph bound.
    LimitExceeded {
        /// The stereo element being ranked.
        element: StereoElementId,
        /// The exceeded bound.
        limit: LimitExceeded,
    },
    /// An atom's implicit hydrogen count is inferred but not yet perceived.
    /// Missing valence perception is not zero hydrogens, so no ranking ran.
    UnknownHydrogenCount(UnknownHydrogenCount),
}

impl CipAssignmentFailure {
    /// The stereo element that could not be ranked; `None` for a failure of
    /// the whole molecule, invalid stereo or an unknown hydrogen count.
    pub const fn element(&self) -> Option<StereoElementId> {
        match self {
            Self::UnresolvedPriority { element } | Self::LimitExceeded { element, .. } => {
                Some(*element)
            }
            Self::InvalidStereo { .. } | Self::UnknownHydrogenCount(_) => None,
        }
    }
}

impl fmt::Display for CipAssignmentFailure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidStereo { violation } => write!(f, "{violation}"),
            Self::UnresolvedPriority { element } => {
                write!(f, "CIP ranking cannot order the ligands of {element}.")
            }
            Self::LimitExceeded { element, limit } => write!(
                f,
                "CIP ranking of {element} exceeded its {}.",
                limit.describe()
            ),
            Self::UnknownHydrogenCount(error) => error.fmt(f),
        }
    }
}

/// Assigns CIP descriptors from represented local stereochemistry.
///
/// Uses the default options; [`assign_cip_descriptors_with()`] takes others.
///
/// Uses ordered sequence rules 1a–6, path-dependent auxiliary descriptors, and
/// fractional atomic numbers for mancude systems. Existing CIP perception is
/// replaced only after every requested assignment succeeds. Unknown and
/// nonstereogenic configurations are reported as skipped.
/// Explicit bond configurations are ranked regardless of ring size,
/// aromaticity, or endpoint elements; those restrictions belong to stereo
/// perception rather than descriptor assignment.
///
/// Ligand expansion counts every implicit hydrogen, so every atom's implicit
/// hydrogen count must be known: fixed, or inferred by valence perception
/// (`Perception::perceive` or the valence facade). Otherwise assignment reports
/// [`CipAssignmentFailure::UnknownHydrogenCount`] for each such atom, ranks
/// nothing, and leaves perception unchanged.
///
/// The options bound the expansion. Exceeding a bound returns an issue and
/// preserves the previous perception; no label is inferred from a truncated
/// tie. [`assign_rankable_cip_descriptors`] installs the other descriptors
/// instead.
///
/// # Errors
///
/// [`ChemistryErrorKind::TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
/// when `perception` was computed for another topology layout, and
/// [`ChemistryErrorKind::CipAssignment`](crate::diagnostics::ChemistryErrorKind::CipAssignment)
/// listing every failure; nothing is installed. Its failures are
/// [`CipAssignmentFailure::InvalidStereo`] for every stereo validation failure,
/// else [`CipAssignmentFailure::UnknownHydrogenCount`] for every atom with an
/// unknown implicit hydrogen count, else
/// [`CipAssignmentFailure::LimitExceeded`] and
/// [`CipAssignmentFailure::UnresolvedPriority`] for each element that could not
/// be ranked.
pub fn assign_cip_descriptors(
    mol: &Topology,
    perception: &mut Perception,
) -> Result<CipAssignmentReport, ChemistryError> {
    assign_cip_descriptors_with(mol, perception, &Default::default())
}

/// [`assign_cip_descriptors()`] under `options`.
///
/// # Errors
///
/// As [`assign_cip_descriptors()`].
pub fn assign_cip_descriptors_with(
    mol: &Topology,
    perception: &mut Perception,
    options: &CipAssignmentOptions,
) -> Result<CipAssignmentReport, ChemistryError> {
    let options = *options;
    ranking::assign_cip_descriptors(mol, perception, options)
}

/// Assigns the CIP descriptors that can be ranked, and reports the stereo
/// elements that cannot.
///
/// Uses the default options; [`assign_rankable_cip_descriptors_with()`] takes others.
///
/// As [`assign_cip_descriptors`], except that an element whose ligands could
/// not be ordered within the options does not fail the molecule:
/// [`CipAssignmentReport::unranked`] gives the element and the reason, and the
/// others get their descriptors. Every descriptor installed is the one
/// [`assign_cip_descriptors`] gives under bounds that suffice for the whole
/// molecule: an element whose ranking rests on the unknown descriptor of an
/// unranked one is reported as
/// [`CipAssignmentFailure::UnresolvedPriority`] itself.
///
/// The installed [`CipPerception`] does not list the unranked elements, so
/// keep the report to tell them from nonstereogenic ones.
///
/// ```
/// use kekule::smiles;
/// use kekule::stereo::cip::{self, CipAssignmentOptions};
///
/// // The chains of the second center first differ at their third carbons.
/// let molecule = smiles::read("F[C@H](Cl)CC[C@H](O)CCCF")?;
/// let mut perception = kekule::perception::Perception::perceive(&molecule)?;
/// let shallow = CipAssignmentOptions {
///     max_depth: 1,
///     ..CipAssignmentOptions::default()
/// };
/// assert!(cip::assign_cip_descriptors_with(&molecule, &mut perception, &shallow).is_err());
///
/// let report = cip::assign_rankable_cip_descriptors_with(&molecule, &mut perception, &shallow)?;
/// assert_eq!(report.assigned.len(), 1);
/// for failure in &report.unranked {
///     println!("{failure}");
/// }
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`ChemistryErrorKind::TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
/// when `perception` was computed for another topology layout, and
/// [`ChemistryErrorKind::CipAssignment`](crate::diagnostics::ChemistryErrorKind::CipAssignment)
/// for a molecule no element of which can be ranked soundly; nothing is
/// installed. Its failures are [`CipAssignmentFailure::InvalidStereo`] for
/// every stereo validation failure, else
/// [`CipAssignmentFailure::UnknownHydrogenCount`] for every atom with an
/// unknown implicit hydrogen count.
pub fn assign_rankable_cip_descriptors(
    mol: &Topology,
    perception: &mut Perception,
) -> Result<CipAssignmentReport, ChemistryError> {
    assign_rankable_cip_descriptors_with(mol, perception, &Default::default())
}

/// [`assign_rankable_cip_descriptors()`] under `options`.
///
/// # Errors
///
/// As [`assign_rankable_cip_descriptors()`].
pub fn assign_rankable_cip_descriptors_with(
    mol: &Topology,
    perception: &mut Perception,
    options: &CipAssignmentOptions,
) -> Result<CipAssignmentReport, ChemistryError> {
    let options = *options;
    ranking::assign_rankable_cip_descriptors(mol, perception, options)
}

/// Installed stereo-derived perception, currently CIP descriptor assignments.
///
/// Presence of this section records that CIP derivation completed, including
/// when no descriptors were assigned. It holds descriptors alone:
/// [`assign_rankable_cip_descriptors`] reports the elements it could not rank,
/// and they are absent here as nonstereogenic ones are.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CipPerception {
    pub(crate) cip_descriptors: BTreeMap<StereoElementId, StereoDescriptor>,
}

impl CipPerception {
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

#[cfg(test)]
mod tests;
