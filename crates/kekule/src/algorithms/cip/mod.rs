use crate::failure::LimitExceeded;
use crate::molecule::{StereoViolation, UnknownHydrogenCount};
use std::fmt;

use crate::molecule::*;

mod ranking;

type CipResult<T> = Result<T, CipAssignmentFailure>;
type RankingResult<T> = Result<T, CipRankingError>;

/// Failure to compare rooted ligands without assigning a stereo descriptor.
/// A resource limit or unresolved comparison is never an equal-priority result.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum CipRankingError {
    /// Expansion exceeded [`CipAssignmentOptions::max_depth`]
    /// ([`Resource::DigraphDepth`](crate::diagnostics::Resource::DigraphDepth))
    /// or [`CipAssignmentOptions::max_nodes`]
    /// ([`Resource::DigraphNodes`](crate::diagnostics::Resource::DigraphNodes)).
    LimitExceeded(LimitExceeded),
    /// The ligands could not be ordered, for example because a nested
    /// stereo element on a path still lacks its auxiliary descriptor.
    UnresolvedPriority,
    /// The molecule's stereo elements fail validation.
    InvalidStereo {
        /// The first violation found.
        violation: StereoViolation,
    },
    /// Run valence perception explicitly before ranking ligands whose inferred
    /// hydrogen counts are unknown. No perception is installed by ranking.
    UnknownHydrogenCount(UnknownHydrogenCount),
}

impl fmt::Display for CipRankingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::LimitExceeded(limit) => {
                write!(f, "CIP ranking exceeded its {}.", limit.describe())
            }
            Self::UnresolvedPriority => f.write_str("CIP ranking cannot order the ligands."),
            Self::InvalidStereo { violation } => write!(f, "{violation}"),
            Self::UnknownHydrogenCount(error) => error.fmt(f),
        }
    }
}

impl std::error::Error for CipRankingError {}

impl CipRankingError {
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
    max_depth: usize,
    max_nodes: usize,
}

impl CipAssignmentOptions {
    /// Maximum number of bonds explored beyond a carrier atom.
    ///
    /// Constitutional comparisons retain their digraphs and compare at
    /// increasing depths, also checking the last available shell before a
    /// bound prevents expansion. Rule 1a can prove an ordering without a
    /// complete digraph. A tied, truncated digraph cannot advance to
    /// later sequence rules or establish that a center is nonstereogenic.
    /// Defaults to 64; the independent node bound also applies.
    pub const fn max_depth(&self) -> usize {
        self.max_depth
    }

    /// Sets [`Self::max_depth`].
    #[must_use]
    pub const fn with_max_depth(mut self, max_depth: usize) -> Self {
        self.max_depth = max_depth;
        self
    }

    /// Maximum nodes in one ligand expansion or shared auxiliary digraph.
    pub const fn max_nodes(&self) -> usize {
        self.max_nodes
    }

    /// Sets [`Self::max_nodes`].
    #[must_use]
    pub const fn with_max_nodes(mut self, max_nodes: usize) -> Self {
        self.max_nodes = max_nodes;
        self
    }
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
    pub(crate) assigned: Vec<CipAssignment>,
    pub(crate) skipped: Vec<CipSkipped>,
    pub(crate) unranked: Vec<CipAssignmentFailure>,
}

impl CipAssignmentReport {
    /// The installed descriptors, in stereo element order.
    pub fn assigned(&self) -> &[CipAssignment] {
        &self.assigned
    }

    /// The stereo elements that have no descriptor to assign, in stereo
    /// element order.
    pub fn skipped(&self) -> &[CipSkipped] {
        &self.skipped
    }

    /// Why each stereo element that could not be ranked was not, in stereo
    /// element order; [`CipAssignmentFailure::element`] names the element.
    /// Whether it has a descriptor is unknown. Always empty from
    /// [`assign_cip_descriptors`], which fails instead.
    pub fn unranked(&self) -> &[CipAssignmentFailure] {
        &self.unranked
    }
}

/// CIP descriptor assignment failed and left existing CIP perception unchanged.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CipAssignmentError {
    /// Every failure that prevented assignment.
    pub failures: Vec<CipAssignmentFailure>,
}

/// Writes the first failure; [`Self::failures`] holds them all.
impl fmt::Display for CipAssignmentError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.failures.first() {
            None => formatter.write_str("Cannot assign CIP descriptors."),
            Some(failure) => write!(formatter, "{failure}"),
        }
    }
}

impl std::error::Error for CipAssignmentError {}

/// A CIP descriptor installed on one stereo element.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CipAssignment {
    pub(crate) element: StereoElementId,
    pub(crate) descriptor: StereoDescriptor,
}

impl CipAssignment {
    /// The stereo element that received the descriptor.
    pub const fn element(&self) -> StereoElementId {
        self.element
    }

    /// The assigned descriptor.
    pub const fn descriptor(&self) -> StereoDescriptor {
        self.descriptor
    }
}

/// A stereo element that has no CIP descriptor to assign, and why.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CipSkipped {
    pub(crate) element: StereoElementId,
    pub(crate) reason: CipSkippedReason,
}

impl CipSkipped {
    /// The skipped stereo element.
    pub const fn element(&self) -> StereoElementId {
        self.element
    }

    /// Why no descriptor was assigned.
    pub const fn reason(&self) -> CipSkippedReason {
        self.reason
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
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
#[non_exhaustive]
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
/// (`Molecule::perceive` or the valence facade). Otherwise assignment reports
/// [`CipAssignmentFailure::UnknownHydrogenCount`] for each such atom, ranks
/// nothing, and leaves perception unchanged.
///
/// `options` bounds the expansion. Exceeding a bound returns an issue and
/// preserves the previous perception; no label is inferred from a truncated
/// tie. [`assign_rankable_cip_descriptors`] installs the other descriptors
/// instead.
///
/// # Errors
///
/// [`CipAssignmentError`] listing every issue; nothing is installed. Its
/// issues are [`CipAssignmentFailure::InvalidStereo`] for every stereo
/// validation failure, else [`CipAssignmentFailure::UnknownHydrogenCount`] for
/// every atom with an unknown implicit hydrogen count, else
/// [`CipAssignmentFailure::LimitExceeded`] and
/// [`CipAssignmentFailure::UnresolvedPriority`] for each element that could not
/// be ranked.
pub fn assign_cip_descriptors(
    mol: &mut Molecule,
    options: CipAssignmentOptions,
) -> Result<CipAssignmentReport, CipAssignmentError> {
    ranking::assign_cip_descriptors(mol, options)
}

/// Assigns the CIP descriptors that can be ranked, and reports the stereo
/// elements that cannot.
///
/// As [`assign_cip_descriptors`], except that an element whose ligands could
/// not be ordered within `options` does not fail the molecule:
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
/// let mut molecule = smiles::to_molecules("F[C@H](Cl)CC[C@H](O)CCCF")?.remove(0);
/// molecule.perceive()?;
/// let shallow = CipAssignmentOptions::default().with_max_depth(1);
/// assert!(cip::assign_cip_descriptors(&mut molecule, shallow).is_err());
///
/// let report = cip::assign_rankable_cip_descriptors(&mut molecule, shallow)?;
/// assert_eq!(report.assigned().len(), 1);
/// for failure in report.unranked() {
///     println!("{failure}");
/// }
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`CipAssignmentError`] for a molecule no element of which can be ranked
/// soundly; nothing is installed. Its issues are
/// [`CipAssignmentFailure::InvalidStereo`] for every stereo validation
/// failure, else [`CipAssignmentFailure::UnknownHydrogenCount`] for every atom
/// with an unknown implicit hydrogen count.
pub fn assign_rankable_cip_descriptors(
    mol: &mut Molecule,
    options: CipAssignmentOptions,
) -> Result<CipAssignmentReport, CipAssignmentError> {
    ranking::assign_rankable_cip_descriptors(mol, options)
}

#[cfg(test)]
mod tests;
