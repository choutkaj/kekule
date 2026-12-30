//! The one error of stereo perception, CIP ranking and assignment, and
//! coordinate stereo.
use crate::molecule::PerceptionError;
use std::fmt;

use crate::algorithms::CipAssignmentFailure;
use crate::failure::{LengthMismatch, LimitExceeded, Resource, TopologyMismatch};
use crate::molecule::{StereoValidationError, UnknownHydrogenCount};
use crate::topology::TopologyEditError;

/// Why a stereo computation failed: a stereo symmetry search
/// ([`detect_stereo_candidates`](crate::stereo::cleanup::detect_stereo_candidates),
/// [`cleanup_stereo`](crate::stereo::cleanup::cleanup_stereo)), CIP ranking
/// or assignment ([`crate::stereo::cip`]), or coordinate stereo
/// ([`crate::stereo::coordinates`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StereoError {
    /// A configured bound of
    /// [`StereoSearchOptions`](crate::stereo::StereoSearchOptions) is zero.
    InvalidLimit {
        /// The bounded resource.
        resource: Resource,
        /// The configured bound.
        limit: usize,
    },
    /// A search or a CIP ranking exceeded a bound:
    /// [`StereoSearchOptions::max_atoms`](crate::stereo::StereoSearchOptions::max_atoms)
    /// or
    /// [`StereoSearchOptions::max_search_states`](crate::stereo::StereoSearchOptions::max_search_states),
    /// or the digraph bounds of
    /// [`CipAssignmentOptions`](crate::stereo::cip::CipAssignmentOptions)
    /// ([`Resource::DigraphDepth`], [`Resource::DigraphNodes`]).
    LimitExceeded(LimitExceeded),
    /// Perceiving the analysed molecule failed; see the source.
    Perception(PerceptionError),
    /// The represented stereo is invalid; see the source.
    InvalidStereo(StereoValidationError),
    /// CIP ranking cannot order the ligands, for example because a nested
    /// stereo element on a path still lacks its auxiliary descriptor.
    UnresolvedPriority,
    /// An atom's implicit hydrogen count is inferred but not yet perceived.
    /// Run valence perception before ranking: ranking installs none.
    UnknownHydrogenCount(UnknownHydrogenCount),
    /// CIP assignment failed and left the existing CIP perception unchanged;
    /// [`Self::cip_failures`] lists every failure, and the error displays
    /// the first.
    CipAssignment(Vec<CipAssignmentFailure>),
    /// The positions given do not hold one position per atom.
    PositionCountMismatch(LengthMismatch),
    /// The perception given was computed for a topology of another layout.
    TopologyMismatch(TopologyMismatch),
    /// Adding a stereo element perceived from coordinates failed; see the
    /// source.
    CouldNotCreateElement(Box<TopologyEditError>),
    /// Finishing the topology a stereo operation edited failed; see the
    /// source.
    CouldNotFinish(Box<TopologyEditError>),
}

impl StereoError {
    /// Every failure of a failed CIP assignment; empty for other errors.
    pub fn cip_failures(&self) -> &[CipAssignmentFailure] {
        match self {
            Self::CipAssignment(failures) => failures,
            _ => &[],
        }
    }
}

impl fmt::Display for StereoError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidLimit { resource, limit } => write!(
                f,
                "The stereo search limit on {resource} is {limit}. Set a positive limit."
            ),
            Self::LimitExceeded(limit) => match limit.resource() {
                Resource::DigraphDepth | Resource::DigraphNodes => {
                    write!(f, "CIP ranking exceeded its {}.", limit.describe())
                }
                _ => write!(f, "The stereo search exceeded its {}.", limit.describe()),
            },
            Self::Perception(_) => f.write_str("Cannot perceive the molecule for stereo."),
            Self::InvalidStereo(_) => f.write_str("The represented stereo is invalid."),
            Self::UnresolvedPriority => f.write_str("CIP ranking cannot order the ligands."),
            Self::UnknownHydrogenCount(error) => error.fmt(f),
            Self::CipAssignment(failures) => match failures.first() {
                None => f.write_str("Cannot assign CIP descriptors."),
                Some(failure) => failure.fmt(f),
            },
            Self::PositionCountMismatch(error) => error.fmt(f),
            Self::TopologyMismatch(mismatch) => mismatch.fmt(f),
            Self::CouldNotCreateElement(_) => {
                f.write_str("Cannot add a stereo element perceived from coordinates.")
            }
            Self::CouldNotFinish(_) => {
                f.write_str("Cannot finish the topology with its new stereo.")
            }
        }
    }
}

impl std::error::Error for StereoError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Perception(error) => Some(error),
            Self::InvalidStereo(error) => Some(error),
            Self::CouldNotCreateElement(error) | Self::CouldNotFinish(error) => Some(error),
            _ => None,
        }
    }
}

impl From<StereoValidationError> for StereoError {
    fn from(error: StereoValidationError) -> Self {
        Self::InvalidStereo(error)
    }
}
