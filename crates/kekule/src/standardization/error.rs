use std::fmt;

use crate::algorithms::PerceptionError;
use crate::molecule::MoleculePublicationError;
use crate::substructure::SubstructureMatchError;

/// The molecules of a record could not be standardized.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum StandardizationError {
    /// A molecule could not be perceived; see the source.
    Perception {
        /// Its index among the molecules given.
        molecule: usize,
        /// Why.
        source: Box<PerceptionError>,
    },
    /// Matching a rule against a molecule failed; see the source.
    Match {
        /// Its index among the molecules given.
        molecule: usize,
        /// Why.
        source: Box<SubstructureMatchError>,
    },
    /// A changed molecule could not be published; see the source.
    Publication {
        /// Its index among the molecules given.
        molecule: usize,
        /// Why.
        source: Box<MoleculePublicationError>,
    },
}

impl fmt::Display for StandardizationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Perception { molecule, .. } => {
                write!(formatter, "Cannot perceive molecule {molecule}.")
            }
            Self::Match { molecule, .. } => write!(
                formatter,
                "Cannot match the standardization rules against molecule {molecule}."
            ),
            Self::Publication { molecule, .. } => {
                write!(
                    formatter,
                    "Cannot build the standard form of molecule {molecule}."
                )
            }
        }
    }
}

impl std::error::Error for StandardizationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Perception { source, .. } => Some(source.as_ref()),
            Self::Match { source, .. } => Some(source.as_ref()),
            Self::Publication { source, .. } => Some(source.as_ref()),
        }
    }
}
