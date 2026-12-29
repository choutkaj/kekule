use crate::molecule::PerceptionError;
use std::fmt;

use crate::algorithms::HydrogenTransformError;
use crate::diagnostics::FormatError;
use crate::failure::{Cancelled, LimitExceeded};
use crate::topology::TopologyEditError;
use crate::topology::AtomIndex;

/// Tautomers could not be enumerated.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum TautomerError {
    /// [`TautomerOptions::fixed_atoms`](super::TautomerOptions::fixed_atoms)
    /// or [`TautomerOptions::mobile_atoms`](super::TautomerOptions::mobile_atoms)
    /// names an atom the molecule does not have.
    InvalidAtom(AtomIndex),
    /// The molecule's hydrogen atoms could not be read as hydrogen counts;
    /// see the source.
    Hydrogens(Box<HydrogenTransformError>),
    /// Perceiving the molecule or a tautomer failed; see the source.
    Perception(Box<PerceptionError>),
    /// A tautomer has no canonical SMILES, by which tautomers are compared;
    /// see the source.
    Identity(Box<FormatError>),
    /// A tautomer could not be published; see the source.
    Publication(TopologyEditError),
    /// Ranking the atoms of a tautomer exceeded a built-in limit.
    LimitExceeded(LimitExceeded),
    /// The run's [`Cancellation`](crate::diagnostics::Cancellation) stopped
    /// the enumeration.
    Cancelled(Cancelled),
}

impl From<Cancelled> for TautomerError {
    fn from(cancelled: Cancelled) -> Self {
        Self::Cancelled(cancelled)
    }
}

impl fmt::Display for TautomerError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidAtom(atom) => write!(
                formatter,
                "Cannot restrict tautomers to or from {atom}. The molecule does not have it."
            ),
            Self::Hydrogens(_) => {
                formatter.write_str("Cannot count the hydrogens of the molecule.")
            }
            Self::Perception(_) => formatter.write_str("Cannot perceive a tautomer."),
            Self::Identity(_) => formatter.write_str("Cannot compare tautomers."),
            Self::Publication(_) => formatter.write_str("Cannot build a tautomer."),
            Self::LimitExceeded(limit) => {
                write!(
                    formatter,
                    "Tautomer enumeration exceeded its {}.",
                    limit.describe()
                )
            }
            Self::Cancelled(_) => formatter.write_str("Tautomer enumeration stopped."),
        }
    }
}

impl std::error::Error for TautomerError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::InvalidAtom(_) | Self::LimitExceeded(_) => None,
            Self::Hydrogens(error) => Some(error.as_ref()),
            Self::Perception(error) => Some(error.as_ref()),
            Self::Identity(error) => Some(error.as_ref()),
            Self::Publication(error) => Some(error),
            Self::Cancelled(cancelled) => Some(cancelled),
        }
    }
}
