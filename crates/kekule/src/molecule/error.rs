use std::fmt;

use crate::failure::{CapacityExceeded, Capitalized};
use crate::properties::PropertyError;

use super::{AtomIndex, BondIndex, StereoElementId, StereoGroupId, StereoViolation};

/// Why a molecule or editor operation was rejected.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq)]
pub enum MoleculeError {
    /// The atom does not exist.
    InvalidAtomId(AtomIndex),
    /// The bond does not exist.
    InvalidBondId(BondIndex),
    /// The stereo element does not exist.
    InvalidStereoElementId(StereoElementId),
    /// The stereo group does not exist.
    InvalidStereoGroupId(StereoGroupId),
    /// A stereo element or group is inconsistent with the graph or with the
    /// other stereo assertions.
    InvalidStereoReference(StereoViolation),
    /// A bond would join an atom to itself.
    SelfBond(AtomIndex),
    /// A bond between these atoms already exists.
    DuplicateBond {
        /// One endpoint.
        a: AtomIndex,
        /// The other endpoint.
        b: AtomIndex,
    },
    /// A new atom, bond, stereo element or stereo group cannot be given a
    /// fixed-width ID.
    CapacityExceeded(CapacityExceeded),
    /// A property operation failed.
    Property(PropertyError),
    /// An atom's fixed implicit-hydrogen count would pass 255, the most an
    /// [`ImplicitHydrogens::Fixed`](super::ImplicitHydrogens::Fixed) count
    /// holds.
    HydrogenCountOverflow {
        /// The atom.
        atom: AtomIndex,
        /// The count it would hold.
        count: usize,
    },
}

impl fmt::Display for MoleculeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidAtomId(id) => write!(f, "{} does not exist.", Capitalized(id)),
            Self::InvalidBondId(id) => write!(f, "{} does not exist.", Capitalized(id)),
            Self::InvalidStereoElementId(id) => write!(f, "{} does not exist.", Capitalized(id)),
            Self::InvalidStereoGroupId(id) => write!(f, "{} does not exist.", Capitalized(id)),
            Self::InvalidStereoReference(issue) => write!(f, "{issue}"),
            Self::SelfBond(id) => write!(f, "Cannot bond {id} to itself."),
            Self::DuplicateBond { a, b } => {
                write!(f, "{} and {b} are already bonded.", Capitalized(a))
            }
            Self::CapacityExceeded(error) => error.fmt(f),
            Self::Property(_) => f.write_str("The molecule property is invalid."),
            Self::HydrogenCountOverflow { atom, count } => write!(
                f,
                "{} would have {count} implicit hydrogens. The most is 255.",
                Capitalized(atom)
            ),
        }
    }
}

impl std::error::Error for MoleculeError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Property(error) => Some(error),
            _ => None,
        }
    }
}

/// Failure to publish checked molecule construction or editing state.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum MoleculePublicationError {
    /// The draft has no atoms.
    EmptyGraph,
    /// The draft is not one connected graph; every published molecule is.
    Disconnected {
        /// The number of graph components.
        components: usize,
    },
    /// Represented stereo is inconsistent with the graph or with itself.
    InvalidStereo(StereoViolation),
    /// A neutral chlorine, bromine, or iodine with only oxygen neighbors and
    /// explicit valence 3, 5, or 7 still has `X=O` bonds. Canonical chemistry
    /// separates them as `[X+]-[O-]`; call
    /// [`MoleculeEditor::normalize_oxohalogens`](super::MoleculeEditor::normalize_oxohalogens)
    /// before publishing.
    UnnormalizedOxohalogen {
        /// The halogen.
        atom: AtomIndex,
    },
}

impl fmt::Display for MoleculePublicationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyGraph => formatter.write_str("The molecule has no atoms."),
            Self::Disconnected { components } => write!(
                formatter,
                "The molecule is not connected. It has {components} components."
            ),
            Self::InvalidStereo(issue) => write!(formatter, "{issue}"),
            Self::UnnormalizedOxohalogen { atom } => write!(
                formatter,
                "Halogen {atom} has oxo double bonds. Normalize oxohalogens first."
            ),
        }
    }
}

impl std::error::Error for MoleculePublicationError {}

/// An atom's implicit hydrogen count is inferred but not perceived, so an
/// operation that needs every hydrogen cannot run.
///
/// Missing valence perception is not zero hydrogens. Perceive valence, for
/// example with `Molecule::perceive`, before the operation.
///
/// Writes `The hydrogen count of atom 3 is unknown. Perceive valence first,
/// with permissive validation if strict validation fails.`
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct UnknownHydrogenCount {
    atom: AtomIndex,
}

impl UnknownHydrogenCount {
    /// Reports that the hydrogen count of `atom` is unknown.
    pub const fn new(atom: AtomIndex) -> Self {
        Self { atom }
    }

    /// The atom whose implicit hydrogen count is unknown.
    pub const fn atom(&self) -> AtomIndex {
        self.atom
    }
}

impl fmt::Display for UnknownHydrogenCount {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "The hydrogen count of {} is unknown. Perceive valence first, with permissive \
             validation if strict validation fails.",
            self.atom
        )
    }
}

impl std::error::Error for UnknownHydrogenCount {}
