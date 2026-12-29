use std::fmt;

use crate::failure::{CapacityExceeded, Capitalized, TopologyMismatch};
use crate::molecule::{StereoElementId, StereoGroupId, StereoViolation};
use crate::properties::{PropertyDomain, PropertyError};

use super::{AtomIndex, BondIndex, ChainIndex, ResidueIndex};

/// Why a topology edit or its publication was rejected. A rejected edit
/// changes nothing, and a rejected publication publishes nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TopologyEditError {
    /// The atom is deleted or does not exist.
    InvalidAtom(AtomIndex),
    /// The bond is deleted or does not exist.
    InvalidBond(BondIndex),
    /// The chain is deleted or does not exist.
    InvalidChain(ChainIndex),
    /// The residue is deleted or does not exist.
    InvalidResidue(ResidueIndex),
    /// The stereo element does not exist.
    InvalidStereoElement(StereoElementId),
    /// The stereo group does not exist.
    InvalidStereoGroup(StereoGroupId),
    /// A stereo element or group is inconsistent with the graph or with the
    /// other stereo assertions.
    InvalidStereo(Box<StereoViolation>),
    /// A bond would join an atom to itself.
    SelfBond(AtomIndex),
    /// A bond between these atoms already exists.
    DuplicateBond {
        /// One endpoint.
        a: AtomIndex,
        /// The other endpoint.
        b: AtomIndex,
    },
    /// A new atom, bond, stereo element, stereo group, residue, or chain
    /// cannot be given a fixed-width index.
    CapacityExceeded(CapacityExceeded),
    /// An edit would raise an atom's fixed implicit-hydrogen count past 255,
    /// the most an
    /// [`ImplicitHydrogens::Fixed`](crate::molecule::ImplicitHydrogens::Fixed)
    /// count holds.
    HydrogenCountOverflow {
        /// The atom.
        atom: AtomIndex,
        /// The count it would hold.
        count: usize,
    },
    /// Bonds an edit added to an atom took it past its largest allowed
    /// valence, with no hydrogen left to give up.
    HydrogenDeficit {
        /// The atom.
        atom: AtomIndex,
        /// The hydrogens it lacks.
        missing: usize,
    },
    /// A neutral chlorine, bromine, or iodine with only oxygen neighbors and
    /// explicit valence 3, 5, or 7 still has `X=O` bonds. Canonical
    /// chemistry separates them as `[X+]-[O-]`; call
    /// [`TopologyEditor::normalize_oxohalogens`](super::TopologyEditor::normalize_oxohalogens)
    /// before publishing.
    UnnormalizedOxohalogen {
        /// The halogen.
        atom: AtomIndex,
    },
    /// A selection or value of another topology layout was given.
    TopologyMismatch(TopologyMismatch),
    /// A property edit failed; see the source.
    Property(Box<PropertyError>),
    /// Property rows of an appended topology could not be copied into a
    /// table.
    AppendProperty {
        /// The table whose rows could not be appended.
        domain: PropertyDomain,
        /// The cause, also the source.
        error: Box<PropertyError>,
    },
}

impl TopologyEditError {
    pub(crate) fn invalid_stereo(violation: StereoViolation) -> Self {
        Self::InvalidStereo(Box::new(violation))
    }

    pub(crate) fn append_property(domain: PropertyDomain) -> impl Fn(PropertyError) -> Self {
        move |error| Self::AppendProperty {
            domain,
            error: Box::new(error),
        }
    }
}

impl fmt::Display for TopologyEditError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidAtom(id) => missing(f, id),
            Self::InvalidBond(id) => missing(f, id),
            Self::InvalidChain(id) => missing(f, id),
            Self::InvalidResidue(id) => missing(f, id),
            Self::InvalidStereoElement(id) => missing(f, id),
            Self::InvalidStereoGroup(id) => missing(f, id),
            Self::InvalidStereo(issue) => write!(f, "{issue}"),
            Self::SelfBond(id) => write!(f, "Cannot bond {id} to itself."),
            Self::DuplicateBond { a, b } => {
                write!(f, "{} and {b} are already bonded.", Capitalized(a))
            }
            Self::CapacityExceeded(error) => error.fmt(f),
            Self::HydrogenCountOverflow { atom, count } => write!(
                f,
                "{} would have {count} implicit hydrogens. The most is 255.",
                Capitalized(atom)
            ),
            Self::HydrogenDeficit { atom, missing } => write!(
                f,
                "{} has {missing} more bond valence than its hydrogens can give up. \
                 Delete a hydrogen, or set its hydrogen count or charge.",
                Capitalized(atom)
            ),
            Self::UnnormalizedOxohalogen { atom } => write!(
                f,
                "Halogen {atom} has oxo double bonds. Normalize oxohalogens first."
            ),
            Self::TopologyMismatch(mismatch) => mismatch.fmt(f),
            Self::Property(_) => f.write_str("Cannot edit the topology properties."),
            Self::AppendProperty { domain, .. } => {
                write!(f, "Cannot append the {domain} properties.")
            }
        }
    }
}

fn missing(f: &mut fmt::Formatter<'_>, id: &dyn fmt::Display) -> fmt::Result {
    write!(f, "{} does not exist.", Capitalized(id))
}

impl std::error::Error for TopologyEditError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Property(error) => Some(error.as_ref()),
            Self::AppendProperty { error, .. } => Some(error.as_ref()),
            _ => None,
        }
    }
}

impl From<PropertyError> for TopologyEditError {
    fn from(error: PropertyError) -> Self {
        Self::Property(Box::new(error))
    }
}
