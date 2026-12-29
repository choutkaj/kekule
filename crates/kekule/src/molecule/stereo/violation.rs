//! What the validator of represented stereo reports.
use std::fmt;

use crate::failure::Capitalized;
use crate::molecule::{BondOrder, StereoElementId, StereoGroupId};
use crate::topology::{AtomIndex, BondIndex};

use super::StereoCarrier;

/// One way represented stereo is inconsistent with the graph or with the
/// other stereo assertions.
///
/// Elements and groups are named by ID; an element or group being added is
/// named by the ID it would receive.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum StereoViolation {
    /// Two elements assert the same focus.
    DuplicateStereoFocus {
        /// The later element.
        element: StereoElementId,
        /// The element that already asserts the focus.
        previous: StereoElementId,
    },
    /// The element references an atom that does not exist.
    MissingStereoAtom {
        /// The element.
        element: StereoElementId,
        /// The missing atom.
        atom: AtomIndex,
    },
    /// The element references a bond that does not exist.
    MissingStereoBond {
        /// The element.
        element: StereoElementId,
        /// The missing bond.
        bond: BondIndex,
    },
    /// A tetrahedral center does not have four carriers.
    InvalidTetrahedralCarrierCount {
        /// The element.
        element: StereoElementId,
        /// The center.
        center: AtomIndex,
        /// The number of carriers.
        carrier_count: usize,
    },
    /// A tetrahedral carrier appears twice.
    DuplicateTetrahedralCarrier {
        /// The element.
        element: StereoElementId,
        /// The center.
        center: AtomIndex,
        /// The repeated carrier.
        carrier: StereoCarrier,
    },
    /// A neighbor of a tetrahedral center is not one of its carriers.
    UnrepresentedTetrahedralNeighbor {
        /// The element.
        element: StereoElementId,
        /// The center.
        center: AtomIndex,
        /// The missing neighbor.
        neighbor: AtomIndex,
    },
    /// A tetrahedral atom carrier is not bonded to the center.
    TetrahedralCarrierNotAdjacent {
        /// The element.
        element: StereoElementId,
        /// The center.
        center: AtomIndex,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// A double-bond focus is not a double bond.
    InvalidDoubleBondOrder {
        /// The element.
        element: StereoElementId,
        /// The focus bond.
        bond: BondIndex,
        /// Its order.
        order: BondOrder,
    },
    /// The stated ends are neither the endpoints of the focus bond nor the
    /// ends of an odd cumulene whose middle bond it is.
    DoubleBondFocusMismatch {
        /// The element.
        element: StereoElementId,
        /// The focus bond.
        bond: BondIndex,
        /// The stated left endpoint.
        left: AtomIndex,
        /// The stated right endpoint.
        right: AtomIndex,
    },
    /// A double-bond carrier is the other endpoint of the focus, or the next
    /// atom of the cumulated chain.
    DoubleBondCarrierIsFocusAtom {
        /// The element.
        element: StereoElementId,
        /// The endpoint.
        endpoint: AtomIndex,
        /// The carrier.
        carrier: AtomIndex,
    },
    /// A double-bond atom carrier is not bonded to its endpoint.
    DoubleBondCarrierNotAdjacent {
        /// The element.
        element: StereoElementId,
        /// The endpoint.
        endpoint: AtomIndex,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// The element's implicit-hydrogen carriers on `atom` disagree with the
    /// atom's fixed implicit hydrogen count: a stereo center has exactly one
    /// implicit-hydrogen carrier per fixed implicit hydrogen, and a
    /// double-bond endpoint names one only when it has a fixed implicit
    /// hydrogen.
    ImplicitHydrogenCarrierMismatch {
        /// The element.
        element: StereoElementId,
        /// The center or endpoint.
        atom: AtomIndex,
        /// The atom's implicit hydrogen count: fixed, or inferred from the
        /// graph.
        implicit_hydrogens: u8,
    },
    /// A double-bond carrier is neither an atom nor an implicit hydrogen.
    UnsupportedDoubleBondCarrier {
        /// The element.
        element: StereoElementId,
        /// The endpoint.
        endpoint: AtomIndex,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// A double-bond endpoint has more than two substituents.
    DoubleBondEndpointOvercoordinated {
        /// The element.
        element: StereoElementId,
        /// The endpoint.
        endpoint: AtomIndex,
        /// Its substituents, excluding the other endpoint.
        substituent_count: usize,
    },
    /// The stated ends are not the ends of a cumulated chain with an even
    /// number of double bonds whose middle atom is the center.
    AlleneChainMismatch {
        /// The element.
        element: StereoElementId,
        /// The stated center.
        center: AtomIndex,
        /// The stated left end.
        left: AtomIndex,
        /// The stated right end.
        right: AtomIndex,
    },
    /// An allene carrier is neither an atom nor an implicit hydrogen.
    UnsupportedAlleneCarrier {
        /// The element.
        element: StereoElementId,
        /// The end.
        end: AtomIndex,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// An allene atom carrier is not a neighbor of its end outside the chain.
    AlleneCarrierNotAdjacent {
        /// The element.
        element: StereoElementId,
        /// The end.
        end: AtomIndex,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// An allene end has more than two substituents.
    AlleneEndOvercoordinated {
        /// The element.
        element: StereoElementId,
        /// The end.
        end: AtomIndex,
        /// Its substituents, excluding its chain neighbor.
        substituent_count: usize,
    },
    /// An axis carrier is an endpoint of the axis.
    AxisCarrierIsFocusAtom {
        /// The element.
        element: StereoElementId,
        /// The axis bond.
        axis: BondIndex,
        /// The carrier.
        carrier: AtomIndex,
    },
    /// An axis carrier is not bonded to exactly one axis endpoint.
    AxisCarrierNotAdjacent {
        /// The element.
        element: StereoElementId,
        /// The axis bond.
        axis: BondIndex,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// An axis carrier is not an explicit atom.
    UnsupportedAxisCarrier {
        /// The element.
        element: StereoElementId,
        /// The axis bond.
        axis: BondIndex,
        /// The carrier.
        carrier: StereoCarrier,
    },
    /// The axis carriers do not sit one at each endpoint.
    AxisCarrierEndpointMismatch {
        /// The element.
        element: StereoElementId,
        /// The axis bond.
        axis: BondIndex,
    },
    /// An axis endpoint has more than two substituents.
    AxisEndpointOvercoordinated {
        /// The element.
        element: StereoElementId,
        /// The endpoint.
        endpoint: AtomIndex,
        /// Its substituents, excluding the other endpoint.
        substituent_count: usize,
    },
    /// Group membership was set on an element directly; it changes only
    /// through stereo-group operations.
    GroupMembershipOutsideGroupEdit {
        /// The element.
        element: StereoElementId,
    },
    /// The element names a group that does not exist.
    MissingStereoGroup {
        /// The element.
        element: StereoElementId,
        /// The missing group.
        group: StereoGroupId,
    },
    /// The group has no members.
    EmptyStereoGroup {
        /// The group.
        group: StereoGroupId,
    },
    /// The group lists an element twice.
    DuplicateStereoGroupMember {
        /// The group.
        group: StereoGroupId,
        /// The repeated member.
        element: StereoElementId,
    },
    /// The group lists an element that does not exist.
    MissingStereoGroupMember {
        /// The group.
        group: StereoGroupId,
        /// The missing member.
        element: StereoElementId,
    },
    /// A group and an element disagree about the element's membership.
    InconsistentStereoGroupMembership {
        /// The group.
        group: StereoGroupId,
        /// The element.
        element: StereoElementId,
    },
    /// The element already belongs to another group.
    StereoElementAlreadyGrouped {
        /// The element.
        element: StereoElementId,
        /// The group it belongs to.
        group: StereoGroupId,
    },
    /// Splitting the molecule would separate the members of a correlated
    /// (non-absolute) group across molecules.
    SplitCorrelatedStereoGroup {
        /// The group.
        group: StereoGroupId,
    },
}

impl fmt::Display for StereoViolation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DuplicateStereoFocus { element, previous } => write!(
                f,
                "{} and {previous} describe the same focus.",
                Capitalized(element)
            ),
            Self::MissingStereoAtom { element, atom } => {
                write!(f, "{} names a missing {atom}.", Capitalized(element))
            }
            Self::MissingStereoBond { element, bond } => {
                write!(f, "{} names a missing {bond}.", Capitalized(element))
            }
            Self::InvalidTetrahedralCarrierCount {
                element,
                center,
                carrier_count,
            } => write!(
                f,
                "{} at {center} has {carrier_count} carriers. A tetrahedral center needs four.",
                Capitalized(element)
            ),
            Self::DuplicateTetrahedralCarrier {
                element,
                center,
                carrier,
            } => write!(
                f,
                "{} at {center} lists {carrier} twice.",
                Capitalized(element)
            ),
            Self::UnrepresentedTetrahedralNeighbor {
                element,
                center,
                neighbor,
            } => write!(
                f,
                "{} at {center} omits its bonded neighbor {neighbor}.",
                Capitalized(element)
            ),
            Self::TetrahedralCarrierNotAdjacent {
                element,
                center,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier. It is not bonded to {center}.",
                Capitalized(element)
            ),
            Self::InvalidDoubleBondOrder {
                element,
                bond,
                order,
            } => write!(
                f,
                "The focus {bond} of {element} is a {order} bond, not a double bond."
            ),
            Self::DoubleBondFocusMismatch {
                element,
                bond,
                left,
                right,
            } => write!(
                f,
                "The ends {left} and {right} of {element} are neither the atoms of {bond} nor the ends of a cumulene centered on it."
            ),
            Self::DoubleBondCarrierIsFocusAtom {
                element,
                endpoint,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier of {endpoint}. It is part of the double bond or cumulene.",
                Capitalized(element)
            ),
            Self::DoubleBondCarrierNotAdjacent {
                element,
                endpoint,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier. It is not bonded to {endpoint}.",
                Capitalized(element)
            ),
            Self::ImplicitHydrogenCarrierMismatch {
                element,
                atom,
                implicit_hydrogens,
            } => write!(
                f,
                "The implicit hydrogen carriers of {element} on {atom} do not match its {implicit_hydrogens} implicit hydrogens."
            ),
            Self::UnsupportedDoubleBondCarrier {
                element,
                endpoint,
                carrier,
            } => write!(
                f,
                "{} cannot use {carrier} as a carrier of {endpoint}. Double-bond carriers are atoms or implicit hydrogens.",
                Capitalized(element)
            ),
            Self::DoubleBondEndpointOvercoordinated {
                element,
                endpoint,
                substituent_count,
            } => write!(
                f,
                "The endpoint {endpoint} of {element} has {substituent_count} substituents. A double-bond endpoint has at most two."
            ),
            Self::AlleneChainMismatch {
                element,
                center,
                left,
                right,
            } => write!(
                f,
                "The ends {left} and {right} of {element} are not the ends of an allene centered on {center}."
            ),
            Self::UnsupportedAlleneCarrier {
                element,
                end,
                carrier,
            } => write!(
                f,
                "{} cannot use {carrier} as a carrier of {end}. Allene carriers are atoms or implicit hydrogens.",
                Capitalized(element)
            ),
            Self::AlleneCarrierNotAdjacent {
                element,
                end,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier. It is not a substituent of {end}.",
                Capitalized(element)
            ),
            Self::AlleneEndOvercoordinated {
                element,
                end,
                substituent_count,
            } => write!(
                f,
                "The end {end} of {element} has {substituent_count} substituents. An allene end has at most two."
            ),
            Self::AxisCarrierIsFocusAtom {
                element,
                axis,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier. It is an endpoint of the axis {axis}.",
                Capitalized(element)
            ),
            Self::AxisCarrierNotAdjacent {
                element,
                axis,
                carrier,
            } => write!(
                f,
                "{} lists {carrier} as a carrier. It is not bonded to exactly one endpoint of the axis {axis}.",
                Capitalized(element)
            ),
            Self::UnsupportedAxisCarrier {
                element,
                axis,
                carrier,
            } => write!(
                f,
                "{} cannot use {carrier} as a carrier of the axis {axis}. Axis carriers are atoms.",
                Capitalized(element)
            ),
            Self::AxisCarrierEndpointMismatch { element, axis } => write!(
                f,
                "The carriers of {element} are not one at each endpoint of the axis {axis}."
            ),
            Self::AxisEndpointOvercoordinated {
                element,
                endpoint,
                substituent_count,
            } => write!(
                f,
                "The axis endpoint {endpoint} of {element} has {substituent_count} substituents. An axis endpoint has at most two."
            ),
            Self::GroupMembershipOutsideGroupEdit { element } => write!(
                f,
                "The stereo group of {element} changed outside a stereo group edit."
            ),
            Self::MissingStereoGroup { element, group } => {
                write!(f, "{} names a missing {group}.", Capitalized(element))
            }
            Self::EmptyStereoGroup { group } => {
                write!(f, "{} has no members.", Capitalized(group))
            }
            Self::DuplicateStereoGroupMember { group, element } => {
                write!(f, "{} lists {element} twice.", Capitalized(group))
            }
            Self::MissingStereoGroupMember { group, element } => {
                write!(f, "{} lists a missing {element}.", Capitalized(group))
            }
            Self::InconsistentStereoGroupMembership { group, element } => write!(
                f,
                "{} and {element} disagree about membership.",
                Capitalized(group)
            ),
            Self::StereoElementAlreadyGrouped { element, group } => write!(
                f,
                "{} already belongs to {group}.",
                Capitalized(element)
            ),
            Self::SplitCorrelatedStereoGroup { group } => write!(
                f,
                "Splitting the molecule would separate the members of {group}."
            ),
        }
    }
}

/// The molecule's represented stereo elements and groups are inconsistent.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StereoValidationError {
    pub(crate) violations: Vec<StereoViolation>,
}

impl StereoValidationError {
    pub(crate) const fn new(violations: Vec<StereoViolation>) -> Self {
        Self { violations }
    }

    /// Every violation found.
    pub fn violations(&self) -> &[StereoViolation] {
        &self.violations
    }
}

/// Writes the first violation; [`Self::violations`] holds them all.
impl fmt::Display for StereoValidationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.violations.first() {
            None => formatter.write_str("The represented stereo is invalid."),
            Some(issue) => write!(formatter, "{issue}"),
        }
    }
}

impl std::error::Error for StereoValidationError {}
