//! What the validator of represented stereo reports.
use std::fmt;

use crate::diagnostics::{EditError, EditErrorKind};
use crate::topology::{AtomIndex, BondIndex};
use crate::{
    molecule::BondOrder,
    stereo::{StereoElementId, StereoGroupId},
};

use super::StereoCarrier;

/// One way represented stereo is inconsistent with the graph or with the
/// other stereo assertions.
///
/// Elements and groups are named by ID; an element or group being added is
/// named by the ID it would receive.
#[derive(Debug, Clone, PartialEq, Eq)]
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
}

impl fmt::Display for StereoViolation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DuplicateStereoFocus { element, previous } => write!(
                f,
                "Stereo element {} and {previous} describe the same focus.", element.index()),
            Self::MissingStereoAtom { element, atom } => {
                write!(f, "Stereo element {} names a missing {atom}.", element.index())
            }
            Self::MissingStereoBond { element, bond } => {
                write!(f, "Stereo element {} names a missing {bond}.", element.index())
            }
            Self::InvalidTetrahedralCarrierCount {
                element,
                center,
                carrier_count,
            } => write!(
                f,
                "Stereo element {} at {center} has {carrier_count} carriers. A tetrahedral center needs four.", element.index()),
            Self::DuplicateTetrahedralCarrier {
                element,
                center,
                carrier,
            } => write!(
                f,
                "Stereo element {} at {center} lists {carrier} twice.", element.index()),
            Self::UnrepresentedTetrahedralNeighbor {
                element,
                center,
                neighbor,
            } => write!(
                f,
                "Stereo element {} at {center} omits its bonded neighbor {neighbor}.", element.index()),
            Self::TetrahedralCarrierNotAdjacent {
                element,
                center,
                carrier,
            } => write!(
                f,
                "Stereo element {} lists {carrier} as a carrier. It is not bonded to {center}.", element.index()),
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
                "Stereo element {} lists {carrier} as a carrier of {endpoint}. It is part of the double bond or cumulene.", element.index()),
            Self::DoubleBondCarrierNotAdjacent {
                element,
                endpoint,
                carrier,
            } => write!(
                f,
                "Stereo element {} lists {carrier} as a carrier. It is not bonded to {endpoint}.", element.index()),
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
                "Stereo element {} cannot use {carrier} as a carrier of {endpoint}. Double-bond carriers are atoms or implicit hydrogens.", element.index()),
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
                "Stereo element {} cannot use {carrier} as a carrier of {end}. Allene carriers are atoms or implicit hydrogens.", element.index()),
            Self::AlleneCarrierNotAdjacent {
                element,
                end,
                carrier,
            } => write!(
                f,
                "Stereo element {} lists {carrier} as a carrier. It is not a substituent of {end}.", element.index()),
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
                "Stereo element {} lists {carrier} as a carrier. It is an endpoint of the axis {axis}.", element.index()),
            Self::AxisCarrierNotAdjacent {
                element,
                axis,
                carrier,
            } => write!(
                f,
                "Stereo element {} lists {carrier} as a carrier. It is not bonded to exactly one endpoint of the axis {axis}.", element.index()),
            Self::UnsupportedAxisCarrier {
                element,
                axis,
                carrier,
            } => write!(
                f,
                "Stereo element {} cannot use {carrier} as a carrier of the axis {axis}. Axis carriers are atoms.", element.index()),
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
                write!(f, "Stereo element {} names a missing {group}.", element.index())
            }
            Self::EmptyStereoGroup { group } => {
                write!(f, "Stereo group {} has no members.", group.index())
            }
            Self::DuplicateStereoGroupMember { group, element } => {
                write!(f, "Stereo group {} lists {element} twice.", group.index())
            }
            Self::MissingStereoGroupMember { group, element } => {
                write!(f, "Stereo group {} lists a missing {element}.", group.index())
            }
            Self::InconsistentStereoGroupMembership { group, element } => write!(
                f,
                "Stereo group {} and {element} disagree about membership.", group.index()),
            Self::StereoElementAlreadyGrouped { element, group } => write!(
                f,
                "Stereo element {} already belongs to {group}.", element.index()),
        }
    }
}

impl EditError {
    /// The molecule's represented stereo elements and groups are
    /// inconsistent in every way `violations` lists. The message writes the
    /// first violation; the kind holds them all.
    pub(crate) fn stereo_validation(violations: Vec<StereoViolation>) -> Self {
        let message = match violations.first() {
            None => "The represented stereo is invalid.".to_owned(),
            Some(issue) => issue.to_string(),
        };
        Self::new(EditErrorKind::InvalidStereo(violations), message)
    }
}
