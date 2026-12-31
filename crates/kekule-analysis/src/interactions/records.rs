//! The interaction records a search returns, with their kinds, roles, ends, and
//! angles.

use std::sync::Arc;

use kekule_core::math::{Point3, Vector3};
use kekule_core::topology::{AtomIndex, Topology};
use kekule_core::units::{Angle, Length};

use super::HydrogenBondCriteria;
#[cfg(doc)]
use super::{find_interactions_within, CationPiCriteria, PiStackingCriteria};

/// The type of an interaction.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum InteractionKind {
    /// A hydrogen bond from a donor to an acceptor.
    HydrogenBond,
    /// A salt bridge between an anion and a cation.
    SaltBridge,
    /// Parallel π stacking of two aromatic rings.
    PiStackingParallel,
    /// T-shaped π stacking of two aromatic rings.
    PiStackingTShaped,
    /// A cation over an aromatic ring.
    CationPi,
    /// A halogen bond from a carbon-bound halogen to an acceptor.
    HalogenBond,
    /// A metal and an atom coordinating it.
    MetalCoordination,
    /// Two hydrophobic atoms in contact.
    HydrophobicContact,
}

named_enum! {
    /// The type in words, such as `hydrogen bond` or `cation-pi`.
    InteractionKind, "interaction kind", {
        HydrogenBond => "hydrogen bond",
        SaltBridge => "salt bridge",
        PiStackingParallel => "parallel pi stacking",
        PiStackingTShaped => "T-shaped pi stacking",
        CationPi => "cation-pi",
        HalogenBond => "halogen bond",
        MetalCoordination => "metal coordination",
        HydrophobicContact => "hydrophobic contact",
    }
}

/// The part one end plays in an interaction.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum InteractionRole {
    /// A hydrogen-bond donor.
    Donor,
    /// A hydrogen-bond or halogen-bond acceptor.
    Acceptor,
    /// A negatively charged group.
    Anion,
    /// A positively charged group.
    Cation,
    /// An aromatic ring.
    Ring,
    /// A halogen-bond donor's halogen.
    HalogenDonor,
    /// A metal.
    Metal,
    /// An atom coordinating a metal.
    MetalLigand,
    /// A hydrophobic atom.
    Hydrophobic,
}

named_enum! {
    /// The part in words, such as `donor` or `metal ligand`.
    InteractionRole, "interaction role", {
        Donor => "donor",
        Acceptor => "acceptor",
        Anion => "anion",
        Cation => "cation",
        Ring => "ring",
        HalogenDonor => "halogen donor",
        Metal => "metal",
        MetalLigand => "metal ligand",
        Hydrophobic => "hydrophobic",
    }
}

/// The angle an [`Interaction`] reports.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum InteractionAngle {
    /// D–H…A of a hydrogen bond with an explicit hydrogen.
    DonorHydrogenAcceptor,
    /// X–D…A at one heavy neighbor X of a hydrogen-bond donor, without
    /// explicit hydrogens.
    NeighborDonorAcceptor,
    /// D…A–Y at one heavy neighbor Y of a hydrogen-bond acceptor.
    DonorAcceptorNeighbor,
    /// C–X…A of a halogen bond.
    CarbonHalogenAcceptor,
    /// X…A–Y at one heavy neighbor Y of a halogen-bond acceptor.
    HalogenAcceptorNeighbor,
    /// The angle between two rings' planes, from 0° to 90°.
    RingPlanes,
    /// The angle between a ring's normal and the line from its center to a
    /// cation's charge center, from 0° to 90°.
    RingNormalCation,
}

/// One end of an [`Interaction`].
#[derive(Debug, Clone, PartialEq)]
pub struct InteractionEnd {
    /// The part this end plays.
    pub role: InteractionRole,
    /// The end's atoms in its own side's topology: one atom, a ring's atoms
    /// in order around it, or a charged group's atoms, charged atoms first.
    pub atoms: Vec<AtomIndex>,
    /// The explicit hydrogen of a hydrogen-bond donor, when it has one.
    pub hydrogen: Option<AtomIndex>,
    /// The point to draw the interaction to, in nm: the atom's position, a
    /// ring's center, or a charged group's charge center.
    pub center: Point3,
    /// A ring's unit normal; `None` for other ends.
    pub normal: Option<Vector3>,
}

/// One non-covalent interaction between an end of the first side, or set,
/// and an end of the second.
#[derive(Debug, Clone, PartialEq)]
pub struct Interaction {
    /// The interaction's type.
    pub kind: InteractionKind,
    /// The end from the first side or set.
    pub first: InteractionEnd,
    /// The end from the second side or set.
    pub second: InteractionEnd,
    /// The distance between the ends' centers: donor to acceptor, halogen to
    /// acceptor, metal to ligand, atom to atom, or between charge and ring
    /// centers.
    pub distance: Length,
    /// The hydrogen–acceptor distance of a hydrogen bond with an explicit
    /// hydrogen.
    pub hydrogen_distance: Option<Length>,
    /// The offset of π stacking or cation–π; see [`PiStackingCriteria`] and
    /// [`CationPiCriteria`].
    pub offset: Option<Length>,
    /// The angles the interaction's criteria test, one per neighbor where
    /// they concern neighbors.
    pub angles: Vec<(InteractionAngle, Angle)>,
}

/// The interactions one search found, sorted by kind, then by the first and
/// second ends' atoms.
#[derive(Debug, Clone)]
pub struct Interactions {
    pub(super) first: Arc<Topology>,
    pub(super) second: Arc<Topology>,
    pub(super) within: bool,
    pub(super) hydrogen_bond: HydrogenBondCriteria,
    pub(super) min_bond_separation: usize,
    pub(super) interactions: Vec<Interaction>,
}

impl Interactions {
    /// The interactions found.
    pub fn interactions(&self) -> &[Interaction] {
        &self.interactions
    }

    /// The interactions of one kind.
    pub fn of_kind(&self, kind: InteractionKind) -> impl Iterator<Item = &Interaction> + '_ {
        self.interactions
            .iter()
            .filter(move |interaction| interaction.kind == kind)
    }

    /// Whether one structure was searched ([`find_interactions_within`]).
    pub const fn is_within(&self) -> bool {
        self.within
    }

    /// The topology of the first side's atom indices.
    pub fn first_topology(&self) -> &Topology {
        &self.first
    }

    /// The topology of the second side's atom indices; the first's when one
    /// structure was searched.
    pub fn second_topology(&self) -> &Topology {
        &self.second
    }
}
