//! What placement edits report: attachment sites, placed and removed atoms
//! and hydrogens, and the placement errors.

use crate::diagnostics::{AnalysisError, AnalysisErrorKind};
use kekule_core::diagnostics::LimitExceeded;
use kekule_core::molecule::{BondOrder, Element};
use kekule_core::topology::{AtomIndex, BondIndex};

#[cfg(doc)]
use super::Placement;

/// Where [`Placement::attach_atom`] puts the new atom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AttachmentSite {
    /// In place of this explicit hydrogen of the parent, which is deleted;
    /// the new atom lies along the parent–hydrogen direction.
    Hydrogen(AtomIndex),
    /// At the parent's free position nearest this direction, which need not
    /// be normalized.
    Toward(kekule_core::math::Vector3),
}

/// The atom [`Placement::attach_atom`] added.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AttachedAtom {
    /// The new atom.
    pub atom: AtomIndex,
    /// The new bond to the parent.
    pub bond: BondIndex,
    /// The explicit hydrogens of the parent deleted for it, which no longer
    /// name draft atoms: under [`AttachmentSite::Hydrogen`] that hydrogen
    /// first, then those a multiple bond takes.
    pub replaced_hydrogens: Vec<AtomIndex>,
}

/// The atoms [`Placement::attach_fragment`] added.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AttachedFragment {
    /// The new atoms with the fragment molecule's atoms they copy, in
    /// molecule order; the leaving atom and its branch are absent.
    pub atoms: Vec<(AtomIndex, AtomIndex)>,
    /// The new atom bonded to the parent.
    pub attachment: AtomIndex,
    /// The new bond to the parent.
    pub bond: BondIndex,
    /// The explicit hydrogens of the parent deleted for it, which no longer
    /// name draft atoms: under [`AttachmentSite::Hydrogen`] that hydrogen
    /// first, then those a multiple bond takes.
    pub replaced_hydrogens: Vec<AtomIndex>,
}

/// The atoms [`Placement::fuse_fragment`] added and removed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FusedFragment {
    /// The new atoms with the fragment molecule's atoms they copy, in
    /// molecule order; the fragment's two fused atoms and their hydrogens
    /// are absent.
    pub atoms: Vec<(AtomIndex, AtomIndex)>,
    /// The fragment's fusion-bond atoms with the target atoms they merged
    /// into.
    pub fused_atoms: [(AtomIndex, AtomIndex); 2],
    /// The target bond, now shared by the two rings.
    pub bond: BondIndex,
    /// The explicit hydrogens of the target atoms that were deleted, which
    /// no longer name draft atoms.
    pub removed_hydrogens: Vec<AtomIndex>,
}

/// The atoms [`Placement::place_fragment`] added.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PlacedFragment {
    /// The new atoms with the fragment molecule's atoms they copy, in
    /// molecule order.
    pub atoms: Vec<(AtomIndex, AtomIndex)>,
}

/// What [`Placement::settle_atoms`] did to one atom.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SettledAtom {
    /// The settled atom.
    pub atom: AtomIndex,
    /// Its new hydrogens.
    pub added_hydrogens: Vec<AtomIndex>,
    /// Its deleted hydrogens, which no longer name draft atoms.
    pub removed_hydrogens: Vec<AtomIndex>,
    /// Its kept hydrogens that moved to ideal positions.
    pub moved_hydrogens: Vec<AtomIndex>,
    /// The atoms of the sides that turned about the atom to give its
    /// neighbors the angles of its shape; empty when none turned.
    pub turned_atoms: Vec<AtomIndex>,
    /// Whether an angle between the atom's neighbors is off its shape's but
    /// they lie in a ring with the atom, so they did not turn.
    pub angle_in_ring: bool,
}

/// What [`Placement::settle_atoms`] did: one entry per distinct atom
/// asked for, in request order, except hydrogens that belong to another
/// atom.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SettledAtomsReport {
    /// Per-atom outcomes.
    pub atoms: Vec<SettledAtom>,
}

impl SettledAtomsReport {
    /// The number of hydrogens added.
    pub fn added_count(&self) -> usize {
        self.atoms
            .iter()
            .map(|atom| atom.added_hydrogens.len())
            .sum()
    }
    /// The number of hydrogens deleted.
    pub fn removed_count(&self) -> usize {
        self.atoms
            .iter()
            .map(|atom| atom.removed_hydrogens.len())
            .sum()
    }
}

/// What [`Placement::settle_bonds`] did to one bond.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SettledBond {
    /// The settled bond.
    pub bond: BondIndex,
    /// The atoms of the side that moved along the bond to give it its ideal
    /// length; empty when none moved.
    pub moved_atoms: Vec<AtomIndex>,
    /// Whether the bond's length is off its ideal one but the bond lies in a
    /// ring, so no side moved.
    pub in_ring: bool,
}

/// What [`Placement::settle_bonds`] did: one entry per distinct bond
/// asked for, in request order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SettledBondsReport {
    /// Per-bond outcomes.
    pub bonds: Vec<SettledBond>,
}

/// `Atom 3`, for `atom` at the start of a sentence.
fn atom_subject(atom: AtomIndex) -> String {
    format!("Atom {}", atom.index())
}

/// The error of an atom whose represented valence exceeds its element's.
pub(crate) fn invalid_valence(atom: AtomIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::InvalidValence { atom },
        format!("{} exceeds its valence.", atom_subject(atom)),
    )
}

/// The error of an atom without a free site for a substituent.
pub(crate) fn no_free_position(atom: AtomIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::NoFreePosition { atom },
        format!("{} has no free position.", atom_subject(atom)),
    )
}

/// The error of an atom that would arrange more than six domains.
pub(crate) fn unsupported_geometry(atom: AtomIndex, domains: usize) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::UnsupportedGeometry { atom, domains },
        format!(
            "{} would arrange {domains} electron domains. At most 6 are supported.",
            atom_subject(atom)
        ),
    )
}

/// The error of an atom whose neighbors give it no orientation.
pub(crate) fn degenerate_neighbors(atom: AtomIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::DegenerateNeighbors { atom },
        format!("The neighbors of {atom} give it no orientation."),
    )
}

/// The error of a bond between elements without a covalent radius.
pub(crate) fn unknown_bond_length(first: Element, second: Element) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::UnknownBondLength { first, second },
        format!(
            "No bond length is known between {} and {}.",
            first.symbol(),
            second.symbol()
        ),
    )
}

/// The error of a `hydrogen` that is not an explicit hydrogen singly bonded
/// to `atom`.
pub(crate) fn not_replaceable_hydrogen(atom: AtomIndex, hydrogen: AtomIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::NotReplaceableHydrogen { atom, hydrogen },
        format!(
            "{} is not an explicit hydrogen singly bonded to {atom}.",
            atom_subject(hydrogen)
        ),
    )
}

/// The error of a direction that is zero or not finite.
pub(crate) fn invalid_direction() -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::InvalidDirection,
        "The direction is zero or not finite.",
    )
}

/// The error of an atom whose stereo names an implicit hydrogen.
pub(crate) fn stereo_hydrogen(atom: AtomIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::StereoHydrogen { atom },
        format!("Cannot place the hydrogens of {atom}. Its stereo names an implicit hydrogen."),
    )
}

/// The error of an atom whose stored configuration no placement realizes.
pub(crate) fn stereo_placement(atom: AtomIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::StereoPlacement { atom },
        format!("Cannot place the atoms of {atom} as its stereo requires."),
    )
}

/// The error of an atom that would have `count` implicit hydrogens.
pub(crate) fn hydrogen_count_overflow(atom: AtomIndex, count: usize) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::HydrogenCountOverflow { atom, count },
        format!(
            "{} would have {count} implicit hydrogens, more than a count can hold.",
            atom_subject(atom)
        ),
    )
}

/// The error of more added hydrogens than `limit` allows.
pub(crate) fn hydrogen_limit(limit: LimitExceeded) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::Limit(limit),
        format!("Hydrogen placement exceeded its {}.", limit.describe()),
    )
}

/// The error of a fragment `name` that no library fragment has.
pub(crate) fn unknown_fragment(name: &str) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::UnknownFragment,
        format!("No fragment is named {name:?}."),
    )
}

/// The error of a fragment atom to attach through that carries no hydrogen.
pub(crate) fn fragment_atom_without_hydrogen(fragment: &str, atom: AtomIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::FragmentAtomWithoutHydrogen { atom },
        format!(
            "{} of fragment {fragment:?} carries no hydrogen.",
            atom_subject(atom)
        ),
    )
}

/// The error of a group fragment asked to fuse as a ring.
pub(crate) fn not_ring_fragment(fragment: &str) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::NotRingFragment,
        format!("Fragment {fragment:?} is a group, not a ring."),
    )
}

/// The error of a fusion bond that ends at a hydrogen.
pub(crate) fn fusion_at_hydrogen(bond: BondIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::FusionAtHydrogen { bond },
        format!("Cannot fuse a ring onto {bond}. It ends at a hydrogen."),
    )
}

/// The error of a fusion bond that is neither single nor double.
pub(crate) fn fusion_bond_order(bond: BondIndex, order: BondOrder) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::FusionBondOrder { bond, order },
        format!(
            "Cannot fuse a ring onto {bond}. It is {} bond.",
            order_phrase(order)
        ),
    )
}

/// The error of a fusion bond already shared by two rings.
pub(crate) fn shared_fusion_bond(bond: BondIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::SharedFusionBond { bond },
        format!("Cannot fuse a ring onto {bond}. It is already shared by two rings."),
    )
}

/// The error of a fusion bond whose stereo puts the ring bonds trans.
pub(crate) fn trans_fusion_bond(bond: BondIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::TransFusionBond { bond },
        format!("Cannot fuse a ring onto {bond}. Its stereo puts the ring bonds trans."),
    )
}

/// The error of a fusion bond atom that carries no hydrogen.
pub(crate) fn fusion_atom_without_hydrogen(bond: BondIndex, atom: AtomIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::FusionAtomWithoutHydrogen { bond, atom },
        format!(
            "Cannot fuse a ring onto {bond}. {} carries no hydrogen.",
            atom_subject(atom)
        ),
    )
}

/// The error of a stereocenter with no two branches that can move.
pub(crate) fn no_movable_branches(atom: AtomIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::NoMovableBranches { atom },
        format!("Cannot invert {atom}. No two of its branches can move without breaking a ring."),
    )
}

/// The error of a bond to flip that is not double.
pub(crate) fn not_double_bond(bond: BondIndex, order: BondOrder) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::NotDoubleBond { bond, order },
        format!("Cannot flip {bond}. It is {} bond.", order_phrase(order)),
    )
}

/// The error of a bond to flip that lies in a ring.
pub(crate) fn ring_bond(bond: BondIndex) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::RingBond { bond },
        format!("Cannot flip {bond}. It is in a ring."),
    )
}

/// `a single`, `a dative`, and so on, for a bond of `order`.
fn order_phrase(order: BondOrder) -> &'static str {
    match order {
        BondOrder::Zero => "a zero-order",
        BondOrder::Single => "a single",
        BondOrder::Double => "a double",
        BondOrder::Triple => "a triple",
        BondOrder::Quadruple => "a quadruple",
        BondOrder::Dative => "a dative",
    }
}
