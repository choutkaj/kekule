//! What validation finds: issues and the report that orders them.

use crate::topology::TopologyAtomIndex;
use crate::units::{Quantity, CANONICAL_ANGLE_UNIT, CANONICAL_LENGTH_UNIT};

/// What a [`ValidationIssue`] is about, in the order a [`ValidationReport`]
/// lists the kinds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum ValidationIssueKind {
    /// [`ValidationIssue::Valence`].
    Valence,
    /// [`ValidationIssue::Charge`].
    Charge,
    /// [`ValidationIssue::BondLength`].
    BondLength,
    /// [`ValidationIssue::Clash`].
    Clash,
    /// [`ValidationIssue::Angle`].
    Angle,
}

/// One problem [`validate`](super::validate) found. Atoms are dense indices
/// of the validated structure's topology, in the order the value is
/// measured along; lengths and angles are in the canonical units (nm, rad).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ValidationIssue {
    /// The atom's bond orders, implicit hydrogens, and radical electrons add
    /// up to a valence that its element and formal charge do not take in
    /// the builder's table
    /// ([`builder_valences`](crate::structure::placement::builder_valences)).
    Valence {
        /// The atom.
        atom: TopologyAtomIndex,
        /// Its valence.
        valence: usize,
        /// The valences its element and charge take.
        allowed: &'static [u8],
    },
    /// The atom's formal charge is one its element does not take in the
    /// builder's table
    /// ([`builder_charges`](crate::structure::placement::builder_charges)).
    Charge {
        /// The atom.
        atom: TopologyAtomIndex,
        /// Its formal charge.
        charge: i8,
        /// The charges its element takes.
        allowed: &'static [i8],
    },
    /// The bond's length differs from its ideal length
    /// ([`ideal_bond_length`](crate::structure::placement::ideal_bond_length))
    /// by more than [`ValidationOptions::bond_tolerance`](super::ValidationOptions::bond_tolerance).
    BondLength {
        /// The bonded atoms.
        atoms: [TopologyAtomIndex; 2],
        /// The bond's length.
        length: Quantity<f64>,
        /// Its ideal length.
        ideal: Quantity<f64>,
    },
    /// Two atoms, neither bonded nor bonded to a common atom, lie closer
    /// than the least distance their radii allow, less
    /// [`ValidationOptions::hydrogen_bond_allowance`](super::ValidationOptions::hydrogen_bond_allowance)
    /// for a hydrogen-bond donor and acceptor.
    Clash {
        /// The atoms, the lower index first.
        atoms: [TopologyAtomIndex; 2],
        /// Their distance.
        distance: Quantity<f64>,
        /// The least distance their radii allow, less any hydrogen-bond
        /// allowance.
        minimum: Quantity<f64>,
    },
    /// The angle between two bonds at an atom differs from the nearest ideal
    /// angle of the atom's shape by more than
    /// [`ValidationOptions::angle_tolerance`](super::ValidationOptions::angle_tolerance).
    Angle {
        /// The atoms, the centre in the middle.
        atoms: [TopologyAtomIndex; 3],
        /// The angle.
        angle: Quantity<f64>,
        /// The nearest ideal angle of the centre's shape.
        ideal: Quantity<f64>,
    },
}

impl ValidationIssue {
    /// What the issue is about.
    pub const fn kind(&self) -> ValidationIssueKind {
        match self {
            Self::Valence { .. } => ValidationIssueKind::Valence,
            Self::Charge { .. } => ValidationIssueKind::Charge,
            Self::BondLength { .. } => ValidationIssueKind::BondLength,
            Self::Clash { .. } => ValidationIssueKind::Clash,
            Self::Angle { .. } => ValidationIssueKind::Angle,
        }
    }

    /// The atoms the issue concerns.
    pub fn atoms(&self) -> &[TopologyAtomIndex] {
        match self {
            Self::Valence { atom, .. } | Self::Charge { atom, .. } => std::slice::from_ref(atom),
            Self::BondLength { atoms, .. } | Self::Clash { atoms, .. } => atoms,
            Self::Angle { atoms, .. } => atoms,
        }
    }

    /// How far the value lies from what is expected, the measure that orders
    /// issues of one kind, worst first: the distance to the nearest allowed
    /// valence or charge, a bond's relative deviation from its ideal length,
    /// a clash's shortfall as a fraction of its least distance, and an
    /// angle's deviation from its ideal in radians. Issues of different kinds
    /// do not compare.
    pub fn severity(&self) -> f64 {
        match self {
            Self::Valence {
                valence, allowed, ..
            } => allowed
                .iter()
                .map(|allowed| usize::from(*allowed).abs_diff(*valence))
                .min()
                .unwrap_or(0) as f64,
            Self::Charge {
                charge, allowed, ..
            } => allowed
                .iter()
                .map(|allowed| allowed.abs_diff(*charge))
                .min()
                .map_or(0.0, f64::from),
            Self::BondLength { length, ideal, .. } => {
                (length_value(length) / length_value(ideal) - 1.0).abs()
            }
            Self::Clash {
                distance, minimum, ..
            } => 1.0 - length_value(distance) / length_value(minimum),
            Self::Angle { angle, ideal, .. } => (angle_value(angle) - angle_value(ideal)).abs(),
        }
    }
}

fn length_value(length: &Quantity<f64>) -> f64 {
    length.value_in(CANONICAL_LENGTH_UNIT).unwrap_or(f64::NAN)
}

fn angle_value(angle: &Quantity<f64>) -> f64 {
    angle.value_in(CANONICAL_ANGLE_UNIT).unwrap_or(f64::NAN)
}

/// The issues [`validate`](super::validate) found among the atoms it
/// validated: kinds in [`ValidationIssueKind`]'s order, and within a kind
/// the worst first by [`ValidationIssue::severity`], then by atoms.
#[derive(Debug, Clone, PartialEq)]
pub struct ValidationReport {
    pub(super) atom_count: usize,
    pub(super) issues: Vec<ValidationIssue>,
}

impl ValidationReport {
    /// The number of atoms validated.
    pub const fn atom_count(&self) -> usize {
        self.atom_count
    }

    /// The issues, in report order.
    pub fn issues(&self) -> &[ValidationIssue] {
        &self.issues
    }

    /// The issues of one kind, worst first.
    pub fn issues_of(&self, kind: ValidationIssueKind) -> &[ValidationIssue] {
        let start = self.issues.partition_point(|issue| issue.kind() < kind);
        let end = self.issues.partition_point(|issue| issue.kind() <= kind);
        &self.issues[start..end]
    }
}
