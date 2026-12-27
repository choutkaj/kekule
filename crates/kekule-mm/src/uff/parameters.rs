//! The typed result of UFF parameterization.
use std::sync::Arc;

use kekule::topology::{InstanceAtomId, Topology};
use kekule::units::{
    Quantity, CANONICAL_ANGLE_UNIT, CANONICAL_ENERGY_UNIT, CANONICAL_FORCE_CONSTANT_UNIT,
    CANONICAL_LENGTH_UNIT,
};

use crate::uff::atom_types::UffAtomType;

/// A harmonic bond stretch, `k / 2 * (r - length)^2`.
#[derive(Debug, Clone, PartialEq)]
pub struct UffBond {
    pub(crate) atoms: [InstanceAtomId; 2],
    pub(crate) order: f64,
    pub(crate) length: f64,
    pub(crate) k: f64,
}

impl UffBond {
    /// The bonded atoms.
    pub const fn atoms(&self) -> [InstanceAtomId; 2] {
        self.atoms
    }

    /// The bond order UFF reads: 1, 2, 3 or 4 for a localized bond, 1.5 for an
    /// aromatic bond, and 1 for a dative bond.
    pub const fn order(&self) -> f64 {
        self.order
    }

    /// The rest length in nm, with UFF's bond-order and electronegativity
    /// corrections.
    pub fn length(&self) -> Quantity<f64> {
        Quantity::new(self.length, CANONICAL_LENGTH_UNIT)
    }

    /// The force constant in kJ/(mol nm^2).
    pub fn k(&self) -> Quantity<f64> {
        Quantity::new(self.k, CANONICAL_FORCE_CONSTANT_UNIT)
    }
}

/// An angle bend about the central (second) atom, as a cosine expansion in
/// the angle `theta`.
///
/// Without a [periodicity](Self::periodicity), the energy is the general form
/// `k * (C0 + C1 cos(theta) + C2 cos(2 theta))` with `C2 = 1 / (4 sin^2(theta0))`,
/// `C1 = -4 C2 cos(theta0)` and `C0 = C2 (2 cos^2(theta0) + 1)`, where
/// `theta0` is [`Self::angle`] and `sin^2(theta0)` is at least `1e-8`.
///
/// A periodicity `n` selects a form with minima at multiples of `2 pi / n`:
/// `k * (1 + cos(theta))` for linear centers and opposite neighbors (`n = 1`)
/// and `k / n^2 * (1 - cos(n theta))` for `n` of 2 (the axial pair of a
/// five-coordinate trigonal bipyramid), 3 (trigonal centers) and 4 (octahedral
/// centers). As in RDKit, these forms add `exp(-20 (theta - theta0 + 0.25))`
/// kcal/mol (times 4.184 kJ/kcal) when `cos(theta)` exceeds 0.8660, which keeps
/// substituents from collapsing onto each other.
#[derive(Debug, Clone, PartialEq)]
pub struct UffAngle {
    pub(crate) atoms: [InstanceAtomId; 3],
    pub(crate) k: f64,
    pub(crate) angle: f64,
    pub(crate) periodicity: Option<u8>,
}

impl UffAngle {
    /// The three atoms, the central atom second.
    pub const fn atoms(&self) -> [InstanceAtomId; 3] {
        self.atoms
    }

    /// The force constant in kJ/mol.
    pub fn k(&self) -> Quantity<f64> {
        Quantity::new(self.k, CANONICAL_ENERGY_UNIT)
    }

    /// The natural angle `theta0` in rad: the central atom type's, the fixed
    /// angle RDKit uses for sp2 centers in three- and four-membered rings, or
    /// that of a coordination geometry (see the crate docs).
    pub fn angle(&self) -> Quantity<f64> {
        Quantity::new(self.angle, CANONICAL_ANGLE_UNIT)
    }

    /// The periodicity `n` of a small-periodicity form, or `None` for the
    /// general cosine expansion.
    pub const fn periodicity(&self) -> Option<u8> {
        self.periodicity
    }
}

/// A proper torsion, `k * (1 + cos(n phi - phase))`, with UFF's barrier
/// `V = 2 k` already divided among the torsions about the central bond.
#[derive(Debug, Clone, PartialEq)]
pub struct UffTorsion {
    pub(crate) atoms: [InstanceAtomId; 4],
    pub(crate) k: f64,
    pub(crate) periodicity: u8,
    pub(crate) phase: f64,
}

impl UffTorsion {
    /// The four atoms, the central bond between the second and third.
    pub const fn atoms(&self) -> [InstanceAtomId; 4] {
        self.atoms
    }

    /// The amplitude `k` in kJ/mol, half this torsion's share of the barrier.
    pub fn k(&self) -> Quantity<f64> {
        Quantity::new(self.k, CANONICAL_ENERGY_UNIT)
    }

    /// The periodicity `n`: 2, 3 or 6.
    pub const fn periodicity(&self) -> u8 {
        self.periodicity
    }

    /// The phase in rad: 0 or pi.
    pub fn phase(&self) -> Quantity<f64> {
        Quantity::new(self.phase, CANONICAL_ANGLE_UNIT)
    }
}

/// An inversion (out-of-plane) term,
/// `k * (C0 + C1 cos(omega) + C2 cos(2 omega))`, where `omega` is the angle
/// between the bond from the central (second) atom to the fourth atom and the
/// plane of the first three atoms.
///
/// Each trigonal center has three inversion terms, one per atom leaving the
/// plane of the other two.
#[derive(Debug, Clone, PartialEq)]
pub struct UffInversion {
    pub(crate) atoms: [InstanceAtomId; 4],
    pub(crate) k: f64,
    pub(crate) coefficients: [f64; 3],
}

impl UffInversion {
    /// The four atoms: the central atom second, the out-of-plane atom fourth.
    pub const fn atoms(&self) -> [InstanceAtomId; 4] {
        self.atoms
    }

    /// The force constant in kJ/mol, a third of the center's.
    pub fn k(&self) -> Quantity<f64> {
        Quantity::new(self.k, CANONICAL_ENERGY_UNIT)
    }

    /// `C0`, `C1` and `C2`.
    pub const fn coefficients(&self) -> [f64; 3] {
        self.coefficients
    }
}

/// A complete UFF parameterization of one topology snapshot.
///
/// Every pair of atoms that is not [excluded](Self::excluded_pairs)
/// interacts through the Lennard-Jones potential
/// `D * ((x / r)^12 - 2 (x / r)^6)`, where `x` and `D` are the geometric means
/// of the two atom types' [distances](UffAtomType::vdw_distance) and
/// [depths](UffAtomType::vdw_depth). Pairs in different molecule instances
/// interact too. As in RDKit, a pair farther apart than `10 x` contributes
/// nothing, so the energy steps by about `2e-6 D` at that distance. UFF here
/// has no electrostatics.
#[derive(Debug, Clone)]
pub struct UffParameters {
    pub(crate) topology: Arc<Topology>,
    pub(crate) atom_types: Vec<UffAtomType>,
    pub(crate) approximated: Vec<InstanceAtomId>,
    pub(crate) bonds: Vec<UffBond>,
    pub(crate) angles: Vec<UffAngle>,
    pub(crate) torsions: Vec<UffTorsion>,
    pub(crate) inversions: Vec<UffInversion>,
    pub(crate) excluded: Vec<[InstanceAtomId; 2]>,
}

impl UffParameters {
    /// The exact topology snapshot that was parameterized.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// Clones the handle to the parameterized snapshot, without copying
    /// topology data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// One atom type per topology atom, in dense atom order.
    pub fn atom_types(&self) -> &[UffAtomType] {
        &self.atom_types
    }

    /// The atoms whose parameters are approximate, in dense atom order.
    ///
    /// RDKit's typing builds a label for each atom from its element,
    /// hybridization and oxidation state. When the table has no row for that
    /// label, as for the two-coordinate zinc of `C[Zn]C` or the sulfur of
    /// SF6, the atom takes a row of its element (see the crate docs), whose
    /// radius, electronegativity and torsion constants were fitted to another
    /// coordination, as was its natural angle where the angles use it. Atoms
    /// bonded to nothing, such as free metal ions, are not listed: they read
    /// only van der Waals parameters, which every row of an element shares.
    pub fn approximated_atoms(&self) -> &[InstanceAtomId] {
        &self.approximated
    }

    /// One bond stretch per bond.
    pub fn bonds(&self) -> &[UffBond] {
        &self.bonds
    }

    /// The angle bends.
    pub fn angles(&self) -> &[UffAngle] {
        &self.angles
    }

    /// The proper torsions.
    pub fn torsions(&self) -> &[UffTorsion] {
        &self.torsions
    }

    /// The inversion terms.
    pub fn inversions(&self) -> &[UffInversion] {
        &self.inversions
    }

    /// The atom pairs without a van der Waals interaction: bonded pairs and
    /// pairs bonded to a common atom, each with its lower molecule-local atom
    /// ID first, ordered by instance and then by atom IDs.
    pub fn excluded_pairs(&self) -> &[[InstanceAtomId; 2]] {
        &self.excluded
    }
}
