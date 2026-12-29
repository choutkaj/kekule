//! Bonded terms and constraints of a molecular-mechanics system.

use kekule::topology::TopologyAtomIndex;
use kekule::units::{Angle, Length, MolarEnergy};

use crate::error::{finite, positive, MmParameter, MmSystemError};

/// A harmonic bond stretch, `k / 2 * (r - length)^2`.
#[derive(Debug, Clone, PartialEq)]
pub struct HarmonicBond {
    atoms: [TopologyAtomIndex; 2],
    k: f64,
    length: f64,
}

impl HarmonicBond {
    /// A bond between `atoms` with force constant `k`, in kJ/(mol nm²), and
    /// rest `length`.
    ///
    /// # Errors
    ///
    /// [`MmSystemError::InvalidParameter`] for a value that is not finite.
    pub fn new(
        atoms: [TopologyAtomIndex; 2],
        k: f64,
        length: Length,
    ) -> Result<Self, MmSystemError> {
        Ok(Self {
            atoms,
            k: finite(MmParameter::BondK, k)?,
            length: finite(MmParameter::BondLength, length.as_nm())?,
        })
    }

    /// The two bonded atoms.
    pub const fn atoms(&self) -> [TopologyAtomIndex; 2] {
        self.atoms
    }

    /// The force constant in kJ/(mol nm²).
    pub const fn k(&self) -> f64 {
        self.k
    }

    /// The rest length.
    pub const fn length(&self) -> Length {
        Length::from_nm(self.length)
    }

    pub(crate) const fn values(&self) -> (f64, f64) {
        (self.k, self.length)
    }
}

/// A harmonic angle bend, `k / 2 * (theta - angle)^2`, about the second atom.
#[derive(Debug, Clone, PartialEq)]
pub struct HarmonicAngle {
    atoms: [TopologyAtomIndex; 3],
    k: f64,
    angle: f64,
}

impl HarmonicAngle {
    /// An angle over `atoms`, the central atom second, with force constant
    /// `k`, in kJ/(mol rad²), and rest `angle`.
    ///
    /// # Errors
    ///
    /// [`MmSystemError::InvalidParameter`] for a value that is not finite.
    pub fn new(atoms: [TopologyAtomIndex; 3], k: f64, angle: Angle) -> Result<Self, MmSystemError> {
        Ok(Self {
            atoms,
            k: finite(MmParameter::AngleK, k)?,
            angle: finite(MmParameter::Angle, angle.as_radians())?,
        })
    }

    /// The three atoms, the central atom second.
    pub const fn atoms(&self) -> [TopologyAtomIndex; 3] {
        self.atoms
    }

    /// The force constant in kJ/(mol rad²).
    pub const fn k(&self) -> f64 {
        self.k
    }

    /// The rest angle.
    pub const fn angle(&self) -> Angle {
        Angle::from_radians(self.angle)
    }

    pub(crate) const fn values(&self) -> (f64, f64) {
        (self.k, self.angle)
    }
}

/// The functional form of a [`CosineAngle`], in the angle `theta` at the
/// central atom.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CosineAngleForm {
    /// `C0 + C1 cos(theta) + C2 cos(2 theta)`.
    General {
        /// `C0`, `C1` and `C2`.
        coefficients: [f64; 3],
    },
    /// A form with minima at multiples of `2 pi / n`: `1 + cos(theta)` for
    /// `n = 1`, and `(1 - cos(n theta)) / n^2` for `n` of 2, 3 and 4.
    ///
    /// As in RDKit's UFF, these forms also add a penalty against collapsing
    /// angles: `4.184 * exp(-20 (theta - theta0 + 0.25))` kJ/mol, RDKit's
    /// 1 kcal/mol times that exponential, whenever `cos(theta)` exceeds
    /// 0.8660, that is below about 30 degrees. The penalty, unlike the form,
    /// is not multiplied by the term's `k`, and it makes the energy
    /// discontinuous where `cos(theta)` crosses 0.8660.
    Periodic {
        /// The periodicity `n`, from 1 to 4.
        n: u8,
        /// The natural angle `theta0` that the penalty counts from.
        theta0: Angle,
    },
}

/// An angle bend `k` times a [`CosineAngleForm`], about the second atom.
#[derive(Debug, Clone, PartialEq)]
pub struct CosineAngle {
    atoms: [TopologyAtomIndex; 3],
    k: f64,
    form: CosineAngleForm,
}

impl CosineAngle {
    /// An angle over `atoms`, the central atom second, with force constant
    /// `k` and functional `form`.
    ///
    /// # Errors
    ///
    /// - [`MmSystemError::InvalidParameter`] for a value that is not finite.
    /// - [`MmSystemError::InvalidAnglePeriodicity`] unless a periodic form's
    ///   `n` is 1, 2, 3 or 4.
    pub fn new(
        atoms: [TopologyAtomIndex; 3],
        k: MolarEnergy,
        form: CosineAngleForm,
    ) -> Result<Self, MmSystemError> {
        let k = finite(MmParameter::CosineAngleK, k.as_kj_per_mol())?;
        let form = match form {
            CosineAngleForm::General { coefficients } => {
                for c in coefficients {
                    finite(MmParameter::CosineAngleCoefficient, c)?;
                }
                CosineAngleForm::General { coefficients }
            }
            CosineAngleForm::Periodic { n, theta0 } => {
                if !(1..=4).contains(&n) {
                    return Err(MmSystemError::InvalidAnglePeriodicity(n));
                }
                finite(MmParameter::Angle, theta0.as_radians())?;
                CosineAngleForm::Periodic { n, theta0 }
            }
        };
        Ok(Self { atoms, k, form })
    }

    /// The three atoms, the central atom second.
    pub const fn atoms(&self) -> [TopologyAtomIndex; 3] {
        self.atoms
    }

    /// The force constant.
    pub const fn k(&self) -> MolarEnergy {
        MolarEnergy::from_kj_per_mol(self.k)
    }

    /// The functional form.
    pub const fn form(&self) -> CosineAngleForm {
        self.form
    }

    pub(crate) const fn k_value(&self) -> f64 {
        self.k
    }
}

/// One Fourier term of a [`PeriodicTorsion`],
/// `k * (1 + cos(periodicity * phi - phase))`.
///
/// A force field that divides its barriers, as SMIRNOFF divides by `idivf`,
/// applies the divisor to `k` first.
#[derive(Debug, Clone, PartialEq)]
pub struct FourierTerm {
    k: f64,
    periodicity: u32,
    phase: f64,
}

impl FourierTerm {
    /// A term with amplitude `k`, `periodicity` and `phase`.
    ///
    /// # Errors
    ///
    /// [`MmSystemError::InvalidParameter`] for a value that is not finite.
    pub fn new(k: MolarEnergy, periodicity: u32, phase: Angle) -> Result<Self, MmSystemError> {
        Ok(Self {
            k: finite(MmParameter::TorsionK, k.as_kj_per_mol())?,
            periodicity,
            phase: finite(MmParameter::TorsionPhase, phase.as_radians())?,
        })
    }

    /// The amplitude.
    pub const fn k(&self) -> MolarEnergy {
        MolarEnergy::from_kj_per_mol(self.k)
    }

    /// The periodicity.
    pub const fn periodicity(&self) -> u32 {
        self.periodicity
    }

    /// The phase.
    pub const fn phase(&self) -> Angle {
        Angle::from_radians(self.phase)
    }

    pub(crate) const fn values(&self) -> (f64, u32, f64) {
        (self.k, self.periodicity, self.phase)
    }
}

/// A sum of [`FourierTerm`]s in the signed IUPAC dihedral angle `phi` of
/// four atoms, about the bond from the second to the third.
///
/// Proper and improper torsions share this form; an improper torsion lists
/// its atoms in the order its force field defines the dihedral.
#[derive(Debug, Clone, PartialEq)]
pub struct PeriodicTorsion {
    atoms: [TopologyAtomIndex; 4],
    terms: Box<[FourierTerm]>,
}

impl PeriodicTorsion {
    /// A torsion over `atoms` with the Fourier `terms`.
    pub fn new(atoms: [TopologyAtomIndex; 4], terms: Vec<FourierTerm>) -> Self {
        Self {
            atoms,
            terms: terms.into_boxed_slice(),
        }
    }

    /// The four atoms.
    pub const fn atoms(&self) -> [TopologyAtomIndex; 4] {
        self.atoms
    }

    /// The Fourier terms.
    pub fn terms(&self) -> &[FourierTerm] {
        &self.terms
    }
}

/// A UFF-style inversion, `k * (C0 + C1 cos(omega) + C2 cos(2 omega))`,
/// where `omega` is the angle between the bond from the second atom to the
/// fourth and the plane of the first three atoms.
#[derive(Debug, Clone, PartialEq)]
pub struct Inversion {
    atoms: [TopologyAtomIndex; 4],
    k: f64,
    coefficients: [f64; 3],
}

impl Inversion {
    /// An inversion over `atoms`, the central atom second and the
    /// out-of-plane atom fourth, with force constant `k` and `C0`, `C1` and
    /// `C2` in `coefficients`.
    ///
    /// # Errors
    ///
    /// [`MmSystemError::InvalidParameter`] for a value that is not finite.
    pub fn new(
        atoms: [TopologyAtomIndex; 4],
        k: MolarEnergy,
        coefficients: [f64; 3],
    ) -> Result<Self, MmSystemError> {
        let k = finite(MmParameter::InversionK, k.as_kj_per_mol())?;
        for c in coefficients {
            finite(MmParameter::InversionCoefficient, c)?;
        }
        Ok(Self {
            atoms,
            k,
            coefficients,
        })
    }

    /// The four atoms: the central atom second, the out-of-plane atom fourth.
    pub const fn atoms(&self) -> [TopologyAtomIndex; 4] {
        self.atoms
    }

    /// The force constant.
    pub const fn k(&self) -> MolarEnergy {
        MolarEnergy::from_kj_per_mol(self.k)
    }

    /// `C0`, `C1` and `C2`.
    pub const fn coefficients(&self) -> [f64; 3] {
        self.coefficients
    }

    pub(crate) const fn k_value(&self) -> f64 {
        self.k
    }
}

/// A fixed distance between two atoms, for dynamics engines that apply
/// constraints. [`MmPotential`](crate::MmPotential) does not apply it.
#[derive(Debug, Clone, PartialEq)]
pub struct DistanceConstraint {
    atoms: [TopologyAtomIndex; 2],
    distance: f64,
}

impl DistanceConstraint {
    /// Constrains `atoms` to `distance`.
    ///
    /// # Errors
    ///
    /// [`MmSystemError::InvalidParameter`] unless `distance` is finite and
    /// positive.
    pub fn new(atoms: [TopologyAtomIndex; 2], distance: Length) -> Result<Self, MmSystemError> {
        Ok(Self {
            atoms,
            distance: positive(MmParameter::ConstraintDistance, distance.as_nm())?,
        })
    }

    /// The two constrained atoms.
    pub const fn atoms(&self) -> [TopologyAtomIndex; 2] {
        self.atoms
    }

    /// The constrained distance.
    pub const fn distance(&self) -> Length {
        Length::from_nm(self.distance)
    }
}
