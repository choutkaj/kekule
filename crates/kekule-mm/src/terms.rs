//! Bonded terms and constraints of a molecular-mechanics system.

use kekule::topology::TopologyAtomIndex;
use kekule::units::{
    Quantity, Unit, CANONICAL_ANGLE_UNIT, CANONICAL_ENERGY_UNIT, CANONICAL_FORCE_CONSTANT_UNIT,
    CANONICAL_LENGTH_UNIT,
};

use crate::error::{finite, positive, MmParameter, MmSystemError};

/// The unit of a harmonic angle's force constant, kJ/(mol rad²).
fn angle_force_constant_unit() -> Result<Unit, MmSystemError> {
    Ok(CANONICAL_ENERGY_UNIT.try_div(CANONICAL_ANGLE_UNIT.try_powi(2)?)?)
}

/// A harmonic bond stretch, `k / 2 * (r - length)^2`.
#[derive(Debug, Clone, PartialEq)]
pub struct HarmonicBond {
    atoms: [TopologyAtomIndex; 2],
    k: f64,
    length: f64,
}

impl HarmonicBond {
    /// A bond between `atoms` with force constant `k` and rest `length`.
    ///
    /// # Errors
    ///
    /// [`MmSystemError::Unit`] unless `k` is a force constant and `length` a
    /// length, and [`MmSystemError::InvalidParameter`] for a value that is
    /// not finite.
    pub fn new(
        atoms: [TopologyAtomIndex; 2],
        k: Quantity<f64>,
        length: Quantity<f64>,
    ) -> Result<Self, MmSystemError> {
        Ok(Self {
            atoms,
            k: finite(
                MmParameter::BondK,
                k.value_in(CANONICAL_FORCE_CONSTANT_UNIT)?,
            )?,
            length: finite(
                MmParameter::BondLength,
                length.value_in(CANONICAL_LENGTH_UNIT)?,
            )?,
        })
    }

    /// The two bonded atoms.
    pub const fn atoms(&self) -> [TopologyAtomIndex; 2] {
        self.atoms
    }

    /// The force constant in kJ/(mol nm²).
    pub fn k(&self) -> Quantity<f64> {
        Quantity::new(self.k, CANONICAL_FORCE_CONSTANT_UNIT)
    }

    /// The rest length in nm.
    pub fn length(&self) -> Quantity<f64> {
        Quantity::new(self.length, CANONICAL_LENGTH_UNIT)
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
    /// `k` and rest `angle`.
    ///
    /// # Errors
    ///
    /// [`MmSystemError::Unit`] unless `k` is an energy per square angle and
    /// `angle` an angle, and [`MmSystemError::InvalidParameter`] for a value
    /// that is not finite.
    pub fn new(
        atoms: [TopologyAtomIndex; 3],
        k: Quantity<f64>,
        angle: Quantity<f64>,
    ) -> Result<Self, MmSystemError> {
        Ok(Self {
            atoms,
            k: finite(
                MmParameter::AngleK,
                k.value_in(angle_force_constant_unit()?)?,
            )?,
            angle: finite(MmParameter::Angle, angle.value_in(CANONICAL_ANGLE_UNIT)?)?,
        })
    }

    /// The three atoms, the central atom second.
    pub const fn atoms(&self) -> [TopologyAtomIndex; 3] {
        self.atoms
    }

    /// The force constant in kJ/(mol rad²).
    pub fn k(&self) -> Quantity<f64> {
        Quantity::new(
            self.k,
            angle_force_constant_unit().expect("canonical units compose"),
        )
    }

    /// The rest angle in rad.
    pub fn angle(&self) -> Quantity<f64> {
        Quantity::new(self.angle, CANONICAL_ANGLE_UNIT)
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
        theta0: Quantity<f64>,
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
    /// - [`MmSystemError::Unit`] unless `k` is an energy and a periodic
    ///   form's `theta0` an angle.
    /// - [`MmSystemError::InvalidParameter`] for a value that is not finite.
    /// - [`MmSystemError::InvalidAnglePeriodicity`] unless a periodic form's
    ///   `n` is 1, 2, 3 or 4.
    pub fn new(
        atoms: [TopologyAtomIndex; 3],
        k: Quantity<f64>,
        form: CosineAngleForm,
    ) -> Result<Self, MmSystemError> {
        let k = finite(
            MmParameter::CosineAngleK,
            k.value_in(CANONICAL_ENERGY_UNIT)?,
        )?;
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
                let theta0 = finite(MmParameter::Angle, theta0.value_in(CANONICAL_ANGLE_UNIT)?)?;
                CosineAngleForm::Periodic {
                    n,
                    theta0: Quantity::new(theta0, CANONICAL_ANGLE_UNIT),
                }
            }
        };
        Ok(Self { atoms, k, form })
    }

    /// The three atoms, the central atom second.
    pub const fn atoms(&self) -> [TopologyAtomIndex; 3] {
        self.atoms
    }

    /// The force constant in kJ/mol.
    pub fn k(&self) -> Quantity<f64> {
        Quantity::new(self.k, CANONICAL_ENERGY_UNIT)
    }

    /// The functional form; a periodic form's `theta0` is in rad.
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
    /// [`MmSystemError::Unit`] unless `k` is an energy and `phase` an angle,
    /// and [`MmSystemError::InvalidParameter`] for a value that is not
    /// finite.
    pub fn new(
        k: Quantity<f64>,
        periodicity: u32,
        phase: Quantity<f64>,
    ) -> Result<Self, MmSystemError> {
        Ok(Self {
            k: finite(MmParameter::TorsionK, k.value_in(CANONICAL_ENERGY_UNIT)?)?,
            periodicity,
            phase: finite(
                MmParameter::TorsionPhase,
                phase.value_in(CANONICAL_ANGLE_UNIT)?,
            )?,
        })
    }

    /// The amplitude in kJ/mol.
    pub fn k(&self) -> Quantity<f64> {
        Quantity::new(self.k, CANONICAL_ENERGY_UNIT)
    }

    /// The periodicity.
    pub const fn periodicity(&self) -> u32 {
        self.periodicity
    }

    /// The phase in rad.
    pub fn phase(&self) -> Quantity<f64> {
        Quantity::new(self.phase, CANONICAL_ANGLE_UNIT)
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
    /// [`MmSystemError::Unit`] unless `k` is an energy, and
    /// [`MmSystemError::InvalidParameter`] for a value that is not finite.
    pub fn new(
        atoms: [TopologyAtomIndex; 4],
        k: Quantity<f64>,
        coefficients: [f64; 3],
    ) -> Result<Self, MmSystemError> {
        let k = finite(MmParameter::InversionK, k.value_in(CANONICAL_ENERGY_UNIT)?)?;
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

    /// The force constant in kJ/mol.
    pub fn k(&self) -> Quantity<f64> {
        Quantity::new(self.k, CANONICAL_ENERGY_UNIT)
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
    /// [`MmSystemError::Unit`] unless `distance` is a length, and
    /// [`MmSystemError::InvalidParameter`] unless it is finite and positive.
    pub fn new(
        atoms: [TopologyAtomIndex; 2],
        distance: Quantity<f64>,
    ) -> Result<Self, MmSystemError> {
        Ok(Self {
            atoms,
            distance: positive(
                MmParameter::ConstraintDistance,
                distance.value_in(CANONICAL_LENGTH_UNIT)?,
            )?,
        })
    }

    /// The two constrained atoms.
    pub const fn atoms(&self) -> [TopologyAtomIndex; 2] {
        self.atoms
    }

    /// The constrained distance in nm.
    pub fn distance(&self) -> Quantity<f64> {
        Quantity::new(self.distance, CANONICAL_LENGTH_UNIT)
    }
}
