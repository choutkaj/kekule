//! Failures to describe a molecular-mechanics system.

use std::fmt;

use kekule::diagnostics::{IndexOutOfRange, LengthMismatch, TopologyMismatch};
use kekule::topology::TopologyAtomIndex;
use kekule::units::UnitError;

/// A parameter of a molecular-mechanics system that must be finite, and for
/// some parameters non-negative or positive.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum MmParameter {
    /// A bond force constant.
    BondK,
    /// A bond equilibrium length.
    BondLength,
    /// An angle force constant.
    AngleK,
    /// An angle equilibrium value.
    Angle,
    /// A torsion barrier height.
    TorsionK,
    /// A torsion phase.
    TorsionPhase,
    /// A torsion `idivf` divisor.
    TorsionIdivf,
    /// A Lennard-Jones sigma, which must not be negative.
    Sigma,
    /// A Lennard-Jones epsilon, which must not be negative.
    Epsilon,
    /// A pair exception's van der Waals scale.
    VdwExceptionScale,
    /// A pair exception's electrostatics scale.
    ElectrostaticsExceptionScale,
    /// An atomic partial charge.
    Charge,
    /// A cosine-expansion angle force constant.
    CosineAngleK,
    /// A coefficient of a cosine-expansion angle.
    CosineAngleCoefficient,
    /// An inversion force constant.
    InversionK,
    /// A coefficient of an inversion.
    InversionCoefficient,
    /// The van der Waals cutoff as a multiple of sigma, which must be
    /// positive.
    VdwCutoffMultiple,
    /// The distance from which on a nonbonded energy is zero, which must be
    /// positive.
    CutoffDistance,
    /// The distance at which a nonbonded energy starts to be switched off,
    /// which must be positive.
    SwitchDistance,
    /// A constant dielectric, which must be positive.
    Dielectric,
    /// A dielectric per distance, which must be positive.
    DielectricPerDistance,
    /// How far a neighbor list reaches beyond the cutoff, which must not be
    /// negative.
    ListSkin,
    /// An atomic mass, which must be positive.
    Mass,
    /// A constrained distance, which must be positive.
    ConstraintDistance,
}

impl fmt::Display for MmParameter {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::BondK => "bond k",
            Self::BondLength => "bond length",
            Self::AngleK => "angle k",
            Self::Angle => "angle",
            Self::TorsionK => "torsion k",
            Self::TorsionPhase => "torsion phase",
            Self::TorsionIdivf => "torsion idivf",
            Self::Sigma => "sigma",
            Self::Epsilon => "epsilon",
            Self::VdwExceptionScale => "vdW exception scale",
            Self::ElectrostaticsExceptionScale => "electrostatics exception scale",
            Self::Charge => "charge",
            Self::CosineAngleK => "cosine angle k",
            Self::CosineAngleCoefficient => "cosine angle coefficient",
            Self::InversionK => "inversion k",
            Self::InversionCoefficient => "inversion coefficient",
            Self::VdwCutoffMultiple => "vdW cutoff multiple",
            Self::CutoffDistance => "cutoff distance",
            Self::SwitchDistance => "switch distance",
            Self::Dielectric => "dielectric",
            Self::DielectricPerDistance => "dielectric per distance",
            Self::ListSkin => "neighbor list skin",
            Self::Mass => "mass",
            Self::ConstraintDistance => "constraint distance",
        })
    }
}

impl MmParameter {
    /// The canonical unit's symbol, or `None` for a dimensionless parameter.
    const fn unit(self) -> Option<&'static str> {
        match self {
            Self::BondK => Some("kJ/(mol nm²)"),
            Self::BondLength
            | Self::Sigma
            | Self::CutoffDistance
            | Self::SwitchDistance
            | Self::ListSkin
            | Self::ConstraintDistance => Some("nm"),
            Self::DielectricPerDistance => Some("1/nm"),
            Self::AngleK => Some("kJ/(mol rad²)"),
            Self::Angle | Self::TorsionPhase => Some("rad"),
            Self::TorsionK | Self::Epsilon | Self::CosineAngleK | Self::InversionK => {
                Some("kJ/mol")
            }
            Self::Charge => Some("e"),
            Self::Mass => Some("Da"),
            Self::TorsionIdivf
            | Self::VdwExceptionScale
            | Self::ElectrostaticsExceptionScale
            | Self::CosineAngleCoefficient
            | Self::InversionCoefficient
            | Self::VdwCutoffMultiple
            | Self::Dielectric => None,
        }
    }

    /// Whether zero is out of range, so that a finite value fails as not
    /// positive rather than as negative.
    const fn positive(self) -> bool {
        matches!(
            self,
            Self::VdwCutoffMultiple
                | Self::CutoffDistance
                | Self::SwitchDistance
                | Self::Dielectric
                | Self::DielectricPerDistance
                | Self::Mass
                | Self::ConstraintDistance
        )
    }
}

/// A molecular-mechanics term or system that cannot be built.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MmSystemError {
    /// A parameter is not in its unit's dimension; see the source.
    Unit(UnitError),
    /// A parameter is not finite, or is negative or not positive where
    /// [`MmParameter`] requires it.
    InvalidParameter {
        /// The parameter at fault.
        parameter: MmParameter,
        /// Its value in the canonical unit.
        value: f64,
    },
    /// A switched cutoff does not start before it ends.
    SwitchBeyondCutoff {
        /// The distance at which the switch starts, in nm.
        start: f64,
        /// The distance from which on the energy is zero, in nm.
        end: f64,
    },
    /// The fixed atoms given to
    /// [`MmPotential::with_fixed_atoms`](crate::MmPotential::with_fixed_atoms)
    /// ([`TopologyMismatch::Selection`]) do not share the system's topology
    /// layout.
    TopologyMismatch(TopologyMismatch),
    /// A periodic cosine angle's periodicity is not 1, 2, 3 or 4.
    InvalidAnglePeriodicity(u8),
    /// A term or pair names an atom index that the topology does not have.
    InvalidAtom(IndexOutOfRange),
    /// A term names one atom more than once.
    RepeatedAtom(TopologyAtomIndex),
    /// A per-atom array, of [`Countable::VdwParameter`]s,
    /// [`Countable::PartialCharge`]s or [`Countable::Mass`]es, does not have
    /// one entry per topology atom.
    ///
    /// [`Countable::VdwParameter`]: kekule::diagnostics::Countable::VdwParameter
    /// [`Countable::PartialCharge`]: kekule::diagnostics::Countable::PartialCharge
    /// [`Countable::Mass`]: kekule::diagnostics::Countable::Mass
    ParameterCountMismatch(LengthMismatch),
    /// An exclusion or scaled pair names the same atom twice.
    SelfPair(TopologyAtomIndex),
    /// An atom pair appears more than once among the exclusions and scaled
    /// pairs.
    DuplicatePair([TopologyAtomIndex; 2]),
    /// Charges were replaced, with [`MmSystem::with_charges`], on a system
    /// that has no electrostatics. Replacing charges keeps a system's terms;
    /// add electrostatics to a system built without
    /// [`MmSystemBuilder::with_charges`] with
    /// [`MmSystem::with_electrostatics`] instead.
    ///
    /// [`MmSystem::with_charges`]: crate::MmSystem::with_charges
    /// [`MmSystem::with_electrostatics`]: crate::MmSystem::with_electrostatics
    /// [`MmSystemBuilder::with_charges`]: crate::MmSystemBuilder::with_charges
    NoElectrostatics,
    /// Electrostatics were added, with [`MmSystem::with_electrostatics`], to
    /// a system that already has charges. Replace them with
    /// [`MmSystem::with_charges`], which keeps the system's pair scales.
    ///
    /// [`MmSystem::with_charges`]: crate::MmSystem::with_charges
    /// [`MmSystem::with_electrostatics`]: crate::MmSystem::with_electrostatics
    ElectrostaticsPresent,
}

impl fmt::Display for MmSystemError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unit(_) => f.write_str("Cannot convert a parameter to its canonical unit."),
            Self::InvalidParameter { parameter, value } => {
                let article = if parameter.to_string().starts_with(['a', 'e', 'i', 'o', 'u']) {
                    "An"
                } else {
                    "A"
                };
                let problem = if !value.is_finite() {
                    "not finite"
                } else if parameter.positive() {
                    "not positive"
                } else {
                    "negative"
                };
                match parameter.unit() {
                    Some(unit) => {
                        write!(f, "{article} {parameter} of {value} {unit} is {problem}.")
                    }
                    None => write!(f, "{article} {parameter} of {value} is {problem}."),
                }
            }
            Self::SwitchBeyondCutoff { start, end } => write!(
                f,
                "The switch at {start} nm does not start before the cutoff at {end} nm."
            ),
            Self::TopologyMismatch(mismatch) => mismatch.fmt(f),
            Self::InvalidAnglePeriodicity(n) => {
                write!(f, "An angle periodicity of {n} is not 1, 2, 3 or 4.")
            }
            Self::InvalidAtom(error) => error.fmt(f),
            Self::RepeatedAtom(atom) => write!(f, "A term names {atom} more than once."),
            Self::ParameterCountMismatch(mismatch) => mismatch.fmt(f),
            Self::SelfPair(atom) => write!(f, "A nonbonded pair names {atom} twice."),
            Self::DuplicatePair([a, b]) => {
                write!(
                    f,
                    "The nonbonded pair of {a} and {b} is listed more than once."
                )
            }
            Self::NoElectrostatics => {
                f.write_str("Cannot replace the charges. The system has no electrostatics.")
            }
            Self::ElectrostaticsPresent => {
                f.write_str("Cannot add electrostatics. The system already has charges.")
            }
        }
    }
}

impl std::error::Error for MmSystemError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Unit(error) => Some(error),
            _ => None,
        }
    }
}

impl From<UnitError> for MmSystemError {
    fn from(error: UnitError) -> Self {
        Self::Unit(error)
    }
}

/// `value` unless it is not finite.
pub(crate) fn finite(parameter: MmParameter, value: f64) -> Result<f64, MmSystemError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(MmSystemError::InvalidParameter { parameter, value })
    }
}

/// `value` unless it is not finite or is negative.
pub(crate) fn non_negative(parameter: MmParameter, value: f64) -> Result<f64, MmSystemError> {
    if finite(parameter, value)? < 0.0 {
        return Err(MmSystemError::InvalidParameter { parameter, value });
    }
    Ok(value)
}

/// `value` unless it is not finite or is not positive.
pub(crate) fn positive(parameter: MmParameter, value: f64) -> Result<f64, MmSystemError> {
    if finite(parameter, value)? > 0.0 {
        Ok(value)
    } else {
        Err(MmSystemError::InvalidParameter { parameter, value })
    }
}
