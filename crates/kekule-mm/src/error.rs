//! The shape the crate's error types share, the failures to describe a
//! molecular-mechanics system, and the failures of the force fields that
//! lower to one.

use std::error::Error;
use std::fmt;
use std::path::Path;
use std::sync::Arc;

use kekule::diagnostics::{IndexOutOfRange, LengthMismatch, LimitExceeded, TopologyMismatch};
use kekule::topology::AtomIndex;

use crate::uff::UnsupportedBond;

/// The contents of an error, behind one pointer so every error stays small.
#[derive(Debug, Clone)]
pub(crate) struct ErrorData<K> {
    pub(crate) kind: K,
    pub(crate) message: String,
    pub(crate) source: Option<Arc<dyn Error + Send + Sync>>,
}

/// Declares an error type `$name` with kind `$kind`: `kind()`, `Display` as
/// the message, `source()` as the stored cause, and equality of kind and
/// message.
macro_rules! error_type {
    ($(#[$meta:meta])* $name:ident, $kind:ty) => {
        $(#[$meta])*
        #[derive(Debug, Clone)]
        pub struct $name(Box<$crate::error::ErrorData<$kind>>);

        #[allow(dead_code)]
        impl $name {
            /// An error of `kind` whose `Display` text is `message`.
            pub(crate) fn new(kind: $kind, message: impl Into<String>) -> Self {
                Self(Box::new($crate::error::ErrorData {
                    kind,
                    message: message.into(),
                    source: None,
                }))
            }

            /// Keeps `source` as the cause that `source()` returns.
            #[must_use]
            pub(crate) fn with_source(
                mut self,
                source: impl std::error::Error + Send + Sync + 'static,
            ) -> Self {
                self.0.source = Some(std::sync::Arc::new(source));
                self
            }

            /// What failed, for a caller to act on.
            pub fn kind(&self) -> &$kind {
                &self.0.kind
            }
        }

        impl std::fmt::Display for $name {
            fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                formatter.write_str(&self.0.message)
            }
        }

        impl std::error::Error for $name {
            fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
                self.0
                    .source
                    .as_deref()
                    .map(|source| source as &(dyn std::error::Error + 'static))
            }
        }

        /// Errors are equal when their kinds and messages are; causes are not
        /// compared.
        impl PartialEq for $name {
            fn eq(&self, other: &Self) -> bool {
                self.0.kind == other.0.kind && self.0.message == other.0.message
            }
        }
    };
}

/// A parameter of a molecular-mechanics system that must be finite, and for
/// some parameters non-negative or positive.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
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
    /// The fixed unit's symbol, or `None` for a dimensionless parameter.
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

error_type!(
    /// A molecular-mechanics term or system that cannot be built.
    /// [`kind`](MmSystemError::kind) classifies what a caller can act on, and
    /// the `Display` text is the message.
    MmSystemError,
    MmSystemErrorKind
);

/// What makes a molecular-mechanics term or system invalid.
#[derive(Debug, Clone, PartialEq)]
pub enum MmSystemErrorKind {
    /// A parameter is not finite, or is negative or not positive where
    /// [`MmParameter`] requires it.
    InvalidParameter {
        /// The parameter at fault.
        parameter: MmParameter,
        /// Its value in the parameter's fixed unit.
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
    IndexOutOfRange(IndexOutOfRange),
    /// A term names one atom more than once.
    RepeatedAtom(AtomIndex),
    /// A per-atom array, of [`Countable::VdwParameter`]s,
    /// [`Countable::PartialCharge`]s or [`Countable::Mass`]es, does not have
    /// one entry per topology atom.
    ///
    /// [`Countable::VdwParameter`]: kekule::diagnostics::Countable::VdwParameter
    /// [`Countable::PartialCharge`]: kekule::diagnostics::Countable::PartialCharge
    /// [`Countable::Mass`]: kekule::diagnostics::Countable::Mass
    LengthMismatch(LengthMismatch),
    /// An exclusion or scaled pair names the same atom twice.
    SelfPair(AtomIndex),
    /// An atom pair appears more than once among the exclusions and scaled
    /// pairs.
    DuplicatePair([AtomIndex; 2]),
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

impl MmSystemError {
    /// The error of `kind`, with the message that states it.
    pub(crate) fn of(kind: MmSystemErrorKind) -> Self {
        let message = match &kind {
            MmSystemErrorKind::InvalidParameter { parameter, value } => {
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
                    Some(unit) => format!("{article} {parameter} of {value} {unit} is {problem}."),
                    None => format!("{article} {parameter} of {value} is {problem}."),
                }
            }
            MmSystemErrorKind::SwitchBeyondCutoff { start, end } => {
                format!("The switch at {start} nm does not start before the cutoff at {end} nm.")
            }
            MmSystemErrorKind::TopologyMismatch(mismatch) => mismatch.to_string(),
            MmSystemErrorKind::InvalidAnglePeriodicity(n) => {
                format!("An angle periodicity of {n} is not 1, 2, 3 or 4.")
            }
            MmSystemErrorKind::IndexOutOfRange(error) => error.to_string(),
            MmSystemErrorKind::RepeatedAtom(atom) => format!("A term names {atom} more than once."),
            MmSystemErrorKind::LengthMismatch(mismatch) => mismatch.to_string(),
            MmSystemErrorKind::SelfPair(atom) => format!("A nonbonded pair names {atom} twice."),
            MmSystemErrorKind::DuplicatePair([a, b]) => {
                format!("The nonbonded pair of {a} and {b} is listed more than once.")
            }
            MmSystemErrorKind::NoElectrostatics => {
                "Cannot replace the charges. The system has no electrostatics.".to_owned()
            }
            MmSystemErrorKind::ElectrostaticsPresent => {
                "Cannot add electrostatics. The system already has charges.".to_owned()
            }
        };
        Self::new(kind, message)
    }

    /// An [`InvalidParameter`](MmSystemErrorKind::InvalidParameter) error.
    fn invalid(parameter: MmParameter, value: f64) -> Self {
        Self::of(MmSystemErrorKind::InvalidParameter { parameter, value })
    }
}

/// A force-field parameterization, loading, composition, or lowering failure,
/// of OpenFF ([`crate::openff`]) or UFF ([`crate::uff`]).
///
/// [`Self::kind`] classifies the failure. The display text is one or two
/// sentences: the file or molecule that failed, such as `Cannot
/// parameterize molecule 2.`, then the specific failure, such as `Atoms 3 and
/// 5 have no vdW parameter.` Failures inside one molecule of a system name it
/// through [`Self::molecule`], failures caused by particular atoms name all of
/// them through [`Self::atoms`], and file failures name the file through
/// [`Self::path`]. A failure caused by a lower-level error, such as a Kekule
/// perception or I/O error, returns it from
/// [`source`](std::error::Error::source) and does not repeat its message.
///
/// A failure of an OpenFF charge model is a
/// [`ForceFieldErrorKind::Charges`] failure whose source is the model's
/// [`ChemistryError`](kekule::diagnostics::ChemistryError).
#[derive(Debug, Clone)]
pub struct ForceFieldError(Box<ForceFieldData>);

#[derive(Debug, Clone)]
struct ForceFieldData {
    error: ErrorData<ForceFieldErrorKind>,
    path: Option<Box<Path>>,
    molecule: Option<usize>,
    atoms: Box<[AtomIndex]>,
}

/// The category of a force-field failure, for programmatic handling.
///
/// Every category is a deliberate, explicit failure: the crate never
/// substitutes a fallback model, truncates a search, or publishes a partial
/// result.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ForceFieldErrorKind {
    /// Reading an input file failed; see [`ForceFieldError::path`].
    Io,
    /// OFFXML is malformed or outside the supported SMIRNOFF subset.
    ForceField,
    /// Two force fields cannot be composed with [`crate::openff::ForceField::append`].
    Composition,
    /// The charge model's NAGL charges are not those of the model the force
    /// field declares.
    ModelMismatch,
    /// The molecule is outside the supported chemical domain: it has implicit
    /// hydrogens or radicals.
    UnsupportedMolecule,
    /// The force field's rules leave an atom or interaction without
    /// parameters, or UFF has no atom type for an element.
    Unparameterized,
    /// A UFF bond cannot be parameterized, for this reason.
    UnsupportedBond(UnsupportedBond),
    /// Charges cannot be assigned: library charges are incomplete or do not
    /// conserve the formal charge, supplied charges are for another
    /// topology, or the charge model fails; see
    /// [`std::error::Error::source`].
    Charges,
    /// A bounded combinatorial search exceeded this limit.
    Limit(LimitExceeded),
    /// A parameterization cannot be lowered to a molecular-mechanics system
    /// by [`crate::openff::ParameterizedTopology::to_mm_system`]: a
    /// nonperiodic method has no molecular-mechanics form, a torsion divisor
    /// is zero, or a parameter is invalid.
    Conversion,
    /// An underlying Kekule preparation, perception, matching, or editing
    /// operation failed; see [`std::error::Error::source`].
    Chemistry,
}

impl ForceFieldError {
    /// An error of `kind` whose `Display` text is `message`, until a path or
    /// molecule adds its context.
    pub(crate) fn new(kind: ForceFieldErrorKind, message: impl fmt::Display) -> Self {
        Self(Box::new(ForceFieldData {
            error: ErrorData {
                kind,
                message: message.to_string(),
                source: None,
            },
            path: None,
            molecule: None,
            atoms: Box::default(),
        }))
    }

    /// Wraps an underlying error, keeping it as the source; the message says
    /// what failed at this level, and the source says why.
    pub(crate) fn caused(
        kind: ForceFieldErrorKind,
        message: impl fmt::Display,
        source: impl Error + Send + Sync + 'static,
    ) -> Self {
        Self::new(kind, message).with_source(source)
    }

    /// Keeps `source` as the cause that `source()` returns.
    #[must_use]
    pub(crate) fn with_source(mut self, source: impl Error + Send + Sync + 'static) -> Self {
        self.0.error.source = Some(Arc::new(source));
        self
    }

    /// A failed Kekule operation; the message says what failed.
    pub(crate) fn chemistry(
        message: impl fmt::Display,
        source: impl Error + Send + Sync + 'static,
    ) -> Self {
        Self::caused(ForceFieldErrorKind::Chemistry, message, source)
    }

    /// A file that cannot be read; the path names it and the source says why.
    pub(crate) fn io(path: &Path, source: std::io::Error) -> Self {
        Self::new(ForceFieldErrorKind::Io, "")
            .with_source(source)
            .at_path(path)
    }

    /// Adds the file this failure concerns, keeping a more specific path. The
    /// first file or molecule added leads the message.
    pub(crate) fn at_path(mut self, path: &Path) -> Self {
        if self.0.path.is_none() && self.0.molecule.is_none() {
            let shown = path.display();
            self.lead(match self.0.error.kind {
                ForceFieldErrorKind::Io => format!("Cannot read \"{shown}\"."),
                ForceFieldErrorKind::ForceField => {
                    format!("Cannot load the force field \"{shown}\".")
                }
                _ => format!("Cannot load \"{shown}\"."),
            });
        }
        self.0.path.get_or_insert_with(|| path.into());
        self
    }

    /// Adds the molecule this failure concerns, by its position in its
    /// topology. The first file or molecule added leads the message.
    pub(crate) fn in_molecule(mut self, molecule: usize) -> Self {
        if self.0.path.is_none() && self.0.molecule.is_none() {
            self.lead(format!("Cannot parameterize molecule {molecule}."));
        }
        self.0.molecule.get_or_insert(molecule);
        self
    }

    /// Names the molecule of a failure whose message already names it.
    pub(crate) fn of_molecule(mut self, molecule: usize) -> Self {
        self.0.molecule.get_or_insert(molecule);
        self
    }

    /// Adds the atoms this failure concerns, sorted and without repeats.
    pub(crate) fn with_atoms(mut self, atoms: impl IntoIterator<Item = AtomIndex>) -> Self {
        let mut all = std::mem::take(&mut self.0.atoms).into_vec();
        all.extend(atoms);
        all.sort_unstable();
        all.dedup();
        self.0.atoms = all.into_boxed_slice();
        self
    }

    /// Puts `lead` before the message, as its first sentence.
    fn lead(&mut self, lead: String) {
        let message = &mut self.0.error.message;
        *message = if message.is_empty() {
            lead
        } else {
            format!("{lead} {message}")
        };
    }

    /// The failure category.
    pub fn kind(&self) -> &ForceFieldErrorKind {
        &self.0.error.kind
    }

    /// The file being read, for loading failures.
    pub fn path(&self) -> Option<&Path> {
        self.0.path.as_deref()
    }

    /// The molecule being parameterized, by its position in
    /// [`Topology::molecules`](kekule::topology::Topology::molecules), for
    /// failures inside one molecule of a system. Equal molecules are
    /// parameterized once, so a failure names the first of them
    /// ([`Topology::unique_molecules`](kekule::topology::Topology::unique_molecules)).
    pub fn molecule(&self) -> Option<usize> {
        self.0.molecule
    }

    /// Every atom the failure concerns, in ascending order: for example every
    /// atom of the interactions a force field leaves unassigned, the atoms
    /// with implicit hydrogens, or the atoms of an unsupported bond. Empty for
    /// failures that concern no particular atom, such as file, force-field,
    /// charge or composition failures.
    ///
    /// The indices are those of the topology holding the molecule that
    /// failed: the parameterized topology, or that of the molecule passed to
    /// [`crate::openff::ForceField::label_molecule`].
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.0.atoms
    }
}

impl fmt::Display for ForceFieldError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0.error.message)
    }
}

impl Error for ForceFieldError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        self.0
            .error
            .source
            .as_deref()
            .map(|source| source as &(dyn Error + 'static))
    }
}

/// Errors are equal when their kinds and messages are; causes and context
/// are not compared.
impl PartialEq for ForceFieldError {
    fn eq(&self, other: &Self) -> bool {
        self.0.error.kind == other.0.error.kind && self.0.error.message == other.0.error.message
    }
}

/// `value` unless it is not finite.
pub(crate) fn finite(parameter: MmParameter, value: f64) -> Result<f64, MmSystemError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(MmSystemError::invalid(parameter, value))
    }
}

/// `value` unless it is not finite or is negative.
pub(crate) fn non_negative(parameter: MmParameter, value: f64) -> Result<f64, MmSystemError> {
    if finite(parameter, value)? < 0.0 {
        return Err(MmSystemError::invalid(parameter, value));
    }
    Ok(value)
}

/// `value` unless it is not finite or is not positive.
pub(crate) fn positive(parameter: MmParameter, value: f64) -> Result<f64, MmSystemError> {
    if finite(parameter, value)? > 0.0 {
        Ok(value)
    } else {
        Err(MmSystemError::invalid(parameter, value))
    }
}
