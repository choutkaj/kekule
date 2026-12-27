//! Failures to assign partial charges.

use std::fmt;
use std::sync::Arc;

use super::model::ErrorSource;
use super::ChargeModelName;
use crate::diagnostics::LengthMismatch;
use crate::molecule::AtomId;
use crate::perception::{PerceptionError, PreparationError};
use crate::topology::{MoleculeDefinitionId, MoleculeInstanceId, TopologyAtomIndex};
use crate::units::{Quantity, UnitError};

/// Why partial charges cannot be assigned or built.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum ChargeError {
    /// The model reads coordinates, and the charges were assigned to a
    /// topology alone. Assign them with
    /// [`assign_for_structure`](super::assign_for_structure).
    GeometryRequired(ChargeModelName),
    /// There is not one charge per topology atom, or not one
    /// [`ChargeOrigin`](super::ChargeOrigin) per molecule instance.
    Count(LengthMismatch),
    /// The charges are not in a unit of charge.
    Unit(UnitError),
    /// The charge of an atom is not finite.
    NonFinite(TopologyAtomIndex),
    /// The charges of a molecule instance do not sum to its formal charge
    /// within [`CHARGE_SUM_TOLERANCE`](super::CHARGE_SUM_TOLERANCE). Kekule
    /// never rescales charges; a model that conserves charge corrects its own
    /// sums.
    Sum {
        /// The instance.
        instance: MoleculeInstanceId,
        /// The sum of its charges.
        sum: Quantity<f64>,
        /// Its formal charge, in elementary charges.
        formal: i64,
    },
    /// The model failed; see the source.
    Model {
        /// The molecule definition the model failed on, when it charges each
        /// definition on its own.
        definition: Option<MoleculeDefinitionId>,
        /// The model's failure.
        source: Arc<ErrorSource>,
    },
}

impl ChargeError {
    /// A model's failure that names no molecule definition, keeping `error`
    /// as the source.
    ///
    /// ```
    /// use kekule::charges::ChargeError;
    ///
    /// let error = ChargeError::model(std::io::Error::other("The solver diverged."));
    /// assert_eq!(error.to_string(), "Cannot assign the charges.");
    /// assert!(matches!(error, ChargeError::Model { definition: None, .. }));
    /// ```
    pub fn model(error: impl std::error::Error + Send + Sync + 'static) -> Self {
        Self::Model {
            definition: None,
            source: Arc::new(error),
        }
    }
}

impl fmt::Display for ChargeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::GeometryRequired(model) => {
                write!(f, "The charge model {model} needs coordinates.")
            }
            Self::Count(mismatch) => mismatch.fmt(f),
            Self::Unit(error) => error.fmt(f),
            Self::NonFinite(atom) => write!(f, "The charge of {atom} is not finite."),
            Self::Sum {
                instance,
                sum,
                formal,
            } => write!(
                f,
                "The charges of {instance} sum to {:.6} e, not to its formal charge {formal} e.",
                sum.value()
            ),
            Self::Model {
                definition: Some(definition),
                ..
            } => write!(f, "Cannot assign charges to {definition}."),
            Self::Model {
                definition: None, ..
            } => f.write_str("Cannot assign the charges."),
        }
    }
}

impl std::error::Error for ChargeError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Unit(error) => error.source(),
            Self::Model { source, .. } => Some(&**source),
            Self::GeometryRequired(_) | Self::Count(_) | Self::NonFinite(_) | Self::Sum { .. } => {
                None
            }
        }
    }
}

impl From<UnitError> for ChargeError {
    fn from(error: UnitError) -> Self {
        Self::Unit(error)
    }
}

/// Why a built-in charge model cannot charge a molecule.
///
/// It is the source of [`ChargeError::Model`] when the
/// [`Gasteiger`](super::Gasteiger) or [`EeqGraph`](super::EeqGraph) model
/// fails, and [`gasteiger_charges`](super::gasteiger_charges) returns it.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ChargeModelError {
    /// Atoms have no row in the model's parameter table. Gasteiger rows are
    /// per element and hybridization, so the five-coordinate phosphorus of
    /// phosphorus pentafluoride or any metal has none; EEQ-graph rows cover
    /// hydrogen to lawrencium.
    Unparameterized {
        /// The model.
        model: ChargeModelName,
        /// The atoms, in ID order.
        atoms: Box<[AtomId]>,
    },
    /// Atoms have implicit hydrogens. The [`Gasteiger`](super::Gasteiger)
    /// model charges every hydrogen as an atom of the topology; add them
    /// with [`Molecule::add_hydrogens`](crate::molecule::Molecule::add_hydrogens),
    /// or compute the charges of implicit hydrogens with
    /// [`gasteiger_charges`](super::gasteiger_charges).
    ImplicitHydrogens {
        /// The atoms, in ID order.
        atoms: Box<[AtomId]>,
    },
    /// Perception failed: [`gasteiger_charges`](super::gasteiger_charges)
    /// cannot assign hybridization, as when the molecule's conjugation or
    /// implicit hydrogen counts are not perceived, or the
    /// [`Gasteiger`](super::Gasteiger) model cannot perceive its private copy
    /// of a molecule. The error's step says which. It displays its cause and
    /// returns the cause's source.
    Perception(Box<PerceptionError>),
    /// The molecule cannot be prepared, as when atoms have implicit
    /// hydrogens: the [`EeqGraph`](super::EeqGraph) model charges every
    /// hydrogen as an atom of the topology. The error displays its cause and
    /// returns the cause's source.
    Preparation(Box<PreparationError>),
    /// The molecule's energy has no minimum. Only a crowded graph can fail
    /// so, such as that of a large metal oxide cluster, whose shortest paths
    /// are unlike distances in space.
    NoMinimum,
}

impl fmt::Display for ChargeModelError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unparameterized { model, atoms } => {
                let verb = if atoms.len() == 1 { "has" } else { "have" };
                write!(
                    f,
                    "{} {verb} no parameters in the charge model {model}.",
                    AtomList(atoms)
                )
            }
            Self::ImplicitHydrogens { atoms } => write_implicit_hydrogens(f, atoms),
            Self::Perception(error) => error.fmt(f),
            Self::Preparation(error) => error.fmt(f),
            Self::NoMinimum => f.write_str("The molecule has no equilibrium charges."),
        }
    }
}

impl std::error::Error for ChargeModelError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Perception(error) => error.source(),
            Self::Preparation(error) => error.source(),
            Self::Unparameterized { .. } | Self::ImplicitHydrogens { .. } | Self::NoMinimum => None,
        }
    }
}

impl From<PerceptionError> for ChargeModelError {
    fn from(error: PerceptionError) -> Self {
        Self::Perception(Box::new(error))
    }
}

impl From<PreparationError> for ChargeModelError {
    fn from(error: PreparationError) -> Self {
        Self::Preparation(Box::new(error))
    }
}

fn write_implicit_hydrogens(f: &mut fmt::Formatter<'_>, atoms: &[AtomId]) -> fmt::Result {
    let verb = if atoms.len() == 1 { "has" } else { "have" };
    write!(
        f,
        "{} {verb} implicit hydrogens. Add them as explicit atoms.",
        AtomList(atoms)
    )
}

/// `Atom 3`, or `Atoms 3, 5 and 7`, starting a sentence.
struct AtomList<'a>(&'a [AtomId]);

impl fmt::Display for AtomList<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let ids: Vec<String> = self.0.iter().map(|atom| atom.index().to_string()).collect();
        match ids.as_slice() {
            [] => f.write_str("No atoms"),
            [one] => write!(f, "Atom {one}"),
            [rest @ .., last] => write!(f, "Atoms {} and {last}", rest.join(", ")),
        }
    }
}
