//! Failures to assign partial charges.

use std::fmt;
use std::sync::Arc;

use super::model::ErrorSource;
use super::ChargeModelName;
use crate::diagnostics::LengthMismatch;
use crate::molecule::AtomId;
use crate::perception::hybridization::HybridizationError;
use crate::perception::PerceptionError;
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

/// The longest part of a rejected name, in characters, that a
/// [`ChargeModelNameError`] message quotes.
const QUOTED_CHARS: usize = 64;

/// Text that is not a valid [`ChargeModelName`]: two or more `.`-separated
/// segments of the form `[a-z][a-z0-9_]*`, at most 128 bytes long.
///
/// The message quotes at most the first 64 characters of the text.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChargeModelNameError {
    text: String,
}

impl ChargeModelNameError {
    pub(crate) const fn new(text: String) -> Self {
        Self { text }
    }

    /// The rejected text, whole.
    pub fn text(&self) -> &str {
        &self.text
    }
}

impl fmt::Display for ChargeModelNameError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.text.char_indices().nth(QUOTED_CHARS) {
            Some((end, _)) => write!(
                f,
                "\"{}…\" is not a valid charge model name.",
                &self.text[..end]
            ),
            None => write!(f, "\"{}\" is not a valid charge model name.", self.text),
        }
    }
}

impl std::error::Error for ChargeModelNameError {}

/// Why Gasteiger charges cannot be computed.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum GasteigerError {
    /// Hybridization cannot be assigned, as when the molecule's conjugation
    /// or implicit hydrogen counts are not perceived.
    /// [`Molecule::perceive`](crate::molecule::Molecule::perceive) perceives
    /// them.
    Hybridization(HybridizationError),
    /// Atoms with bonds or implicit hydrogens have no row in the Gasteiger
    /// parameter table for their element and hybridization, such as the
    /// five-coordinate phosphorus of phosphorus pentafluoride or any metal.
    Unparameterized {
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
    /// The [`Gasteiger`](super::Gasteiger) model cannot perceive its private
    /// copy of a molecule; see the source.
    Perception(Box<PerceptionError>),
}

impl fmt::Display for GasteigerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Hybridization(error) => error.fmt(f),
            Self::Unparameterized { atoms } => {
                let verb = if atoms.len() == 1 { "has" } else { "have" };
                write!(f, "{} {verb} no Gasteiger parameters.", AtomList(atoms))
            }
            Self::ImplicitHydrogens { atoms } => write_implicit_hydrogens(f, atoms),
            Self::Perception(_) => f.write_str("Cannot perceive the molecule."),
        }
    }
}

impl std::error::Error for GasteigerError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Hybridization(error) => error.source(),
            Self::Perception(error) => Some(&**error),
            Self::Unparameterized { .. } | Self::ImplicitHydrogens { .. } => None,
        }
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

/// Why QEq charges cannot be computed.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum QeqError {
    /// The QEq parameter table, hydrogen to lawrencium, lacks the atoms'
    /// elements.
    Unparameterized {
        /// The atoms, in ID order.
        atoms: Box<[AtomId]>,
    },
    /// Atoms have implicit hydrogens. The [`Qeq`](super::Qeq) model charges
    /// every hydrogen as an atom with a position; add them with
    /// [`Molecule::add_hydrogens`](crate::molecule::Molecule::add_hydrogens)
    /// or, with coordinates, [`structure::placement`](crate::structure::placement).
    ImplicitHydrogens {
        /// The atoms, in ID order.
        atoms: Box<[AtomId]>,
    },
    /// The instance's QEq energy has no minimum at its coordinates. Only a
    /// molecule with hydrogens can fail so, when one of them draws charge
    /// without limit: an alkali hydride, a molecule whose hydrogens clash
    /// with other atoms, or some large polyanions such as RNA.
    NoEquilibrium {
        /// The instance.
        instance: MoleculeInstanceId,
    },
}

impl fmt::Display for QeqError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unparameterized { atoms } => {
                let verb = if atoms.len() == 1 { "has" } else { "have" };
                write!(f, "{} {verb} no QEq parameters.", AtomList(atoms))
            }
            Self::ImplicitHydrogens { atoms } => write_implicit_hydrogens(f, atoms),
            Self::NoEquilibrium { instance } => {
                write!(f, "The atoms of {instance} have no equilibrium charges.")
            }
        }
    }
}

impl std::error::Error for QeqError {}
