//! Failures to assign partial charges.

use std::fmt;
use std::sync::Arc;

use super::model::ErrorSource;
use super::ChargeModelName;
use crate::diagnostics::LengthMismatch;
use crate::perception::{PerceptionError, PreparationError};
use crate::topology::{AtomIndex, BondIndex};
use crate::units::Charge;

/// Why partial charges cannot be assigned or built.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum ChargeError {
    /// There is not one charge per topology atom, or not one
    /// [`ChargeOrigin`](super::ChargeOrigin) per molecule.
    Count(LengthMismatch),
    /// The charge of an atom is not finite.
    NonFinite(AtomIndex),
    /// The charges of a molecule do not sum to its formal charge within
    /// [`CHARGE_SUM_TOLERANCE`](super::CHARGE_SUM_TOLERANCE). Kekule never
    /// rescales charges; a model that conserves charge corrects its own sums.
    Sum {
        /// The molecule, by its index in
        /// [`Topology::molecules`](crate::topology::Topology::molecules).
        molecule: usize,
        /// The sum of its charges.
        sum: Charge,
        /// Its formal charge, in elementary charges.
        formal: i64,
    },
    /// The model failed; see the source.
    Model {
        /// The molecule the model failed on, by its index in
        /// [`Topology::molecules`](crate::topology::Topology::molecules);
        /// [`assign`](super::assign) names the unique molecule's
        /// representative.
        molecule: Option<usize>,
        /// The model's failure.
        source: Arc<ErrorSource>,
    },
}

impl ChargeError {
    /// A model's failure that names no molecule, keeping `error` as the
    /// source.
    ///
    /// ```
    /// use kekule::charges::ChargeError;
    ///
    /// let error = ChargeError::model(std::io::Error::other("The solver diverged."));
    /// assert_eq!(error.to_string(), "Cannot assign the charges.");
    /// assert!(matches!(error, ChargeError::Model { molecule: None, .. }));
    /// ```
    pub fn model(error: impl std::error::Error + Send + Sync + 'static) -> Self {
        Self::Model {
            molecule: None,
            source: Arc::new(error),
        }
    }

    /// The same failure, naming `molecule` when it is a model failure that
    /// names none.
    pub(crate) fn in_molecule(self, molecule: usize) -> Self {
        match self {
            Self::Model {
                molecule: None,
                source,
            } => Self::Model {
                molecule: Some(molecule),
                source,
            },
            other => other,
        }
    }
}

impl fmt::Display for ChargeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Count(mismatch) => mismatch.fmt(f),
            Self::NonFinite(atom) => write!(f, "The charge of {atom} is not finite."),
            Self::Sum {
                molecule,
                sum,
                formal,
            } => write!(
                f,
                "The charges of molecule {molecule} sum to {:.6} e, not to its formal charge \
                 {formal} e.",
                sum.as_e()
            ),
            Self::Model {
                molecule: Some(molecule),
                ..
            } => write!(f, "Cannot assign charges to molecule {molecule}."),
            Self::Model { molecule: None, .. } => f.write_str("Cannot assign the charges."),
        }
    }
}

impl std::error::Error for ChargeError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Model { source, .. } => Some(&**source),
            Self::Count(_) | Self::NonFinite(_) | Self::Sum { .. } => None,
        }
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
    /// Atoms have no row in the model's parameter table, named by their
    /// topology indices. Gasteiger rows are
    /// per element and hybridization, so the five-coordinate phosphorus of
    /// phosphorus pentafluoride or any metal has none; EEQ-graph rows cover
    /// hydrogen to lawrencium.
    Unparameterized {
        /// The model.
        model: ChargeModelName,
        /// The atoms, in index order.
        atoms: Box<[AtomIndex]>,
    },
    /// Atoms have implicit hydrogens. The [`Gasteiger`](super::Gasteiger)
    /// model charges every hydrogen as an atom of the topology; add them
    /// with [`Topology::add_hydrogens`](crate::topology::Topology::add_hydrogens),
    /// or compute the charges of implicit hydrogens with
    /// [`gasteiger_charges`](super::gasteiger_charges).
    ImplicitHydrogens {
        /// The atoms, in index order.
        atoms: Box<[AtomIndex]>,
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

impl ChargeModelError {
    /// The same failure of a molecule's copy, with its atoms and bonds named
    /// by the molecule's topology: the copy's atom `k` is `atoms[k]` and its
    /// bond `k` is `bonds[k]`. A preparation failure already names them so.
    pub(super) fn mapped(self, atoms: &[AtomIndex], bonds: &[BondIndex]) -> Self {
        let rename = |local: Box<[AtomIndex]>| -> Box<[AtomIndex]> {
            local.iter().map(|atom| atoms[atom.index()]).collect()
        };
        match self {
            Self::Unparameterized {
                model,
                atoms: local,
            } => Self::Unparameterized {
                model,
                atoms: rename(local),
            },
            Self::ImplicitHydrogens { atoms: local } => Self::ImplicitHydrogens {
                atoms: rename(local),
            },
            Self::Perception(error) => Self::Perception(Box::new(error.mapped(atoms, bonds))),
            other @ (Self::Preparation(_) | Self::NoMinimum) => other,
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

fn write_implicit_hydrogens(f: &mut fmt::Formatter<'_>, atoms: &[AtomIndex]) -> fmt::Result {
    let verb = if atoms.len() == 1 { "has" } else { "have" };
    write!(
        f,
        "{} {verb} implicit hydrogens. Add them as explicit atoms.",
        AtomList(atoms)
    )
}

/// `Atom 3`, or `Atoms 3, 5 and 7`, starting a sentence.
struct AtomList<'a>(&'a [AtomIndex]);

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
