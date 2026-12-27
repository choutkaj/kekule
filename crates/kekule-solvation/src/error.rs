//! [`SolvationError`]: failures to read parameters or to prepare a potential.

use std::fmt;
use std::sync::Arc;

use kekule::molecule::Element;
use kekule::perception::PreparationError;
use kekule::topology::{InstanceAtomId, MoleculeDefinitionId, MoleculeInstanceId};

/// What went wrong, with its typed payload.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SolvationErrorKind {
    /// The parameter text is not JSON, or has a missing, unknown or repeated
    /// field or one of the wrong type; the reader's failure is the source.
    InvalidParameters {
        /// The line of the problem, from 1, or 0 where it has none.
        line: usize,
        /// The column of the problem, from 1, or 0 where it has none.
        column: usize,
    },
    /// The parameter file has another format than `alpb-ff/parameters`.
    UnsupportedFormat {
        /// The file's `format`.
        found: Box<str>,
    },
    /// The parameter file has another version of the format.
    UnsupportedVersion {
        /// The file's `version`.
        found: u64,
        /// The version that this crate reads.
        supported: u64,
    },
    /// A text of the parameter file that must say something is empty.
    EmptyText {
        /// Its key in the file.
        key: Box<str>,
    },
    /// An atom type is not an element symbol with qualifiers of letters and
    /// digits after dots, such as `N.plus`.
    InvalidAtomType {
        /// The type's key in the file.
        key: Box<str>,
    },
    /// A parameter lies outside the range the model is defined for.
    OutOfRange {
        /// Its key in the file, such as `types.C.ar.born_radius_nm`. The key
        /// ends in the value's unit, if it has one.
        key: Box<str>,
        /// The value.
        value: f64,
        /// The least accepted value.
        minimum: f64,
        /// The greatest accepted value.
        maximum: f64,
    },
    /// The charges of a molecule instance come from another model than the
    /// one the ALPB parameters were fitted for, so energies would be wrong.
    ///
    /// Charge the topology with the parameters' model.
    /// [`AlpbOptions::with_any_charge_model`](crate::AlpbOptions::with_any_charge_model)
    /// accepts the charges anyway.
    ChargeModel {
        /// The first such instance.
        instance: MoleculeInstanceId,
        /// The model of its charges: the ID their origin gives, or its name.
        charges: Box<str>,
        /// The charge model of the parameters.
        parameters: Box<str>,
    },
    /// A molecule definition cannot be prepared: it cannot be perceived, or
    /// atoms have implicit hydrogens, which the models need as atoms with
    /// coordinates. [`SolvationError::preparation_error`] returns why, which is
    /// also the source.
    Preparation {
        /// The definition that failed.
        definition: MoleculeDefinitionId,
    },
    /// The ALPB parameter set has no entry for an atom's type or the types it
    /// falls back to, such as for an element it was not fitted for.
    /// [`GbsaPotential`](crate::GbsaPotential) approximates most of these.
    MissingParameter {
        /// The first such atom.
        atom: InstanceAtomId,
        /// Its atom type.
        atom_type: Box<str>,
    },
    /// The GBSA model has no radius for an element: promethium, an element
    /// from fermium on, or an atom of unknown element.
    MissingRadius {
        /// The first such atom.
        atom: InstanceAtomId,
        /// Its element.
        element: Element,
    },
}

/// Reading ALPB parameters, or preparing an
/// [`AlpbPotential`](crate::AlpbPotential) or
/// [`GbsaPotential`](crate::GbsaPotential), failed.
///
/// [`Self::kind`] says what went wrong and carries its typed payload; the
/// cause, if any, is the [source](std::error::Error::source).
#[derive(Debug, Clone)]
pub struct SolvationError {
    kind: SolvationErrorKind,
    source: Option<Source>,
}

#[derive(Debug, Clone)]
enum Source {
    Reader(Arc<dyn std::error::Error + Send + Sync>),
    Preparation(Box<PreparationError>),
}

impl SolvationError {
    /// Parameter text the reader rejects at `line` and `column`.
    pub(crate) fn invalid_parameters(
        line: usize,
        column: usize,
        source: impl std::error::Error + Send + Sync + 'static,
    ) -> Self {
        Self {
            kind: SolvationErrorKind::InvalidParameters { line, column },
            source: Some(Source::Reader(Arc::new(source))),
        }
    }

    /// A definition that cannot be prepared, keeping why as the source.
    pub(crate) fn preparation(definition: MoleculeDefinitionId, error: PreparationError) -> Self {
        Self {
            kind: SolvationErrorKind::Preparation { definition },
            source: Some(Source::Preparation(Box::new(error))),
        }
    }

    /// What went wrong.
    pub fn kind(&self) -> &SolvationErrorKind {
        &self.kind
    }

    /// Why the definition of a [`SolvationErrorKind::Preparation`] failure
    /// cannot be prepared.
    pub fn preparation_error(&self) -> Option<&PreparationError> {
        match &self.source {
            Some(Source::Preparation(error)) => Some(error),
            _ => None,
        }
    }
}

impl From<SolvationErrorKind> for SolvationError {
    fn from(kind: SolvationErrorKind) -> Self {
        Self { kind, source: None }
    }
}

impl fmt::Display for SolvationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        use SolvationErrorKind as Kind;
        match &self.kind {
            Kind::InvalidParameters { line, column } => write!(
                f,
                "Cannot read the ALPB parameters at line {line}, column {column}."
            ),
            Kind::UnsupportedFormat { found } => write!(
                f,
                "The file has the format \"{found}\", not \"alpb-ff/parameters\"."
            ),
            Kind::UnsupportedVersion { found, supported } => write!(
                f,
                "The ALPB parameters have version {found}. Only version {supported} is supported."
            ),
            Kind::EmptyText { key } => {
                write!(f, "\"{key}\" is empty in the ALPB parameters.")
            }
            Kind::InvalidAtomType { key } => write!(f, "\"{key}\" is not an ALPB atom type."),
            Kind::OutOfRange {
                key,
                value,
                minimum,
                maximum,
            } => write!(
                f,
                "\"{key}\" is {value}. It must be between {minimum} and {maximum}."
            ),
            Kind::ChargeModel {
                instance,
                charges,
                parameters,
            } => write!(
                f,
                "The charges of {instance} come from \"{charges}\", but the ALPB parameters are \
                 for \"{parameters}\"."
            ),
            Kind::Preparation { definition } => write!(f, "Cannot prepare {definition}."),
            Kind::MissingParameter { atom, atom_type } => write!(
                f,
                "The ALPB parameters have no values for {atom}, which has the type \"{atom_type}\"."
            ),
            Kind::MissingRadius { atom, element } => write!(
                f,
                "The GBSA model has no radius for {atom}, which has the element \"{}\".",
                element.symbol()
            ),
        }
    }
}

impl std::error::Error for SolvationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match &self.source {
            Some(Source::Reader(error)) => Some(error.as_ref()),
            Some(Source::Preparation(error)) => Some(error.as_ref()),
            None => None,
        }
    }
}
