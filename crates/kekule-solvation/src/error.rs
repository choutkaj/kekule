//! [`SolvationError`]: failures to read parameters or to prepare a potential.

use std::error::Error;
use std::sync::Arc;

use kekule::diagnostics::ChemistryError;
use kekule::molecule::Element;
use kekule::topology::AtomIndex;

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

/// What went wrong, with its typed payload.
#[derive(Debug, Clone, PartialEq)]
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
    /// The charges of a molecule come from another model than the
    /// one the ALPB parameters were fitted for, so energies would be wrong.
    ///
    /// Charge the topology with the parameters' model.
    /// [`AlpbOptions::any_charge_model`](crate::AlpbOptions::any_charge_model)
    /// accepts the charges anyway.
    ChargeModel {
        /// The first such molecule, by its index in the topology.
        molecule: usize,
        /// The model of its charges: the ID their origin gives, or its name.
        charges: Box<str>,
        /// The charge model of the parameters.
        parameters: Box<str>,
    },
    /// A molecule cannot be prepared: it cannot be perceived, or
    /// atoms have implicit hydrogens, which the models need as atoms with
    /// coordinates. [`SolvationError::preparation_error`] returns why, which is
    /// the source.
    Preparation {
        /// The molecule that failed, by its index in the topology: the first
        /// of its unique molecule.
        molecule: usize,
    },
    /// The ALPB parameter set has no entry for an atom's type or the types it
    /// falls back to, such as for an element it was not fitted for.
    /// [`GbsaPotential`](crate::GbsaPotential) approximates most of these.
    MissingParameter {
        /// The first such atom.
        atom: AtomIndex,
        /// Its atom type.
        atom_type: Box<str>,
    },
    /// The GBSA model has no radius for an element: promethium, an element
    /// from fermium on, or an atom of unknown element.
    MissingRadius {
        /// The first such atom.
        atom: AtomIndex,
        /// Its element.
        element: Element,
    },
}

error_type!(
    /// Reading ALPB parameters, or preparing an
    /// [`AlpbPotential`](crate::AlpbPotential) or
    /// [`GbsaPotential`](crate::GbsaPotential), failed.
    ///
    /// [`Self::kind`] says what went wrong and carries its typed payload, the
    /// `Display` text is the message, and the cause, if any, is the
    /// [source](std::error::Error::source).
    SolvationError,
    SolvationErrorKind
);

impl SolvationError {
    /// Parameter text the reader rejects at `line` and `column`.
    pub(crate) fn invalid_parameters(
        line: usize,
        column: usize,
        source: impl Error + Send + Sync + 'static,
    ) -> Self {
        Self::from(SolvationErrorKind::InvalidParameters { line, column }).with_source(source)
    }

    /// A molecule that cannot be prepared, keeping why as the source.
    pub(crate) fn preparation(molecule: usize, error: ChemistryError) -> Self {
        Self::from(SolvationErrorKind::Preparation { molecule }).with_source(error)
    }

    /// Why the molecule of a [`SolvationErrorKind::Preparation`] failure
    /// cannot be prepared.
    pub fn preparation_error(&self) -> Option<&ChemistryError> {
        match self.kind() {
            SolvationErrorKind::Preparation { .. } => self
                .0
                .source
                .as_deref()
                .and_then(|source| source.downcast_ref()),
            _ => None,
        }
    }
}

/// The error of `kind`, with the message that states it and no source.
impl From<SolvationErrorKind> for SolvationError {
    fn from(kind: SolvationErrorKind) -> Self {
        let message = message(&kind);
        Self::new(kind, message)
    }
}

/// The sentence that states `kind`.
fn message(kind: &SolvationErrorKind) -> String {
    use SolvationErrorKind as Kind;
    match kind {
        Kind::InvalidParameters { line, column } => format!("Cannot read the ALPB parameters at line {line}, column {column}."
        ),
        Kind::UnsupportedFormat { found } => format!("The file has the format \"{found}\", not \"alpb-ff/parameters\"."
        ),
        Kind::UnsupportedVersion { found, supported } => format!("The ALPB parameters have version {found}. Only version {supported} is supported."
        ),
        Kind::EmptyText { key } => format!("\"{key}\" is empty in the ALPB parameters."),
        Kind::InvalidAtomType { key } => format!("\"{key}\" is not an ALPB atom type."),
        Kind::OutOfRange {
            key,
            value,
            minimum,
            maximum,
        } => format!("\"{key}\" is {value}. It must be between {minimum} and {maximum}."
        ),
        Kind::ChargeModel {
            molecule,
            charges,
            parameters,
        } => format!("The charges of molecule {molecule} come from \"{charges}\", but the ALPB parameters are \
             for \"{parameters}\"."
        ),
        Kind::Preparation { molecule } => format!("Cannot prepare molecule {molecule}."),
        Kind::MissingParameter { atom, atom_type } => format!("The ALPB parameters have no values for {atom}, which has the type \"{atom_type}\"."
        ),
        Kind::MissingRadius { atom, element } => format!("The GBSA model has no radius for {atom}, which has the element \"{}\".",
            element.symbol()
        ),
    }
}
