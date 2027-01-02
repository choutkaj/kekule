//! The crate's one error type: a stable kind, a message, typed context, and
//! a typed source.
use std::{error::Error as StdError, fmt, path::Path, sync::Arc};

use kekule_core::diagnostics::LimitExceeded;
use kekule_core::topology::AtomIndex;

/// The category of a NAGL failure, for programmatic handling.
///
/// Every category is a deliberate, explicit failure: the crate never
/// substitutes a fallback model, truncates a search, or publishes a partial
/// result.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum NaglErrorKind {
    /// Reading a bundle file failed; see [`NaglError::path`].
    Io,
    /// A NAGL model bundle is malformed, corrupt, or unsupported.
    Model,
    /// The molecule is outside the supported chemical domain, for example it
    /// has implicit hydrogens, radicals, or elements the model excludes.
    UnsupportedMolecule,
    /// The model produced invalid charges: charge equilibration is singular
    /// or yields nonfinite values.
    Charges,
    /// A lookup hit cannot be mapped onto its entry.
    Identity,
    /// A bounded combinatorial search exceeded this limit.
    Limit(LimitExceeded),
    /// An underlying Kekule perception, matching, or editing operation failed;
    /// see [`std::error::Error::source`].
    Chemistry,
}

impl fmt::Display for NaglErrorKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Io => "reading a file failed",
            Self::Model => "the NAGL model bundle is invalid or unsupported",
            Self::UnsupportedMolecule => "the molecule is outside the supported domain",
            Self::Charges => "charges cannot be assigned",
            Self::Identity => "a lookup hit cannot be mapped onto its entry",
            Self::Limit(_) => "a bounded search exceeded its limit",
            Self::Chemistry => "a Kekule chemistry operation failed",
        })
    }
}

/// A model loading or charge assignment failure.
///
/// [`Self::kind`] classifies the failure. The display text is one or two
/// sentences: the file that failed to load, such as `Cannot load the NAGL
/// model "ash".`, then the specific failure, such as `The NAGL model does not
/// support element Mg of atoms 1 and 3.` Failures caused by particular atoms
/// name all of them through [`Self::atoms`], and file failures name the file
/// through [`Self::path`]. A failure caused by a lower-level error, such as a
/// Kekule perception or I/O error, returns it from
/// [`source`](std::error::Error::source) and does not repeat its message.
#[derive(Debug, Clone)]
pub struct NaglError(Box<NaglData>);

/// The contents of a [`NaglError`], behind one pointer so it stays small.
#[derive(Debug, Clone)]
struct NaglData {
    kind: NaglErrorKind,
    message: String,
    source: Option<Arc<dyn StdError + Send + Sync>>,
    path: Option<Box<Path>>,
    atoms: Box<[AtomIndex]>,
}

impl NaglError {
    /// An error of `kind` whose `Display` text is `message`, until a path
    /// adds its context.
    pub(crate) fn new(kind: NaglErrorKind, message: impl fmt::Display) -> Self {
        Self(Box::new(NaglData {
            kind,
            message: message.to_string(),
            source: None,
            path: None,
            atoms: Box::default(),
        }))
    }

    /// Wraps an underlying error, keeping it as the source; the message says
    /// what failed at this level, and the source says why.
    pub(crate) fn caused(
        kind: NaglErrorKind,
        message: impl fmt::Display,
        source: impl StdError + Send + Sync + 'static,
    ) -> Self {
        Self::new(kind, message).with_source(source)
    }

    /// Keeps `source` as the cause that `source()` returns.
    #[must_use]
    pub(crate) fn with_source(mut self, source: impl StdError + Send + Sync + 'static) -> Self {
        self.0.source = Some(Arc::new(source));
        self
    }

    /// Keeps an already shared cause, such as the `shared_source` of a
    /// Kekule error this one displays transparently, so the `source()` chain
    /// is the inner error's own.
    #[must_use]
    pub(crate) fn with_shared_source(
        mut self,
        source: Option<Arc<dyn StdError + Send + Sync>>,
    ) -> Self {
        self.0.source = source;
        self
    }

    /// A failed Kekule operation; the message says what failed.
    pub(crate) fn chemistry(
        message: impl fmt::Display,
        source: impl StdError + Send + Sync + 'static,
    ) -> Self {
        Self::caused(NaglErrorKind::Chemistry, message, source)
    }

    /// A file that cannot be read; the path names it and the source says why.
    pub(crate) fn io(path: &Path, source: std::io::Error) -> Self {
        Self::new(NaglErrorKind::Io, "")
            .with_source(source)
            .at_path(path)
    }

    /// Adds the file this failure concerns, which leads the message, keeping
    /// a more specific path.
    pub(crate) fn at_path(mut self, path: &Path) -> Self {
        if self.0.path.is_none() {
            let shown = path.display();
            let lead = match self.0.kind {
                NaglErrorKind::Io => format!("Cannot read \"{shown}\"."),
                NaglErrorKind::Model => format!("Cannot load the NAGL model \"{shown}\"."),
                _ => format!("Cannot load \"{shown}\"."),
            };
            let message = &mut self.0.message;
            *message = if message.is_empty() {
                lead
            } else {
                format!("{lead} {message}")
            };
            self.0.path = Some(path.into());
        }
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

    /// The failure category.
    pub fn kind(&self) -> &NaglErrorKind {
        &self.0.kind
    }

    /// The file being read, for loading failures.
    pub fn path(&self) -> Option<&Path> {
        self.0.path.as_deref()
    }

    /// Every atom the failure concerns, in ascending order: for example all
    /// atoms of elements outside the model's domain, or the atoms with implicit
    /// hydrogens. The indices are those of the topology holding the molecule
    /// passed to [`crate::NaglModel::assign_charges`]. Empty for failures that
    /// concern no particular atom, such as file or model failures.
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.0.atoms
    }
}

impl fmt::Display for NaglError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0.message)
    }
}

impl StdError for NaglError {
    fn source(&self) -> Option<&(dyn StdError + 'static)> {
        self.0
            .source
            .as_deref()
            .map(|source| source as &(dyn StdError + 'static))
    }
}

/// Errors are equal when their kinds and messages are; causes and context
/// are not compared.
impl PartialEq for NaglError {
    fn eq(&self, other: &Self) -> bool {
        self.0.kind == other.0.kind && self.0.message == other.0.message
    }
}

pub(crate) type Result<T> = std::result::Result<T, NaglError>;
