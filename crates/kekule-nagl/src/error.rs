//! One error type with a stable kind, readable detail, and source chain.
use std::{fmt, path::Path, sync::Arc};

use kekule::diagnostics::LimitExceeded;
use kekule::topology::AtomIndex;

/// The category of a NAGL failure, for programmatic handling.
///
/// Every category is a deliberate, explicit failure: the crate never
/// substitutes a fallback model, truncates a search, or publishes a partial
/// result.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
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
    /// A bounded combinatorial search exceeded its limit; see
    /// [`NaglError::limit_exceeded`].
    ResourceLimit,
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
            Self::ResourceLimit => "a bounded search exceeded its limit",
            Self::Chemistry => "a Kekule chemistry operation failed",
        })
    }
}

/// A model loading or charge assignment failure.
///
/// [`Self::kind`] classifies the failure. The display text is one or two
/// sentences: the file that failed to load, such as `Cannot load the NAGL
/// model "ash".`, then the [detail](Self::detail), such as `The NAGL model
/// does not support element Mg of atoms 1 and 3.` Failures caused by
/// particular atoms name all of them through [`Self::atoms`], and file
/// failures name the file through [`Self::path`]. A failure caused by a
/// lower-level error, such as a Kekule perception or I/O error, returns it
/// from [`source`](std::error::Error::source) and does not repeat its
/// message; `kekule::diagnostics::ErrorChain` writes both.
#[derive(Debug, Clone)]
pub struct NaglError {
    kind: NaglErrorKind,
    detail: String,
    path: Option<Box<Path>>,
    atoms: Box<[AtomIndex]>,
    limit: Option<LimitExceeded>,
    source: Option<Arc<dyn std::error::Error + Send + Sync>>,
}

impl NaglError {
    pub(crate) fn new(kind: NaglErrorKind, detail: impl fmt::Display) -> Self {
        Self {
            kind,
            detail: detail.to_string(),
            path: None,
            atoms: Box::default(),
            limit: None,
            source: None,
        }
    }

    /// Wraps an underlying error, keeping it as the source; the detail says
    /// what failed at this level, and the source says why.
    pub(crate) fn caused(
        kind: NaglErrorKind,
        detail: impl fmt::Display,
        source: impl std::error::Error + Send + Sync + 'static,
    ) -> Self {
        Self::new(kind, detail).with_source(source)
    }

    /// A [`NaglErrorKind::ResourceLimit`] failure with the exceeded bound.
    pub(crate) fn limit(detail: impl fmt::Display, limit: LimitExceeded) -> Self {
        Self {
            limit: Some(limit),
            ..Self::new(NaglErrorKind::ResourceLimit, detail)
        }
    }

    /// Adds the exceeded bound of a [`NaglErrorKind::ResourceLimit`] failure.
    pub(crate) fn with_limit(mut self, limit: LimitExceeded) -> Self {
        self.limit = Some(limit);
        self
    }

    /// Adds the underlying error that caused this failure.
    pub(crate) fn with_source(
        mut self,
        source: impl std::error::Error + Send + Sync + 'static,
    ) -> Self {
        self.source = Some(Arc::new(source));
        self
    }

    /// A failed Kekule operation; the detail says what failed.
    pub(crate) fn chemistry(
        detail: impl fmt::Display,
        source: impl std::error::Error + Send + Sync + 'static,
    ) -> Self {
        Self::caused(NaglErrorKind::Chemistry, detail, source)
    }

    /// A file that cannot be read; the path names it and the source says why.
    pub(crate) fn io(path: &Path, source: std::io::Error) -> Self {
        Self::new(NaglErrorKind::Io, "")
            .with_source(source)
            .at_path(path)
    }

    /// Adds the file this failure concerns, keeping a more specific path.
    pub(crate) fn at_path(mut self, path: &Path) -> Self {
        self.path.get_or_insert_with(|| path.into());
        self
    }

    /// Adds the atoms this failure concerns, sorted and without repeats.
    pub(crate) fn with_atoms(mut self, atoms: impl IntoIterator<Item = AtomIndex>) -> Self {
        let mut all = std::mem::take(&mut self.atoms).into_vec();
        all.extend(atoms);
        all.sort_unstable();
        all.dedup();
        self.atoms = all.into_boxed_slice();
        self
    }

    /// The failure category.
    pub fn kind(&self) -> NaglErrorKind {
        self.kind
    }

    /// The specific failure in one or two sentences, without the path or the
    /// message of the [`source`](std::error::Error::source); empty when the
    /// path and the source say it all.
    pub fn detail(&self) -> &str {
        &self.detail
    }

    /// The file being read, for loading failures.
    pub fn path(&self) -> Option<&Path> {
        self.path.as_deref()
    }

    /// Every atom the failure concerns, in ascending order: for example all
    /// atoms of elements outside the model's domain, or the atoms with
    /// implicit hydrogens. The indices are those of the topology holding
    /// the molecule passed to [`crate::NaglModel::assign_charges`]. Empty for failures that concern
    /// no particular atom, such as file or model failures.
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.atoms
    }

    /// The exceeded bound, for [`NaglErrorKind::ResourceLimit`] failures
    /// whose bound is a single count.
    pub fn limit_exceeded(&self) -> Option<LimitExceeded> {
        self.limit
    }

    /// The wrapped lower-level error, such as a Kekule perception or I/O
    /// error, for downcasting; the same error
    /// [`source`](std::error::Error::source) returns.
    pub fn get_ref(&self) -> Option<&(dyn std::error::Error + Send + Sync + 'static)> {
        self.source.as_deref()
    }
}

impl fmt::Display for NaglError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let context = self.path.is_some();
        if let Some(path) = &self.path {
            let path = path.display();
            match self.kind {
                NaglErrorKind::Io => write!(f, "Cannot read \"{path}\".")?,
                NaglErrorKind::Model => write!(f, "Cannot load the NAGL model \"{path}\".")?,
                _ => write!(f, "Cannot load \"{path}\".")?,
            }
        }
        if !self.detail.is_empty() {
            if context {
                f.write_str(" ")?;
            }
            f.write_str(&self.detail)?;
        }
        Ok(())
    }
}

impl std::error::Error for NaglError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.source
            .as_deref()
            .map(|source| source as &(dyn std::error::Error + 'static))
    }
}

/// Names atoms in a failure's detail, such as `atoms 3, 5 and 7`.
pub(crate) fn atom_list(atoms: &[AtomIndex]) -> String {
    let ids: Vec<_> = atoms.iter().map(|atom| atom.index().to_string()).collect();
    match ids.as_slice() {
        [] => "no atoms".to_owned(),
        [one] => format!("atom {one}"),
        [rest @ .., last] => format!("atoms {} and {last}", rest.join(", ")),
    }
}

/// A count with its noun, such as `1 atom` or `3 atoms`.
pub(crate) fn counted(count: usize, singular: &str, plural: &str) -> String {
    if count == 1 {
        format!("1 {singular}")
    } else {
        format!("{count} {plural}")
    }
}

/// `text` with an upper-case first letter, for a phrase such as
/// [`atom_list`]'s that starts a sentence.
pub(crate) fn capitalized(text: &str) -> String {
    let mut characters = text.chars();
    match characters.next() {
        Some(first) => first.to_uppercase().chain(characters).collect(),
        None => String::new(),
    }
}

pub(crate) type Result<T> = std::result::Result<T, NaglError>;
