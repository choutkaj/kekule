//! One error type with a stable kind, readable detail, and source chain.
use std::{fmt, path::Path, sync::Arc};

use kekule::diagnostics::LimitExceeded;
use kekule::topology::AtomIndex;

/// The category of a parameterization failure, for programmatic handling.
///
/// Every category is a deliberate, explicit failure: the crate never
/// substitutes a fallback model, truncates a search, or publishes a partial
/// result.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum OpenffErrorKind {
    /// Reading an input file failed; see [`OpenffError::path`].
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
    /// parameters.
    Unparameterized,
    /// Charges cannot be assigned: library charges are incomplete or do not
    /// conserve the formal charge, supplied charges are for another
    /// topology, or the charge model fails; see
    /// [`std::error::Error::source`].
    Charges,
    /// A bounded combinatorial search exceeded its limit; see
    /// [`OpenffError::limit_exceeded`].
    ResourceLimit,
    /// A parameterization cannot be lowered to a molecular-mechanics system
    /// by [`crate::openff::ParameterizedTopology::to_mm_system`]: a
    /// nonperiodic method has no molecular-mechanics form, a torsion divisor
    /// is zero, or a parameter is invalid.
    Conversion,
    /// An underlying Kekule perception, matching, or editing operation failed;
    /// see [`std::error::Error::source`].
    Chemistry,
}

impl fmt::Display for OpenffErrorKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Io => "reading a file failed",
            Self::ForceField => "the force field is invalid or unsupported",
            Self::Composition => "the force fields cannot be composed",
            Self::ModelMismatch => "the model is not the one the force field declares",
            Self::UnsupportedMolecule => "the molecule is outside the supported domain",
            Self::Unparameterized => "the force field leaves the molecule unparameterized",
            Self::Charges => "charges cannot be assigned",
            Self::ResourceLimit => "a bounded search exceeded its limit",
            Self::Conversion => {
                "the parameterization cannot be lowered to a molecular-mechanics system"
            }
            Self::Chemistry => "a Kekule chemistry operation failed",
        })
    }
}

/// A parameterization, loading, or composition failure.
///
/// [`Self::kind`] classifies the failure. The display text is one or two
/// sentences: the file or molecule that failed, such as `Cannot
/// parameterize molecule 2.`, then the [detail](Self::detail), such as
/// `Atoms 3 and 5 have no vdW parameter.` Failures inside one molecule of a
/// system name it through [`Self::molecule`],
/// failures caused by particular atoms name all of them through
/// [`Self::atoms`], and file failures name the file through [`Self::path`]. A
/// failure caused by a lower-level error, such as a Kekule perception or I/O
/// error, returns it from [`source`](std::error::Error::source) and does not
/// repeat its message; `kekule::diagnostics::ErrorChain` writes both.
///
/// A failure of the charge model is an [`OpenffErrorKind::Charges`] failure
/// whose source is the model's [`ChargeError`](kekule::charges::ChargeError).
#[derive(Debug, Clone)]
pub struct OpenffError {
    kind: OpenffErrorKind,
    detail: String,
    path: Option<Box<Path>>,
    molecule: Option<usize>,
    atoms: Box<[AtomIndex]>,
    limit: Option<LimitExceeded>,
    source: Option<Arc<dyn std::error::Error + Send + Sync>>,
}

impl OpenffError {
    pub(crate) fn new(kind: OpenffErrorKind, detail: impl fmt::Display) -> Self {
        Self {
            kind,
            detail: detail.to_string(),
            path: None,
            molecule: None,
            atoms: Box::default(),
            limit: None,
            source: None,
        }
    }

    /// Wraps an underlying error, keeping it as the source; the detail says
    /// what failed at this level, and the source says why.
    pub(crate) fn caused(
        kind: OpenffErrorKind,
        detail: impl fmt::Display,
        source: impl std::error::Error + Send + Sync + 'static,
    ) -> Self {
        Self::new(kind, detail).with_source(source)
    }

    /// Adds the exceeded bound of a [`OpenffErrorKind::ResourceLimit`] failure.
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
        Self::caused(OpenffErrorKind::Chemistry, detail, source)
    }

    /// A file that cannot be read; the path names it and the source says why.
    pub(crate) fn io(path: &Path, source: std::io::Error) -> Self {
        Self::new(OpenffErrorKind::Io, "")
            .with_source(source)
            .at_path(path)
    }

    /// Adds the file this failure concerns, keeping a more specific path.
    pub(crate) fn at_path(mut self, path: &Path) -> Self {
        self.path.get_or_insert_with(|| path.into());
        self
    }

    /// Adds the molecule this failure concerns, by its position in its
    /// topology.
    pub(crate) fn in_molecule(mut self, molecule: usize) -> Self {
        self.molecule.get_or_insert(molecule);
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
    pub fn kind(&self) -> OpenffErrorKind {
        self.kind
    }

    /// The specific failure in one or two sentences, without path or
    /// molecule context or the message of the
    /// [`source`](std::error::Error::source); empty when the path and the
    /// source say it all.
    pub fn detail(&self) -> &str {
        &self.detail
    }

    /// The file being read, for loading failures.
    pub fn path(&self) -> Option<&Path> {
        self.path.as_deref()
    }

    /// The molecule being parameterized, by its position in
    /// [`Topology::molecules`](kekule::topology::Topology::molecules), for
    /// failures inside one molecule of a system. Equal molecules are
    /// parameterized once, so a failure names the first of them.
    pub fn molecule(&self) -> Option<usize> {
        self.molecule
    }

    /// Every atom the failure concerns, in ascending order: for example every
    /// atom of the
    /// interactions a force field leaves unassigned, or the atoms with implicit
    /// hydrogens. Empty for failures that concern no particular atom, such as
    /// file, force-field, charge or composition failures.
    ///
    /// The indices are those of the topology holding the molecule that
    /// failed: the parameterized topology, or that of the molecule passed to
    /// [`crate::openff::ForceField::label_molecule`].
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.atoms
    }

    /// The exceeded bound, for [`OpenffErrorKind::ResourceLimit`] failures whose
    /// bound is a single count.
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

impl fmt::Display for OpenffError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut context = true;
        if let Some(path) = &self.path {
            let path = path.display();
            match self.kind {
                OpenffErrorKind::Io => write!(f, "Cannot read \"{path}\".")?,
                OpenffErrorKind::ForceField => {
                    write!(f, "Cannot load the force field \"{path}\".")?
                }
                _ => write!(f, "Cannot load \"{path}\".")?,
            }
        } else if let Some(molecule) = self.molecule {
            write!(f, "Cannot parameterize molecule {molecule}.")?;
        } else {
            context = false;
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

impl std::error::Error for OpenffError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.get_ref()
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

/// `a` or `an` for a noun in a message.
pub(crate) fn article(noun: &str) -> &'static str {
    if noun.starts_with(['a', 'e', 'i', 'o', 'u']) {
        "an"
    } else {
        "a"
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

pub(crate) type Result<T> = std::result::Result<T, OpenffError>;
