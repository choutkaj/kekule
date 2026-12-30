//! Kekule's native binary serialization: exact, versioned persistence of one
//! topology, structure, or structure set, and of a structure or structure
//! set with its source's provenance.
//!
//! The byte layout is specified in `docs/native-format.md`; the encoder and
//! decoder here implement that specification and nothing else.

mod chunks;
mod decode;
mod encode;
pub(crate) mod entry_points;
mod error;
mod inspect;
mod restore;

use crate::diagnostics::{DiagnosticKind, Format, FormatError};
use crate::io::{StructureInterpretation, StructureSetInterpretation};
use crate::provenance::{SourcedStructure, SourcedStructureSet, StructureProvenance};
use crate::structure::{Structure, StructureSet};
use crate::topology::Topology;

pub(crate) use decode::read_native;
pub(crate) use encode::{write_native, write_native_to};
pub use error::{NativeKind, NativeReadErrorKind};
pub(crate) use inspect::inspect_native;
pub use inspect::{NativeChunkSummary, NativeInspection, NativeInspectionEnd};

/// The file name extension of a file in the native format, without its dot.
/// Readers identify the format by its first bytes, not by the name.
pub const NATIVE_FILE_EXTENSION: &str = "kekule";

/// The eight bytes every native input starts with.
///
/// The non-ASCII first byte and the CR LF, EOF, and LF bytes detect
/// text-mode transfer damage, as in PNG.
pub(crate) const NATIVE_MAGIC: [u8; 8] = [0x8B, b'K', b'E', b'K', 0x0D, 0x0A, 0x1A, 0x0A];

/// The magic of the pre-release native format, which is no longer read.
const PRE_RELEASE_MAGIC: [u8; 8] = [0x89, b'K', b'E', b'K', 0x0D, 0x0A, 0x1A, 0x0A];

/// The parse error for `magic`, the first eight bytes of an input, at
/// `offset`, unless they are [`NATIVE_MAGIC`].
fn check_magic(magic: [u8; 8], offset: u64) -> Result<(), FormatError> {
    if magic == NATIVE_MAGIC {
        return Ok(());
    }
    let (kind, message, detail) = if magic == PRE_RELEASE_MAGIC {
        (
            DiagnosticKind::Unsupported,
            "The input is in an early pre-release Kekule format that is no longer read.",
            NativeReadErrorKind::PreRelease,
        )
    } else {
        (
            DiagnosticKind::Syntax,
            "The input does not start with the native format's magic bytes.",
            NativeReadErrorKind::Magic,
        )
    };
    Err(FormatError::parse(Format::Native, kind, message)
        .at_byte(offset)
        .with_format_detail(detail))
}

/// The native format version this crate writes, and the newest it reads.
///
/// New data is a new chunk, field, or code and keeps the version; only a
/// change of the container or of a record's layout raises it.
pub const NATIVE_FORMAT_VERSION: u32 = 2;

/// The oldest native format version this crate reads. Before 1.0 it rises
/// with every break; from 1.0 it never rises.
pub const NATIVE_FORMAT_OLDEST: u32 = 2;

/// Default [`NativeReadOptions::max_input_bytes`]: 64 GiB.
const DEFAULT_NATIVE_MAX_INPUT_BYTES: usize = 64 << 30;
/// Default [`NativeReadOptions::max_atoms`].
const DEFAULT_NATIVE_MAX_ATOMS: usize = 100_000_000;
/// Default [`NativeReadOptions::max_bonds`].
const DEFAULT_NATIVE_MAX_BONDS: usize = 200_000_000;
/// Default [`NativeReadOptions::max_items`].
const DEFAULT_NATIVE_MAX_ITEMS: usize = 100_000_000;
/// Default [`NativeReadOptions::max_string_bytes`]: 1 MiB.
const DEFAULT_NATIVE_MAX_STRING_BYTES: usize = 1 << 20;

impl NativeKind {
    /// The header's object kind. A structure or structure set with provenance
    /// shares the code of one without; its `PROV` chunks tell them apart.
    pub(super) const fn code(self) -> u8 {
        match self {
            Self::Topology => 1,
            Self::Structure | Self::SourcedStructure => 2,
            Self::StructureSet | Self::SourcedStructureSet => 3,
        }
    }

    /// The kind of header code `code`, or `None` for an unknown code. A
    /// structure or structure set code gives the kind without provenance.
    pub(super) const fn from_code(code: u8) -> Option<Self> {
        Some(match code {
            1 => Self::Topology,
            2 => Self::Structure,
            3 => Self::StructureSet,
            _ => return None,
        })
    }

    /// The largest header code a reader knows.
    pub(super) const NEWEST_CODE: u8 = 3;

    /// The kind as a noun phrase with an indefinite article, such as "a
    /// structure with provenance".
    fn with_article(self) -> String {
        format!("a {self}")
    }
}

/// The object a native writer encodes, borrowed from its owner.
///
/// Converts from a borrowed [`Topology`], [`Structure`],
/// [`StructureSet`], [`SourcedStructure`], [`SourcedStructureSet`],
/// [`StructureInterpretation`], or [`StructureSetInterpretation`]. The report
/// of an interpretation is not stored.
/// [`Self::sourced_structure`] and [`Self::sourced_structure_set`]
/// pair a structure or structure set with provenance held apart from it.
#[derive(Debug, Clone, Copy)]
pub struct NativeSource<'a> {
    pub(super) content: NativeContent<'a>,
}

#[derive(Debug, Clone, Copy)]
pub(super) enum NativeContent<'a> {
    Topology(&'a Topology),
    Structure(&'a Structure),
    SourcedStructure(&'a Structure, &'a StructureProvenance),
    StructureSet(&'a StructureSet),
    SourcedStructureSet(&'a StructureSet, &'a [StructureProvenance]),
}

impl<'a> NativeSource<'a> {
    /// A structure with its source's provenance.
    ///
    /// The provenance is stored as it is. Its IDs name atoms, chains, and
    /// residues of the structure, and writing fails with
    /// [`DiagnosticKind::Inconsistent`] when it names one the structure
    /// lacks, or a symmetry operation its crystal lacks, as
    /// [`SourcedStructure::from_parts`](crate::provenance::SourcedStructure::from_parts)
    /// does.
    pub const fn sourced_structure(
        structure: &'a Structure,
        provenance: &'a StructureProvenance,
    ) -> Self {
        Self {
            content: NativeContent::SourcedStructure(structure, provenance),
        }
    }

    /// A structure set with one provenance per geometry, in geometry order, as
    /// [`SourcedStructureSet::provenance`] gives them.
    ///
    /// Writing fails with [`DiagnosticKind::Inconsistent`] unless there is
    /// one provenance per geometry and each fits the set as
    /// [`Self::sourced_structure`] requires.
    pub const fn sourced_structure_set(
        set: &'a StructureSet,
        provenance: &'a [StructureProvenance],
    ) -> Self {
        Self {
            content: NativeContent::SourcedStructureSet(set, provenance),
        }
    }

    /// The kind of object this source encodes.
    pub const fn kind(&self) -> NativeKind {
        match self.content {
            NativeContent::Topology(_) => NativeKind::Topology,
            NativeContent::Structure(_) => NativeKind::Structure,
            NativeContent::SourcedStructure(..) => NativeKind::SourcedStructure,
            NativeContent::StructureSet(_) => NativeKind::StructureSet,
            NativeContent::SourcedStructureSet(..) => NativeKind::SourcedStructureSet,
        }
    }
}

macro_rules! native_source_from {
    ($($variant:ident),*) => {$(
        impl<'a> From<&'a $variant> for NativeSource<'a> {
            fn from(value: &'a $variant) -> Self {
                Self {
                    content: NativeContent::$variant(value),
                }
            }
        }
    )*};
}

native_source_from!(Topology, Structure, StructureSet);

/// Stores the structure and its provenance; the report of its interpretation
/// is not stored.
impl<'a> From<&'a StructureInterpretation> for NativeSource<'a> {
    fn from(value: &'a StructureInterpretation) -> Self {
        Self::sourced_structure(value.structure(), value.provenance())
    }
}

/// Stores the structure set and its provenance; the reports of its
/// interpretation are not stored.
impl<'a> From<&'a StructureSetInterpretation> for NativeSource<'a> {
    fn from(value: &'a StructureSetInterpretation) -> Self {
        Self::sourced_structure_set(value.structure_set(), value.provenance())
    }
}

impl<'a> From<&'a SourcedStructure> for NativeSource<'a> {
    fn from(value: &'a SourcedStructure) -> Self {
        Self::sourced_structure(value.structure(), value.provenance())
    }
}

impl<'a> From<&'a SourcedStructureSet> for NativeSource<'a> {
    fn from(value: &'a SourcedStructureSet) -> Self {
        Self::sourced_structure_set(value.structure_set(), value.provenance())
    }
}

/// One object decoded from native input.
///
/// A decoded topology, including the shared topology of a structure, is a
/// new publication with a fresh layout and the stored indices. It holds no
/// perception, which the format does not store.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum NativeObject {
    /// A topology.
    Topology(Box<Topology>),
    /// A structure with its topology.
    Structure(Box<Structure>),
    /// A structure with its topology and its source's provenance.
    SourcedStructure(Box<SourcedStructure>),
    /// A structure set with its topology and geometries.
    StructureSet(Box<StructureSet>),
    /// A structure set with its topology and one provenance per geometry.
    SourcedStructureSet(Box<SourcedStructureSet>),
}

impl NativeObject {
    /// The kind of this object.
    pub const fn kind(&self) -> NativeKind {
        match self {
            Self::Topology(_) => NativeKind::Topology,
            Self::Structure(_) => NativeKind::Structure,
            Self::SourcedStructure(_) => NativeKind::SourcedStructure,
            Self::StructureSet(_) => NativeKind::StructureSet,
            Self::SourcedStructureSet(_) => NativeKind::SourcedStructureSet,
        }
    }

    fn kind_error(&self, expected: NativeKind) -> FormatError {
        let found = self.kind();
        FormatError::interpret(
            Format::Native,
            DiagnosticKind::Inconsistent,
            format!(
                "The input holds {}, not {}.",
                found.with_article(),
                expected.with_article()
            ),
        )
        .with_format_detail(NativeReadErrorKind::Kind { expected, found })
    }

    /// The decoded topology.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`NativeReadErrorKind::Kind`] when the object is of another kind.
    pub fn into_topology(self) -> Result<Topology, FormatError> {
        match self {
            Self::Topology(value) => Ok(*value),
            other => Err(other.kind_error(NativeKind::Topology)),
        }
    }

    /// The decoded structure, of a structure or of one with provenance,
    /// which it drops.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`NativeReadErrorKind::Kind`] when the object is of another kind.
    pub fn into_structure(self) -> Result<Structure, FormatError> {
        match self {
            Self::Structure(value) => Ok(*value),
            Self::SourcedStructure(value) => Ok(value.into_structure()),
            other => Err(other.kind_error(NativeKind::Structure)),
        }
    }

    /// The decoded structure with its source's provenance.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`NativeReadErrorKind::Kind`] when the object is of another kind,
    /// such as a structure stored without provenance.
    pub fn into_sourced_structure(self) -> Result<SourcedStructure, FormatError> {
        match self {
            Self::SourcedStructure(value) => Ok(*value),
            other => Err(other.kind_error(NativeKind::SourcedStructure)),
        }
    }

    /// The decoded structure set, of a structure set or of one with
    /// provenance, which it drops.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`NativeReadErrorKind::Kind`] when the object is of another kind.
    pub fn into_structure_set(self) -> Result<StructureSet, FormatError> {
        match self {
            Self::StructureSet(value) => Ok(*value),
            Self::SourcedStructureSet(value) => Ok(value.into_structure_set()),
            other => Err(other.kind_error(NativeKind::StructureSet)),
        }
    }

    /// The decoded structure set with one provenance per geometry.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`NativeReadErrorKind::Kind`] when the object is of another kind,
    /// such as a structure set stored without provenance.
    pub fn into_sourced_structure_set(self) -> Result<SourcedStructureSet, FormatError> {
        match self {
            Self::SourcedStructureSet(value) => Ok(*value),
            other => Err(other.kind_error(NativeKind::SourcedStructureSet)),
        }
    }
}

/// Options of the native writer. The format stores everything its objects
/// hold, so there are none yet; the type keeps the writer's signature when
/// one is added.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct NativeWriteOptions {}

/// Options and resource limits of the native reader.
///
/// Declared counts are checked against these limits before anything is
/// allocated; exceeding one is a [`FormatError`] of kind
/// [`DiagnosticKind::Limit`] carrying
/// [`LimitExceeded`](crate::diagnostics::LimitExceeded).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NativeReadOptions {
    max_input_bytes: usize,
    max_atoms: usize,
    max_bonds: usize,
    max_items: usize,
    max_string_bytes: usize,
}

impl Default for NativeReadOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: DEFAULT_NATIVE_MAX_INPUT_BYTES,
            max_atoms: DEFAULT_NATIVE_MAX_ATOMS,
            max_bonds: DEFAULT_NATIVE_MAX_BONDS,
            max_items: DEFAULT_NATIVE_MAX_ITEMS,
            max_string_bytes: DEFAULT_NATIVE_MAX_STRING_BYTES,
        }
    }
}

macro_rules! native_limit {
    ($(#[$meta:meta])* $field:ident, $setter:ident, $name:literal) => {
        $(#[$meta])*
        pub const fn $field(&self) -> usize {
            self.$field
        }

        #[doc = concat!("Sets [`Self::", stringify!($field), "`].")]
        ///
        /// # Errors
        ///
        /// [`DiagnosticKind::Limit`] when the bound is zero.
        pub fn $setter(mut self, $field: usize) -> Result<Self, FormatError> {
            if $field == 0 {
                return Err(FormatError::parse(
                    Format::Native,
                    DiagnosticKind::Limit,
                    concat!("The ", $name, " is 0. Set a positive limit."),
                ));
            }
            self.$field = $field;
            Ok(self)
        }
    };
}

impl NativeReadOptions {
    native_limit!(
        /// Maximum bytes read, trailer included; 64 GiB by default.
        max_input_bytes,
        with_max_input_bytes,
        "input size limit"
    );
    native_limit!(
        /// Maximum atoms of one topology; 100,000,000 by default.
        max_atoms,
        with_max_atoms,
        "atom limit"
    );
    native_limit!(
        /// Maximum bonds of one topology; 200,000,000 by default.
        max_bonds,
        with_max_bonds,
        "bond limit"
    );
    native_limit!(
        /// Maximum geometries of a structure set, including geometries a
        /// record stores only the number of.
        ///
        /// It also bounds every other stored list that atoms or bonds do not
        /// bound: property columns and owner values, and hierarchy chains
        /// and residues. 100,000,000 by default.
        max_items,
        with_max_items,
        "item limit"
    );
    native_limit!(
        /// Maximum bytes of one stored string; 1 MiB by default.
        max_string_bytes,
        with_max_string_bytes,
        "string size limit"
    );
}

#[cfg(test)]
mod tests;
