//! Kekule's native binary serialization: exact, versioned persistence.
//!
//! Scientific formats exchange chemistry with other tools; they are not exact
//! persistence. The native format stores one
//! [`Topology`], [`Structure`],
//! [`StructureSet`], or [`MultiTopologySet`] losslessly: represented
//! chemistry and stereo at their indices, the chain and residue hierarchy
//! with every source label and both atom-name columns, properties at every
//! scope, coordinates as exact bits, and every structure,
//! geometry, and structure set field. A structure or structure
//! set may carry its source's provenance: write a
//! [`StructureInterpretation`]
//! or [`StructureSetInterpretation`],
//! whose reports are not stored, or pair a structure or set with provenance
//! held apart through [`NativeSource::sourced_structure`]
//! and [`NativeSource::sourced_structure_set`],
//! and read them back with
//! [`NativeObject::into_sourced_structure`]
//! or [`NativeObject::into_sourced_structure_set`].
//! Analysis results such as weights and
//! clusterings are not native objects; their owners persist them.
//! Perception, molecules, and classes are derived, so they are not stored: a
//! decoded topology has no perception, and derives them on request.
//!
//! [`native::write_to`](crate::native::write_to) streams to a [`std::io::Write`] and [`native::read`](crate::native::read) reads exactly one
//! object from a [`std::io::Read`]; neither buffers the caller's I/O, so wrap
//! unbuffered files in [`std::io::BufWriter`] or [`std::io::BufReader`].
//! Objects written one after another to a stream read back through
//! [`native::objects`](crate::native::objects).
//! Decoding validates untrusted input under the resource limits of
//! [`NativeReadOptions`] and builds the topology through the same checked
//! editor as every reader, failing with a
//! [`FormatError`], never a panic. A decoded
//! topology keeps every stored index and has a new layout. The writer writes
//! [`NATIVE_FORMAT_VERSION`], and the reader reads the versions from
//! [`NATIVE_FORMAT_OLDEST`] to it; before the first release the format
//! changes freely. The byte layout is specified in `docs/native-format.md`.
//!
//! A file in the native format ends in `.kekule`
//! ([`NATIVE_FILE_EXTENSION`]). [`native::inspect`](crate::native::inspect)
//! lists a file's header, chunks, and checksum without decoding its object,
//! also for files this Kekule does not read, and names the Kekule version
//! that wrote it; the `native_inspect` example prints it.
//!
//! ```
//! use kekule::native;
//! use kekule::smiles;
//!
//! let topology = smiles::read("c1ccccc1O.[Na+].[Cl-]")?;
//! let bytes = native::write(&topology)?;
//! let decoded = native::read(bytes.as_slice())?.into_topology()?;
//! assert_eq!(decoded, topology);
//! assert_eq!(decoded.properties(), topology.properties());
//! // A decoded topology has a layout of its own and no stored perception.
//! assert!(!decoded.shares_layout(&topology));
//! assert_eq!(decoded.molecule_count(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
// Kekule's native binary serialization: exact, versioned persistence of one
// topology, structure, structure set, or multi-topology set, and of a
// structure or structure set with its source's provenance.
//
// The byte layout is specified in `docs/native-format.md`; the encoder and
// decoder here implement that specification and nothing else.
mod chunks;
mod decode;
mod encode;
pub(crate) mod entry_points;
mod error;
mod inspect;
mod objects;
mod restore;

use kekule_core::diagnostics::{DiagnosticKind, Format, FormatError};
use kekule_core::structure::{MultiTopologySet, Structure, StructureSet};
use kekule_core::topology::Topology;
use kekule_io::formats::{StructureInterpretation, StructureSetInterpretation};
use kekule_io::provenance::{SourcedStructure, SourcedStructureSet, StructureProvenance};

pub(crate) use decode::read_native;
pub(crate) use encode::{write_native, write_native_to};
pub use error::{NativeKind, NativeReadErrorKind};
pub(crate) use inspect::inspect_native;
pub use inspect::{NativeChunkSummary, NativeInspection, NativeInspectionEnd};
pub use objects::NativeObjects;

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
pub const NATIVE_FORMAT_VERSION: u32 = 3;

/// The oldest native format version this crate reads. Before 1.0 it rises
/// with every break; from 1.0 it never rises.
pub const NATIVE_FORMAT_OLDEST: u32 = 3;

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
            Self::MultiTopologySet => 4,
        }
    }

    /// The kind of header code `code`, or `None` for an unknown code. A
    /// structure or structure set code gives the kind without provenance.
    pub(super) const fn from_code(code: u8) -> Option<Self> {
        Some(match code {
            1 => Self::Topology,
            2 => Self::Structure,
            3 => Self::StructureSet,
            4 => Self::MultiTopologySet,
            _ => return None,
        })
    }

    /// The largest header code a reader knows.
    pub(super) const NEWEST_CODE: u8 = 4;

    /// The kind as a noun phrase with an indefinite article, such as "a
    /// structure with provenance".
    fn with_article(self) -> String {
        format!("a {self}")
    }
}

/// The object a native writer encodes, borrowed from its owner.
///
/// Converts from a borrowed [`Topology`], [`Structure`],
/// [`StructureSet`], [`MultiTopologySet`], [`SourcedStructure`],
/// [`SourcedStructureSet`], [`StructureInterpretation`], or
/// [`StructureSetInterpretation`]. The report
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
    MultiTopologySet(&'a MultiTopologySet),
}

impl<'a> NativeSource<'a> {
    /// A structure with its source's provenance.
    ///
    /// The provenance is stored as it is. Its IDs name atoms, chains, and
    /// residues of the structure, and writing fails with
    /// [`DiagnosticKind::Inconsistent`] when it names one the structure
    /// lacks, or a symmetry operation its crystal lacks, as
    /// [`SourcedStructure::from_parts`](kekule_io::provenance::SourcedStructure::from_parts)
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
            NativeContent::MultiTopologySet(_) => NativeKind::MultiTopologySet,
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

native_source_from!(Topology, Structure, StructureSet, MultiTopologySet);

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
    /// A set of geometries under several topologies. Each topology has a
    /// layout of its own, also those that shared one when written.
    MultiTopologySet(Box<MultiTopologySet>),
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
            Self::MultiTopologySet(_) => NativeKind::MultiTopologySet,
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

    /// The decoded multi-topology set.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`NativeReadErrorKind::Kind`] when the object is of another kind, such
    /// as a structure set, which converts into a [`MultiTopologySet`].
    pub fn into_multi_topology_set(self) -> Result<MultiTopologySet, FormatError> {
        match self {
            Self::MultiTopologySet(value) => Ok(*value),
            other => Err(other.kind_error(NativeKind::MultiTopologySet)),
        }
    }
}

/// Options and resource limits of the native reader.
///
/// Declared counts are checked against these limits before anything is
/// allocated; exceeding one is a [`FormatError`] of kind
/// [`DiagnosticKind::Limit`] carrying
/// [`LimitExceeded`](kekule_core::diagnostics::LimitExceeded).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NativeReadOptions {
    /// Maximum bytes read, trailer included, at least 1; 64 GiB by default.
    pub max_input_bytes: usize,
    /// Maximum atoms of one topology, at least 1; 100,000,000 by default.
    pub max_atoms: usize,
    /// Maximum bonds of one topology, at least 1; 200,000,000 by default.
    pub max_bonds: usize,
    /// Maximum geometries of a structure set or multi-topology set, and
    /// topologies of the latter, including those a record stores only the
    /// number of.
    ///
    /// It also bounds every other stored list that atoms or bonds do not
    /// bound: property columns and owner values, and hierarchy chains
    /// and residues. At least 1; 100,000,000 by default.
    pub max_items: usize,
    /// Maximum bytes of one stored string, at least 1; 1 MiB by default.
    pub max_string_bytes: usize,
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

impl NativeReadOptions {
    /// Fails with [`DiagnosticKind::Limit`] for a bound of zero.
    pub(super) fn check(&self) -> Result<(), FormatError> {
        for (bound, name) in [
            (self.max_input_bytes, "input size limit"),
            (self.max_atoms, "atom limit"),
            (self.max_bonds, "bond limit"),
            (self.max_items, "item limit"),
            (self.max_string_bytes, "string size limit"),
        ] {
            if bound == 0 {
                return Err(FormatError::parse(
                    Format::Native,
                    DiagnosticKind::Limit,
                    format!("The {name} is 0. Set a positive limit."),
                ));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;

pub use entry_points::inspect;
pub use entry_points::{objects, objects_with};
pub use entry_points::{read, read_with};
pub use entry_points::{write, write_to};
