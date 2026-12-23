//! Kekule's native binary serialization: exact, versioned persistence of one
//! molecule, topology, structure, structure set, weights, or clustering, and
//! of a structure or structure set with its source's provenance.
//!
//! The byte layout is specified in `docs/native-format.md`; the encoder and
//! decoder here implement that specification and nothing else.

mod chunks;
mod crc;
mod decode;
mod description;
mod encode;
pub(crate) mod entry_points;
mod inspect;
mod restore;

use std::fmt;

use crate::clustering::Clustering;
use crate::diagnostics::{DiagnosticKind, Format, FormatError, FormatErrorDetail};
use crate::io::{
    SourcedStructure, SourcedStructureSet, StructureInterpretation, StructureProvenance,
    StructureSetInterpretation,
};
use crate::molecule::Molecule;
use crate::statistics::Weights;
use crate::structure::{Structure, StructureSet};
use crate::topology::Topology;

pub(crate) use decode::read_native;
pub use description::StructureSetDescription;
pub(crate) use encode::{write_native, write_native_to};
pub(crate) use inspect::inspect_native;
pub use inspect::{NativeChunkSummary, NativeInspection, NativeInspectionEnd};

/// The file name extension of a file in the native format, without its dot.
/// Readers identify the format by [`NATIVE_MAGIC`], not by the name.
pub const NATIVE_FILE_EXTENSION: &str = "kekule";

/// The eight bytes every native input starts with.
///
/// The non-ASCII first byte and the CR LF, EOF, and LF bytes detect
/// text-mode transfer damage, as in PNG.
pub const NATIVE_MAGIC: [u8; 8] = [0x8B, b'K', b'E', b'K', 0x0D, 0x0A, 0x1A, 0x0A];

/// The magic of the pre-release native format, which is no longer read.
const PRE_RELEASE_MAGIC: [u8; 8] = [0x89, b'K', b'E', b'K', 0x0D, 0x0A, 0x1A, 0x0A];

/// The native format version this crate writes, and the newest it reads.
///
/// New data is a new chunk, field, or code and keeps the version; only a
/// change of the container itself would raise it.
pub const NATIVE_FORMAT_VERSION: u32 = 1;

/// The oldest native format version this crate reads. Once a version is
/// released, it never rises.
pub const NATIVE_FORMAT_OLDEST: u32 = 1;

/// Default [`NativeReadOptions::max_input_bytes`]: 64 GiB.
pub const DEFAULT_NATIVE_MAX_INPUT_BYTES: usize = 64 << 30;
/// Default [`NativeReadOptions::max_atoms`].
pub const DEFAULT_NATIVE_MAX_ATOMS: usize = 100_000_000;
/// Default [`NativeReadOptions::max_bonds`].
pub const DEFAULT_NATIVE_MAX_BONDS: usize = 200_000_000;
/// Default [`NativeReadOptions::max_items`].
pub const DEFAULT_NATIVE_MAX_ITEMS: usize = 100_000_000;
/// Default [`NativeReadOptions::max_string_bytes`]: 1 MiB.
pub const DEFAULT_NATIVE_MAX_STRING_BYTES: usize = 1 << 20;

/// The kind of object a native input holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum NativeKind {
    /// A [`Molecule`].
    Molecule,
    /// A [`Topology`].
    Topology,
    /// A [`Structure`].
    Structure,
    /// A [`Structure`] with its source's provenance, a
    /// [`SourcedStructure`].
    SourcedStructure,
    /// A [`StructureSet`], with its geometries or with only their number
    /// ([`StructureSetDescription`]).
    StructureSet,
    /// A [`StructureSet`] with one provenance per geometry, a
    /// [`SourcedStructureSet`].
    SourcedStructureSet,
    /// The [`Weights`] of a structure set's geometries.
    Weights,
    /// A [`Clustering`] of a structure set's geometries.
    Clustering,
}

impl NativeKind {
    /// The header's object kind. A structure or structure set with provenance
    /// shares the code of one without; its `PROV` chunks tell them apart.
    pub(super) const fn code(self) -> u8 {
        match self {
            Self::Molecule => 1,
            Self::Topology => 2,
            Self::Structure | Self::SourcedStructure => 3,
            Self::StructureSet | Self::SourcedStructureSet => 4,
            Self::Weights => 5,
            Self::Clustering => 6,
        }
    }

    /// The kind of header code `code`, or `None` for an unknown code. A
    /// structure or structure set code gives the kind without provenance.
    pub(super) const fn from_code(code: u8) -> Option<Self> {
        Some(match code {
            1 => Self::Molecule,
            2 => Self::Topology,
            3 => Self::Structure,
            4 => Self::StructureSet,
            5 => Self::Weights,
            6 => Self::Clustering,
            _ => return None,
        })
    }

    /// The largest header code a reader knows.
    pub(super) const NEWEST_CODE: u8 = 6;

    /// The kind as a noun phrase, with an indefinite article where it takes
    /// one, such as "a structure with provenance" or "weights".
    fn with_article(self) -> String {
        match self {
            Self::Weights => self.to_string(),
            _ => format!("a {self}"),
        }
    }
}

impl fmt::Display for NativeKind {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Molecule => "molecule",
            Self::Topology => "topology",
            Self::Structure => "structure",
            Self::SourcedStructure => "structure with provenance",
            Self::StructureSet => "structure set",
            Self::SourcedStructureSet => "structure set with provenance",
            Self::Weights => "weights",
            Self::Clustering => "clustering",
        })
    }
}

/// The object a native writer encodes, borrowed from its owner.
///
/// Converts from a borrowed [`Molecule`], [`Topology`], [`Structure`],
/// [`StructureSet`], [`StructureSetDescription`], [`Weights`],
/// [`Clustering`], [`SourcedStructure`], [`SourcedStructureSet`],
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
    Molecule(&'a Molecule),
    Topology(&'a Topology),
    Structure(&'a Structure),
    SourcedStructure(&'a Structure, &'a StructureProvenance),
    StructureSet(&'a StructureSet),
    SourcedStructureSet(&'a StructureSet, &'a [StructureProvenance]),
    StructureSetDescription(&'a StructureSetDescription),
    Weights(&'a Weights),
    Clustering(&'a Clustering),
}

impl<'a> NativeSource<'a> {
    /// A structure with its source's provenance.
    ///
    /// The provenance is stored as it is. Its IDs name atoms, chains, and
    /// residues of the structure.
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
    /// one provenance per geometry.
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
            NativeContent::Molecule(_) => NativeKind::Molecule,
            NativeContent::Topology(_) => NativeKind::Topology,
            NativeContent::Structure(_) => NativeKind::Structure,
            NativeContent::SourcedStructure(..) => NativeKind::SourcedStructure,
            NativeContent::StructureSet(_) | NativeContent::StructureSetDescription(_) => {
                NativeKind::StructureSet
            }
            NativeContent::SourcedStructureSet(..) => NativeKind::SourcedStructureSet,
            NativeContent::Weights(_) => NativeKind::Weights,
            NativeContent::Clustering(_) => NativeKind::Clustering,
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

native_source_from!(
    Molecule,
    Topology,
    Structure,
    StructureSet,
    StructureSetDescription,
    Weights,
    Clustering
);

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
/// new publication with a fresh layout identity and the stored semantic IDs.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum NativeObject {
    /// A molecule.
    Molecule(Box<Molecule>),
    /// A topology.
    Topology(Topology),
    /// A structure with its topology.
    Structure(Structure),
    /// A structure with its topology and its source's provenance.
    SourcedStructure(Box<SourcedStructure>),
    /// A structure set with its topology and geometries.
    StructureSet(StructureSet),
    /// A structure set with its topology and one provenance per geometry.
    SourcedStructureSet(Box<SourcedStructureSet>),
    /// A structure set record that stores the number of its geometries, not the
    /// geometries: its topology, properties, and order.
    StructureSetDescription(Box<StructureSetDescription>),
    /// The weights of a structure set's geometries.
    Weights(Box<Weights>),
    /// A clustering of a structure set's geometries.
    Clustering(Box<Clustering>),
}

impl NativeObject {
    /// The kind of this object.
    pub const fn kind(&self) -> NativeKind {
        match self {
            Self::Molecule(_) => NativeKind::Molecule,
            Self::Topology(_) => NativeKind::Topology,
            Self::Structure(_) => NativeKind::Structure,
            Self::SourcedStructure(_) => NativeKind::SourcedStructure,
            Self::StructureSet(_) | Self::StructureSetDescription(_) => NativeKind::StructureSet,
            Self::SourcedStructureSet(_) => NativeKind::SourcedStructureSet,
            Self::Weights(_) => NativeKind::Weights,
            Self::Clustering(_) => NativeKind::Clustering,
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
        .with_detail(FormatErrorDetail::NativeKind { expected, found })
    }

    /// The decoded molecule.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`FormatErrorDetail::NativeKind`] when the object is of another kind.
    pub fn into_molecule(self) -> Result<Molecule, FormatError> {
        match self {
            Self::Molecule(value) => Ok(*value),
            other => Err(other.kind_error(NativeKind::Molecule)),
        }
    }

    /// The decoded topology.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`FormatErrorDetail::NativeKind`] when the object is of another kind.
    pub fn into_topology(self) -> Result<Topology, FormatError> {
        match self {
            Self::Topology(value) => Ok(value),
            other => Err(other.kind_error(NativeKind::Topology)),
        }
    }

    /// The decoded structure, of a structure or of one with provenance,
    /// which it drops.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`FormatErrorDetail::NativeKind`] when the object is of another kind.
    pub fn into_structure(self) -> Result<Structure, FormatError> {
        match self {
            Self::Structure(value) => Ok(value),
            Self::SourcedStructure(value) => Ok(value.into_structure()),
            other => Err(other.kind_error(NativeKind::Structure)),
        }
    }

    /// The decoded structure with its source's provenance.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`FormatErrorDetail::NativeKind`] when the object is of another kind,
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
    /// [`FormatErrorDetail::NativeKind`] when the object is of another kind,
    /// and with [`FormatErrorDetail::NativeExternalGeometries`] for a record
    /// that stores its geometries elsewhere.
    pub fn into_structure_set(self) -> Result<StructureSet, FormatError> {
        match self {
            Self::StructureSet(value) => Ok(value),
            Self::SourcedStructureSet(value) => Ok(value.into_structure_set()),
            Self::StructureSetDescription(description) => Err(external_geometries(&description)),
            other => Err(other.kind_error(NativeKind::StructureSet)),
        }
    }

    /// The decoded weights.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`FormatErrorDetail::NativeKind`] when the object is of another kind.
    pub fn into_weights(self) -> Result<Weights, FormatError> {
        match self {
            Self::Weights(weights) => Ok(*weights),
            other => Err(other.kind_error(NativeKind::Weights)),
        }
    }

    /// The decoded clustering.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`FormatErrorDetail::NativeKind`] when the object is of another kind.
    pub fn into_clustering(self) -> Result<Clustering, FormatError> {
        match self {
            Self::Clustering(clustering) => Ok(*clustering),
            other => Err(other.kind_error(NativeKind::Clustering)),
        }
    }

    /// The decoded structure set with one provenance per geometry.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`FormatErrorDetail::NativeKind`] when the object is of another kind,
    /// such as a structure set stored without provenance.
    pub fn into_sourced_structure_set(self) -> Result<SourcedStructureSet, FormatError> {
        match self {
            Self::SourcedStructureSet(value) => Ok(*value),
            other => Err(other.kind_error(NativeKind::SourcedStructureSet)),
        }
    }

    /// What the decoded structure set states besides its geometries: of a record
    /// that stores only their number, or of any structure set, whose geometries
    /// and provenance it drops.
    ///
    /// # Errors
    ///
    /// A [`FormatError`] of kind [`DiagnosticKind::Inconsistent`] with
    /// [`FormatErrorDetail::NativeKind`] when the object is no structure set.
    pub fn into_structure_set_description(self) -> Result<StructureSetDescription, FormatError> {
        match self {
            Self::StructureSetDescription(value) => Ok(*value),
            Self::StructureSet(set) => Ok(StructureSetDescription::of(&set)),
            Self::SourcedStructureSet(value) => {
                Ok(StructureSetDescription::of(value.structure_set()))
            }
            other => Err(other.kind_error(NativeKind::StructureSet)),
        }
    }
}

fn external_geometries(description: &StructureSetDescription) -> FormatError {
    let geometries = description.geometry_count();
    FormatError::interpret(
        Format::Native,
        DiagnosticKind::Inconsistent,
        format!(
            "The input's structure set stores its {} elsewhere.",
            crate::diagnostics::counted(geometries, "geometry", "geometries")
        ),
    )
    .with_detail(FormatErrorDetail::NativeExternalGeometries { geometries })
}

/// Options of the native writer.
///
/// The default stores every installed perception section, so a reader can
/// reinstall it instead of perceiving again.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NativeWriteOptions {
    perception: bool,
}

impl Default for NativeWriteOptions {
    fn default() -> Self {
        Self { perception: true }
    }
}

impl NativeWriteOptions {
    /// Whether every installed perception section is stored with its
    /// provenance. Installed valence is stored either way, so the inferred
    /// hydrogen counts a user saw survive a later change of the valence
    /// model.
    pub const fn perception(&self) -> bool {
        self.perception
    }

    /// Sets [`Self::perception`]. Without perception a reader restores
    /// represented chemistry and valence, and perceives the rest on demand.
    #[must_use]
    pub const fn with_perception(mut self, perception: bool) -> Self {
        self.perception = perception;
        self
    }
}

/// Options and resource limits of the native reader.
///
/// Declared counts are checked against these limits before anything is
/// allocated; exceeding one is a [`FormatError`] of kind
/// [`DiagnosticKind::Limit`] carrying
/// [`LimitExceeded`](crate::diagnostics::LimitExceeded).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NativeReadOptions {
    perception: bool,
    max_input_bytes: usize,
    max_atoms: usize,
    max_bonds: usize,
    max_items: usize,
    max_string_bytes: usize,
}

impl Default for NativeReadOptions {
    fn default() -> Self {
        Self {
            perception: true,
            max_input_bytes: DEFAULT_NATIVE_MAX_INPUT_BYTES,
            max_atoms: DEFAULT_NATIVE_MAX_ATOMS,
            max_bonds: DEFAULT_NATIVE_MAX_BONDS,
            max_items: DEFAULT_NATIVE_MAX_ITEMS,
            max_string_bytes: DEFAULT_NATIVE_MAX_STRING_BYTES,
        }
    }
}

fn nonzero_option(name: &str, value: usize) -> Result<(), FormatError> {
    if value == 0 {
        return Err(FormatError::parse(
            Format::Native,
            DiagnosticKind::Limit,
            format!(
                "The {} is 0. Set a positive limit.",
                match name {
                    "max_input_bytes" => "input size limit",
                    "max_atoms" => "atom limit",
                    "max_bonds" => "bond limit",
                    "max_items" => "item limit",
                    "max_string_bytes" => "string size limit",
                    _ => "limit",
                }
            ),
        ));
    }
    Ok(())
}

macro_rules! native_limit {
    ($(#[$meta:meta])* $field:ident, $setter:ident) => {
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
            nonzero_option(stringify!($field), $field)?;
            self.$field = $field;
            Ok(self)
        }
    };
}

impl NativeReadOptions {
    /// Whether stored perception is installed rather than skipped. Each
    /// stored section is checked against the decoded chemistry as
    /// [`Molecule::install_perception`](crate::molecule::Molecule::install_perception)
    /// checks it; a section that fails is discarded, never failing the
    /// read.
    pub const fn perception(&self) -> bool {
        self.perception
    }

    /// Sets [`Self::perception`].
    #[must_use]
    pub const fn with_perception(mut self, perception: bool) -> Self {
        self.perception = perception;
        self
    }

    native_limit!(
        /// Maximum bytes read, trailer included.
        max_input_bytes,
        with_max_input_bytes
    );
    native_limit!(
        /// Maximum atoms of one molecule or topology, counting every instance
        /// of a reused definition.
        max_atoms,
        with_max_atoms
    );
    native_limit!(
        /// Maximum bonds of one molecule or topology, counting every instance
        /// of a reused definition.
        max_bonds,
        with_max_bonds
    );
    native_limit!(
        /// Maximum geometries of a structure set, including geometries a
        /// record stores only the number of, and geometries of weights or a
        /// clustering. Also the maximum clusters of a clustering.
        ///
        /// It also bounds every other stored list that atoms or bonds do not
        /// bound: property columns and owner values, hierarchy chains and
        /// residues, and the residues listed by all chains together.
        max_items,
        with_max_items
    );
    native_limit!(
        /// Maximum bytes of one stored string.
        max_string_bytes,
        with_max_string_bytes
    );
}

#[cfg(test)]
mod tests;
