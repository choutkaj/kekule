//! The terms native failures name: the kinds of object a native input holds,
//! and the typed detail of native read failures.
use std::fmt;

#[cfg(doc)]
use crate::{
    clustering::Clustering,
    diagnostics::{DiagnosticKind, FormatError},
    macromolecular::{SourcedStructure, SourcedStructureSet},
    molecule::Molecule,
    statistics::Weights,
    structure::{Structure, StructureSet, StructureSetDescription},
    topology::Topology,
};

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

/// A failure specific to reading native input: the typed
/// [`format_detail`](FormatError::format_detail) of a native
/// [`FormatError`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum NativeReadErrorKind {
    /// The input does not start with the native format's magic bytes; the
    /// kind is [`DiagnosticKind::Syntax`].
    Magic,
    /// The input starts with the magic bytes of the pre-release native
    /// format, which is no longer read; the kind is
    /// [`DiagnosticKind::Unsupported`].
    PreRelease,
    /// The input holds a critical chunk this reader does not know, written
    /// by a newer Kekule; the kind is [`DiagnosticKind::Unsupported`].
    Chunk {
        /// The chunk's four-letter tag.
        tag: [u8; 4],
    },
    /// The input is in a native format version above the newest this reader
    /// reads, so a newer Kekule wrote it; the kind is
    /// [`DiagnosticKind::Unsupported`].
    Version {
        /// The version the input declares.
        found: u32,
        /// The oldest version this reader reads.
        oldest: u32,
        /// The newest version this reader reads, the one its writer writes.
        newest: u32,
    },
    /// The input's checksum does not match its content; the kind is
    /// [`DiagnosticKind::Inconsistent`].
    Checksum {
        /// The checksum the input stores.
        stored: u32,
        /// The checksum of the content read.
        computed: u32,
    },
    /// The input holds a different kind of object than the projection
    /// requested; the kind is [`DiagnosticKind::Inconsistent`].
    Kind {
        /// The kind the projection requires.
        expected: NativeKind,
        /// The kind the input holds.
        found: NativeKind,
    },
    /// A structure set record stores its geometries elsewhere, so it has
    /// none to give; the kind is [`DiagnosticKind::Inconsistent`].
    ExternalGeometries {
        /// The number of geometries the record describes.
        geometries: usize,
    },
}
