//! Kekule's native binary serialization: exact, versioned persistence.
//!
//! Scientific formats exchange chemistry with other tools; they are not exact
//! persistence. The native format stores one
//! [`Topology`](crate::topology::Topology), [`Structure`](crate::structure::Structure),
//! or [`StructureSet`](crate::structure::StructureSet) losslessly: represented
//! chemistry and stereo at their indices, the chain and residue hierarchy
//! with every source label and both atom-name columns, properties at every
//! scope with units, coordinates as exact bits, and every structure,
//! geometry, order, and column field. A structure or structure
//! set may carry its source's provenance: write a
//! [`StructureInterpretation`](crate::formats::StructureInterpretation)
//! or [`StructureSetInterpretation`](crate::formats::StructureSetInterpretation),
//! whose reports are not stored, or pair a structure or set with provenance
//! held apart through [`NativeSource::sourced_structure`]
//! and [`NativeSource::sourced_structure_set`],
//! and read them back with
//! [`NativeObject::into_sourced_structure`]
//! or [`NativeObject::into_sourced_structure_set`].
//! A [`StructureSetDescription`](crate::structure::StructureSetDescription) stores a structure
//! set whose geometries are kept elsewhere: its topology, properties, order,
//! and the number of its geometries. Analysis results such as weights and
//! clusterings are not native objects; their owners persist them.
//! Perception, molecules, and classes are derived, so they are not stored: a
//! decoded topology has no perception, and derives them on request.
//!
//! [`native::write_to`](crate::native::write_to) streams to a [`std::io::Write`] and [`native::read`](crate::native::read) reads exactly one
//! object from a [`std::io::Read`]; neither buffers the caller's I/O, so wrap
//! unbuffered files in [`std::io::BufWriter`] or [`std::io::BufReader`].
//! Decoding validates untrusted input under the resource limits of
//! [`NativeReadOptions`] and builds the topology through the same checked
//! editor as every reader, failing with a
//! [`FormatError`](crate::diagnostics::FormatError), never a panic. A decoded
//! topology keeps every stored index and has a new layout. The writer writes
//! [`NATIVE_FORMAT_VERSION`], and the reader reads the versions from
//! [`NATIVE_FORMAT_OLDEST`] to it; before the first release the format
//! changes freely. The byte layout is specified in `docs/native-format.md`.
//!
//! A file in the native format ends in `.kekule`
//! ([`NATIVE_FILE_EXTENSION`]). [`native::inspect`](crate::native::inspect)
//! lists a file's header, chunks, and checksum without decoding its object,
//! also for files this Kekule does not read; the `native_inspect` example
//! prints it.
//!
//! ```
//! use kekule::native::{self, NativeReadOptions, NativeWriteOptions};
//! use kekule::smiles;
//!
//! let topology = smiles::to_topology("c1ccccc1O.[Na+].[Cl-]")?;
//! let bytes = native::write(&topology, NativeWriteOptions::default())?.0;
//! let decoded = native::read(bytes.as_slice(), NativeReadOptions::default())?.into_topology()?;
//! assert_eq!(decoded, topology);
//! assert_eq!(decoded.properties(), topology.properties());
//! // A decoded topology has a layout of its own and no stored perception.
//! assert!(!decoded.shares_layout(&topology));
//! assert_eq!(decoded.molecule_count(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub use crate::io::native::entry_points::{inspect, read, write, write_to};
pub use crate::io::{
    NativeChunkSummary, NativeInspection, NativeInspectionEnd, NativeKind, NativeObject,
    NativeReadErrorKind, NativeReadOptions, NativeSource, NativeWriteOptions,
    NATIVE_FILE_EXTENSION, NATIVE_FORMAT_OLDEST, NATIVE_FORMAT_VERSION,
};
