//! Kekule's native binary serialization: exact, versioned persistence.
//!
//! Scientific formats exchange chemistry with other tools; they are not exact
//! persistence. The native format stores one [`Molecule`](crate::molecule::Molecule),
//! [`Topology`](crate::topology::Topology), [`Structure`](crate::structure::Structure),
//! [`StructureSet`](crate::structure::StructureSet),
//! [`Weights`](crate::statistics::Weights), or
//! [`Clustering`](crate::clustering::Clustering) losslessly: represented
//! chemistry, definitions and instances, semantic IDs, dense order,
//! hierarchy, classifications with their explicit or inferred assignment,
//! properties at every scope with units, coordinates as exact bits, and every
//! structure, geometry, order, weight, and cluster field. A structure or structure
//! set may carry its source's provenance: write a
//! [`StructureInterpretation`](crate::macromolecular::StructureInterpretation)
//! or [`StructureSetInterpretation`](crate::macromolecular::StructureSetInterpretation),
//! whose reports are not stored, or pair a structure or set with provenance
//! held apart through [`NativeSource::sourced_structure`]
//! and [`NativeSource::sourced_structure_set`],
//! and read them back with
//! [`NativeObject::into_sourced_structure`]
//! or [`NativeObject::into_sourced_structure_set`].
//! A [`StructureSetDescription`](crate::structure::StructureSetDescription) stores a structure
//! set whose geometries are kept elsewhere: its topology, properties, order,
//! and the number of its geometries. Weights and a clustering beside such a
//! set are records of their own.
//! Installed perception is stored with its provenance unless
//! [`NativeWriteOptions::with_perception`]
//! omits it.
//!
//! [`native::write_to`](crate::native::write_to) streams to a [`std::io::Write`] and [`native::read`](crate::native::read) reads exactly one
//! object from a [`std::io::Read`]; neither buffers the caller's I/O, so wrap
//! unbuffered files in [`std::io::BufWriter`] or [`std::io::BufReader`].
//! Decoding validates untrusted input with a fixed set of structural restore
//! checks under the resource limits of [`NativeReadOptions`] and fails with a
//! [`FormatError`](crate::diagnostics::FormatError), never a panic. A file
//! that loads keeps loading when publication rules tighten. A decoded
//! topology keeps every semantic ID but is a new publication with a fresh
//! layout identity. The writer writes [`NATIVE_FORMAT_VERSION`], and the
//! reader reads every version from [`NATIVE_FORMAT_OLDEST`] on. The byte
//! layout and versioning policy are specified in `docs/native-format.md`.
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
//! let mut molecule = smiles::to_molecules("c1ccccc1O")?.remove(0);
//! molecule.perceive()?;
//! let bytes = native::write(&molecule, NativeWriteOptions::default())?;
//! let decoded = native::read(bytes.as_slice(), NativeReadOptions::default())?.into_molecule()?;
//! assert_eq!(decoded, molecule);
//! assert_eq!(decoded.perception(), molecule.perception());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub use crate::diagnostics::vocabulary::NativeKind;
pub use crate::io::native::entry_points::{inspect, read, write, write_to};
pub use crate::io::{
    NativeChunkSummary, NativeInspection, NativeInspectionEnd, NativeObject, NativeReadOptions,
    NativeSource, NativeWriteOptions, DEFAULT_NATIVE_MAX_ATOMS, DEFAULT_NATIVE_MAX_BONDS,
    DEFAULT_NATIVE_MAX_INPUT_BYTES, DEFAULT_NATIVE_MAX_ITEMS, DEFAULT_NATIVE_MAX_STRING_BYTES,
    NATIVE_FILE_EXTENSION, NATIVE_FORMAT_OLDEST, NATIVE_FORMAT_VERSION,
};
