//! Reading Molfiles, and writing them as V2000 or V3000.
//!
//! [`read`] reads one Molfile as a
//! [`Structure`](kekule_core::structure::Structure) whose atoms keep the order
//! of the atom block. [`read_record`] also gives the header, the source lines
//! of atoms and bonds, and the issues reading found, as a [`MolfileRead`].
//! Writing fails for chemistry that the chosen version cannot represent.
//!
//! ```
//! use kekule::{molfile, smiles};
//!
//! let ethanol = smiles::read("CCO")?;
//! let (text, _) = molfile::write(&ethanol)?;
//! let read = molfile::read_record(&text)?;
//! assert_eq!(read.structure.atom_count(), 3);
//! assert_eq!(read.structure.topology().molecule_count(), 1);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
// Molfile: reading V2000 and V3000 connection tables, of Molfiles and SDF
// records, and writing.
pub(super) mod document;
pub(crate) mod entry_points;
pub(super) mod interpret;
mod v2000;
mod v3000;

pub(super) mod write;

pub(crate) use document::parse_molfile_document;
pub use document::{
    MolfileReadOptions, MolfileUnsupported, MolfileUnsupportedContent, MolfileVersion,
};
pub use interpret::MolfileRead;
pub(crate) use write::{write_molfile, write_molfile_to};
pub use write::{MolfileSource, MolfileWriteOptions, MolfileWriteVersion};

pub use entry_points::{read, read_record, read_record_with};
pub use entry_points::{write, write_with};
pub use entry_points::{write_to, write_to_with};
