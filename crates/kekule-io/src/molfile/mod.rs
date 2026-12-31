//! Molfile reading and V2000/V3000 writing.
//!
//! [`read`] reads one Molfile as a
//! [`MolfileRead`]: one geometry-bearing [`kekule_core::structure::Structure`]
//! whose topology keeps the atom-block order, with the header, the source
//! lines of atoms and bonds, and the issues. Writers reject chemistry that
//! the selected Molfile version cannot represent.
//!
//! ```
//! use kekule::{molfile, smiles};
//!
//! let ethanol = smiles::read("CCO", &Default::default())?.topology;
//! let (text, _) = molfile::write(&ethanol, Default::default())?;
//! let read = molfile::read(&text, &Default::default())?;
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

#[cfg(test)]
mod tests;
pub(super) mod write;

pub(crate) use document::parse_molfile_document;
pub use document::{
    MolfileReadOptions, MolfileUnsupported, MolfileUnsupportedContent, MolfileVersion,
};
pub use interpret::MolfileRead;
pub(crate) use write::{write_molfile, write_molfile_to};
pub use write::{MolfileSource, MolfileWriteOptions, MolfileWriteVersion};

pub use entry_points::read;
pub use entry_points::write;
pub use entry_points::write_to;
