//! Molfile: reading V2000 and V3000 connection tables, of Molfiles and SDF
//! records, and writing.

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
