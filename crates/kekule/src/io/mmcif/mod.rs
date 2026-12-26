//! mmCIF: interpretation of parsed documents, which is shared with PDB in
//! `io::macromolecular`, and writing.

pub(crate) mod entry_points;
mod interpret;
pub(super) mod write;

pub(crate) use write::{write_mmcif, write_mmcif_to};
pub use write::{
    MmcifBlockSource, MmcifEntityClassifications, MmcifSharedCategory, MmcifWriteErrorKind,
    MmcifWriteOptions,
};

#[cfg(test)]
mod tests;
