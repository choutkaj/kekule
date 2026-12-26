//! PDB: record parsing and writing. Interpretation is shared with mmCIF in
//! `io::macromolecular`.

pub(super) mod document;
pub(crate) mod entry_points;
mod write;

pub(crate) use document::{
    parse_pdb_reader, parse_pdb_str, PdbAtom, PdbAtomKind, PdbConect, PdbPartner,
};
pub use document::{PdbDocument, PdbParseOptions};
pub(crate) use write::{write_pdb, write_pdb_to};
pub use write::{PdbChainIdPolicy, PdbSource, PdbWriteErrorKind, PdbWriteOptions};
