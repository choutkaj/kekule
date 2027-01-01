//! Structural mmCIF parsing, interpretation, and writing.
//!
//! Each data block is interpreted on its own: one selected coordinate model
//! gives a [`kekule_core::structure::Structure`], and the compatible coordinate
//! models of one block a [`kekule_core::structure::StructureSet`]. Writers derive
//! entity kinds from canonical topology classification unless a source
//! carries its provenance or explicit classifications.
//!
//! Interpretation keeps selected `_atom_site` rows in source order as atom
//! order, and writers emit `_atom_site` rows in atom order, so coordinate
//! files in the same order address the same atoms after a round trip.
//!
//! ```
//! use kekule::mmcif;
//!
//! let text = "\
//! data_water
//! loop_
//! _atom_site.group_PDB
//! _atom_site.id
//! _atom_site.type_symbol
//! _atom_site.label_atom_id
//! _atom_site.label_comp_id
//! _atom_site.label_asym_id
//! _atom_site.label_entity_id
//! _atom_site.label_seq_id
//! _atom_site.Cartn_x
//! _atom_site.Cartn_y
//! _atom_site.Cartn_z
//! _atom_site.auth_seq_id
//! _atom_site.auth_asym_id
//! _atom_site.pdbx_PDB_model_num
//! HETATM 1 O O   HOH A 1 . 0.000 0.000 0.000 1 A 1
//! HETATM 2 H H1  HOH A 1 . 0.960 0.000 0.000 1 A 1
//! HETATM 3 H H2  HOH A 1 . -0.240 0.930 0.000 1 A 1
//! ";
//! let document = mmcif::parse(text)?;
//! let interpretation = document.interpret()?;
//! assert_eq!(interpretation.structure().atom_count(), 3);
//!
//! let (written, report) = mmcif::write([interpretation.structure()])?;
//! assert!(report.omissions.is_empty());
//! let reread = mmcif::parse(&written)?.interpret()?;
//! assert_eq!(reread.structure().atom_count(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
// mmCIF: interpretation of parsed documents, which is shared with PDB in
// `io::macromolecular`, and writing.
pub(crate) mod cif;
pub(crate) mod entry_points;
mod interpret;
pub(super) mod write;

pub use write::MmcifEntities;
pub use write::{
    MmcifBlockSource, MmcifEntityClassifications, MmcifSharedCategory, MmcifWriteErrorKind,
    MmcifWriteInput, MmcifWriteOptions,
};

#[cfg(test)]
mod tests;

pub use cif::MmcifBlock;
pub use cif::MmcifDocument;
pub use cif::MmcifEntry;
pub use cif::MmcifItem;
pub use cif::MmcifLoopTable;
pub use cif::MmcifParseOptions;
pub use cif::MmcifValue;
pub use entry_points::{
    parse, parse_reader, parse_reader_with, parse_with, read, write, write_to, write_to_with,
    write_with,
};
