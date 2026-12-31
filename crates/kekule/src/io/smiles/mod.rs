//! SMILES and CXSMILES: reading one record into one topology, and
//! ordinary, isomeric, and canonical writing.

mod canonical;
mod cx;
mod emit;
mod entry_points;
mod interpret;
mod parse;
mod write;

pub use entry_points::{
    read, records, write, write_to, SmilesRead, SmilesSource, SmilesWriteMode, SmilesWriteOptions,
};
pub(crate) use parse::parse_smiles_record;
pub use parse::{SmilesReadOptions, SmilesRecords};

#[cfg(test)]
mod tests;
