//! SMILES and CXSMILES: record parsing, interpretation into one
//! topology, and ordinary, isomeric, and canonical writing.

mod canonical;
mod cx;
mod emit;
mod entry_points;
mod interpret;
mod parse;
mod write;

pub use entry_points::{
    parse_reader, parse_str, records, to_topology, write, write_to, SmilesSource, SmilesWriteMode,
    SmilesWriteOptions,
};
pub use interpret::{
    SmilesAtomMapping, SmilesBondMapping, SmilesInterpretOptions, SmilesInterpretation,
    SmilesInterpretationReport,
};
pub use parse::{SmilesDocument, SmilesParseOptions, SmilesRecords};

#[cfg(test)]
mod tests;
