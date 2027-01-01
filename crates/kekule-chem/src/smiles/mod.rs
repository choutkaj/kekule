//! SMILES reading and topology writing.
//!
//! [`read()`] reads one record as a topology whose connected components are
//! its molecules, atoms in source order, without perception.
//! [`read_record()`] also gives the record's name, and [`records()`] streams
//! the records of a `.smi` file. [`write()`] writes a topology or one of its
//! molecules as canonical SMILES, and [`write_with()`] as ordinary or
//! isomeric SMILES too.
//!
//! ```
//! use kekule::smiles;
//!
//! let topology = smiles::read("CCO.[Na+].[Cl-]")?;
//! assert_eq!(topology.molecule_count(), 3);
//! let ethanol = topology.molecules().next().unwrap();
//! assert_eq!(ethanol.atom_count(), 3);
//! assert_eq!(smiles::write(ethanol)?, "CCO");
//! assert_eq!(smiles::write(&topology)?, "CCO.[Cl-].[Na+]");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
// SMILES and CXSMILES: reading one record into one topology, and
// ordinary, isomeric, and canonical writing.
mod canonical;
mod cx;
mod emit;
mod entry_points;
mod interpret;
mod parse;
mod write;

/// The write failures of the SMILES writers.
const SMILES_WRITE: kekule_core::diagnostics::WriteErrors =
    kekule_core::diagnostics::WriteErrors::new(kekule_core::diagnostics::Format::Smiles);

pub use entry_points::{
    read, read_record, read_record_with, records, records_with, write, write_to, write_to_with,
    write_with, SmilesRead, SmilesSource, SmilesWriteMode, SmilesWriteOptions,
};
#[doc(hidden)]
pub use parse::parses_as_smiles_record;
pub use parse::{SmilesReadOptions, SmilesRecords};

#[cfg(test)]
mod tests;
