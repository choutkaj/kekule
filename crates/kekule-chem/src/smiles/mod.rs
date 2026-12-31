//! SMILES reading and topology writing.
//!
//! [`read`] reads one record into a [`SmilesRead`]: one topology whose
//! connected components are its molecules, atoms in source order, without
//! perception. [`records`] streams the records of a `.smi` file.
//! [`write()`] writes a topology or one of its molecules as ordinary,
//! isomeric, or canonical SMILES.
//!
//! ```
//! use kekule::smiles::{self, SmilesWriteOptions};
//!
//! let topology = smiles::read("CCO.[Na+].[Cl-]", &Default::default())?.topology;
//! assert_eq!(topology.molecule_count(), 3);
//! let ethanol = topology.molecules().next().unwrap();
//! assert_eq!(ethanol.atom_count(), 3);
//! assert_eq!(smiles::write(ethanol, SmilesWriteOptions::ordinary())?.0, "CCO");
//! assert_eq!(smiles::write(&topology, SmilesWriteOptions::ordinary())?.0, "CCO.[Na+].[Cl-]");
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
    read, records, write, write_to, SmilesRead, SmilesSource, SmilesWriteMode, SmilesWriteOptions,
};
#[doc(hidden)]
pub use parse::parses_as_smiles_record;
pub use parse::{SmilesReadOptions, SmilesRecords};

#[cfg(test)]
mod tests;
