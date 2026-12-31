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

pub use crate::io::smiles::{
    read, records, write, write_to, SmilesRead, SmilesReadOptions, SmilesRecords, SmilesSource,
    SmilesWriteMode, SmilesWriteOptions,
};
