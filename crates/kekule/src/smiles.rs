//! SMILES parsing, interpretation, and topology writing.
//!
//! [`parse_str`] reads one record into a [`SmilesDocument`], and
//! [`SmilesDocument::interpret`] builds one topology from it;
//! [`to_topology`] does both. Connected components are molecules of the one
//! topology, atoms keep their source order, and no perception runs.
//! [`write()`] writes a topology or one of its molecules as ordinary,
//! isomeric, or canonical SMILES.
//!
//! ```
//! use kekule::smiles::{self, SmilesWriteOptions};
//!
//! let topology = smiles::to_topology("CCO.[Na+].[Cl-]")?;
//! assert_eq!(topology.molecule_count(), 3);
//! let ethanol = topology.molecules().next().unwrap();
//! assert_eq!(ethanol.atom_count(), 3);
//! assert_eq!(smiles::write(ethanol, SmilesWriteOptions::ordinary())?.0, "CCO");
//! assert_eq!(smiles::write(&topology, SmilesWriteOptions::ordinary())?.0, "CCO.[Na+].[Cl-]");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub use crate::io::smiles::{
    parse_reader, parse_str, records, to_topology, write, write_to, SmilesSource, SmilesWriteMode,
    SmilesWriteOptions,
};
pub use crate::io::{
    SmilesAtomMapping, SmilesBondMapping, SmilesDocument, SmilesInterpretOptions,
    SmilesInterpretation, SmilesInterpretationReport, SmilesParseOptions, SmilesRecords,
};
