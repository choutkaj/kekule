//! SMILES parsing, interpretation, and topology writing.
//!
//! [`smiles::parse_str`](crate::smiles::parse_str) preserves source syntax in a
//! [`smiles::SmilesDocument`](crate::smiles::SmilesDocument), while
//! [`SmilesDocument::interpret`](crate::smiles::SmilesDocument::interpret)
//! publishes one canonical topology per record.
//! [`smiles::to_topology`](crate::smiles::to_topology) is the concise
//! parse-and-interpret path. Dot-separated components are molecules of the
//! one topology, atoms keep their source order, and perception is never run
//! implicitly. [`smiles::write`](crate::smiles::write) writes a topology or
//! one of its molecules as ordinary, isomeric, or canonical SMILES.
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
