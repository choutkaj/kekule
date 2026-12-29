//! Molfile parsing, interpretation, and V2000/V3000 writing.
//!
//! A parsed [`molfile::MolfileDocument`](crate::molfile::MolfileDocument) is
//! format state. Its interpretation is one geometry-bearing
//! [`crate::structure::Structure`] whose topology keeps the atom-block order.
//! Writers reject chemistry that the selected Molfile version cannot
//! represent.
//!
//! ```
//! use kekule::{molfile, smiles};
//!
//! let ethanol = smiles::to_topology("CCO")?;
//! let (text, _) = molfile::write(&ethanol, Default::default())?;
//! let document = molfile::parse_str(&text, Default::default())?;
//! let interpretation = document.interpret(Default::default())?;
//! assert_eq!(interpretation.structure().atom_count(), 3);
//! assert_eq!(interpretation.topology().molecule_count(), 1);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub use crate::io::molfile::entry_points::{parse_reader, parse_str, write, write_to};
pub use crate::io::{
    MolfileAtomMapping, MolfileBondMapping, MolfileDocument, MolfileInterpretOptions,
    MolfileInterpretation, MolfileInterpretationReport, MolfileParseOptions, MolfileSource,
    MolfileUnsupported, MolfileUnsupportedContent, MolfileVersion, MolfileWriteOptions,
    MolfileWriteVersion, UnrepresentableStereoReason,
};
