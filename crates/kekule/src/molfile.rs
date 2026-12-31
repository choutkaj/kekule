//! Molfile reading and V2000/V3000 writing.
//!
//! [`read`] reads one Molfile as a
//! [`MolfileRead`]: one geometry-bearing [`crate::structure::Structure`]
//! whose topology keeps the atom-block order, with the header, the source
//! lines of atoms and bonds, and the issues. Writers reject chemistry that
//! the selected Molfile version cannot represent.
//!
//! ```
//! use kekule::{molfile, smiles};
//!
//! let ethanol = smiles::read("CCO", &Default::default())?.topology;
//! let (text, _) = molfile::write(&ethanol, Default::default())?;
//! let read = molfile::read(&text, &Default::default())?;
//! assert_eq!(read.structure.atom_count(), 3);
//! assert_eq!(read.structure.topology().molecule_count(), 1);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub use crate::io::molfile::entry_points::{read, write, write_to};
pub use crate::io::{
    MolfileRead, MolfileReadOptions, MolfileSource, MolfileUnsupported, MolfileUnsupportedContent,
    MolfileVersion, MolfileWriteOptions, MolfileWriteVersion,
};
