//! Reading, interpreting, and writing SMILES, Molfile, SDF, mmCIF, PDB, XYZ,
//! and the native format.

#[path = "../support/mod.rs"]
mod support;

mod canonical_smiles;
mod smiles;
mod smiles_records;
mod smiles_stereo;
mod smiles_writing;
