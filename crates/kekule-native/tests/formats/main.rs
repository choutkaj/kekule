//! Reading, interpreting, and writing SMILES, Molfile, SDF, mmCIF, PDB, XYZ,
//! and the native format.

#[path = "../support/mod.rs"]
mod support;

mod crystal_reading;
mod cumulene_stereo;
mod detection;
mod native;
mod native_codes;
mod native_inspect;
mod native_multi_topology;
mod native_objects;
mod native_provenance;
mod native_rows;
mod native_structure_sets;
mod native_versions;
mod structure_files;
