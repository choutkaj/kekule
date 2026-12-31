//! Reading, interpreting, and writing SMILES, Molfile, SDF, mmCIF, PDB, XYZ,
//! and the native format.

#[path = "../support/mod.rs"]
mod support;

mod added_residues;
mod altlocs;
mod aromatic_sources;
mod bond_sources;
mod cancellation;
mod canonical_smiles;
mod capping_groups;
mod component_dictionary;
mod component_structures;
mod components;
mod crystal_reading;
mod cumulene_stereo;
mod detection;
mod dictionary_charges;
#[path = "../support/dictionary_contract.rs"]
mod dictionary_contract;
mod disulfides;
mod documents;
mod edited_residues;
mod edited_structures;
mod export;
mod issue_texts;
mod issues;
mod mmcif;
mod mmcif_chains;
mod mmcif_contents;
mod mmcif_write;
mod molfile_stereo;
mod molfile_stereo_round_trips;
mod molfile_v2000;
mod molfile_v3000;
mod molfile_valence;
mod native;
mod native_codes;
mod native_inspect;
mod native_structure_sets;
mod native_versions;
mod pdb;
mod pdb_conventions;
mod pdb_write;
mod perceived_bond_orders;
mod protonation;
mod residue_alternatives;
mod residue_charges;
mod residue_links;
mod sdf_records;
mod sequences;
mod smiles;
mod smiles_records;
mod smiles_stereo;
mod structure_sets;
mod unknown_elements;
mod writer_inference;
mod writers;
mod written_values;
mod xyz;
mod xyz_frames;
