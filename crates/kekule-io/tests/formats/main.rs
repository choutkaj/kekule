//! Reading, interpreting, and writing SMILES, Molfile, SDF, mmCIF, PDB, XYZ,
//! and the native format.

#[path = "../support/mod.rs"]
mod support;

#[path = "../support/dictionary_contract.rs"]
mod dictionary_contract;

mod altlocs;
mod aromatic_sources;
mod bond_sources;
mod cancellation;
mod capping_groups;
mod component_dictionary;
mod component_structures;
mod components;
mod detection;
mod dictionary_charges;
mod disulfides;
mod documents;
mod export;
mod issue_texts;
mod issues;
mod mmcif;
mod mmcif_contents;
mod mmcif_syntax;
mod mmcif_write;
mod molfile_cip;
mod molfile_stereo;
mod molfile_stereo_marks;
mod molfile_stereo_reads;
mod molfile_stereo_round_trips;
mod molfile_v2000;
mod molfile_v3000;
mod molfile_valence;
mod pdb;
mod pdb_conventions;
mod perceived_bond_orders;
mod residue_alternatives;
mod residue_charges;
mod residue_links;
mod residue_names;
mod sdf_records;
mod sequence;
mod sequences;
mod structure_sets;
mod unknown_elements;
mod v2000_records;
mod v3000_records;
mod writers;
mod written_values;
mod xyz;
mod xyz_frames;
