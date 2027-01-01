//! Cross-cutting invariants over externally supplied molecules and structures,
//! and the public module facades of the crate.

#[path = "../support/smiles_contract.rs"]
mod contract;
#[path = "../support/mod.rs"]
mod support;

mod corpus;
mod hidden_items;
mod module_paths;
mod molfile;
mod perception;
mod smiles;
mod smiles_contract;
mod stereo_identity;
mod structures;
