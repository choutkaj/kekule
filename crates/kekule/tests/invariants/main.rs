//! Cross-cutting invariants over externally supplied molecules and structures,
//! and the layering of the crate's modules.

#[path = "../support/smiles_contract.rs"]
mod contract;
#[path = "../support/mod.rs"]
mod support;

mod corpus;
mod module_layers;
mod molfile;
mod perception;
mod smiles;
mod smiles_contract;
mod structures;
