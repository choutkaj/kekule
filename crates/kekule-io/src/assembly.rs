//! Biological assembly definitions, as mmCIF and PDB files state them.
//!
//! An assembly is copies of chains, each placed by an operation: one stated
//! operator, or the product of several (`(1-60)(61-88)`), such as a virus
//! capsid from 60 point-symmetry operators or a dimer from a crystal's two-fold
//! axis. Operations apply to the coordinates as they were read. mmCIF
//! `_pdbx_struct_assembly` and PDB `REMARK 350` state assemblies;
//! [`StructureProvenance::assemblies`](crate::provenance::StructureProvenance::assemblies)
//! lists those of a structure read from them, and `kekule::assembly::assemble`
//! builds one.

mod definition;

pub(crate) use definition::{is_rotation, ROTATION_TOLERANCE};
pub use definition::{Assembly, AssemblyGenerator, AssemblyOperation};
