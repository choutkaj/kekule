//! Biological assemblies and the structures they make.
//!
//! An assembly is copies of chains, each placed by an operation: one stated
//! operator, or the product of several (`(1-60)(61-88)`), such as a virus
//! capsid from 60 point-symmetry operators or a dimer from a crystal's
//! two-fold axis. Operations apply to the coordinates as they were read.
//! mmCIF `_pdbx_struct_assembly` and PDB `REMARK 350` state assemblies;
//! [`StructureProvenance::assemblies`](crate::provenance::StructureProvenance::assemblies)
//! lists those of a structure read from them, and [`Assembly::to_structure`]
//! builds one.

mod build;
mod correspondence;
mod definition;
mod error;
mod report;

pub use correspondence::{AssemblyCopy, AssemblyCorrespondence};
pub(crate) use definition::{is_rotation, ROTATION_TOLERANCE};
pub use definition::{Assembly, AssemblyGenerator, AssemblyOperation};
pub use error::AssemblyError;
pub use report::{
    AssemblyBond, AssemblyCut, AssemblyReport, AssemblyStereoLoss, AssemblyStructure,
};
