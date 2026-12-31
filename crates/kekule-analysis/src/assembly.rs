//! The `assembly` items of this crate.
mod build;
mod correspondence;
mod error;
mod report;
pub use build::assemble;
pub use correspondence::{AssemblyCopy, AssemblyCorrespondence};
pub use report::{
    AssemblyBond, AssemblyCut, AssemblyReport, AssemblyStereoLoss, AssemblyStructure,
};
