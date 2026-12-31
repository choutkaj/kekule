//! Building the structures of biological assemblies: [`assemble`] places
//! each copy of the chains an assembly definition of `kekule-io` names, and
//! reports the bonds it cut and the stereo it lost.

mod build;
mod correspondence;
mod error;
mod report;
pub use build::assemble;
pub use correspondence::{AssemblyCopy, AssemblyCorrespondence};
pub use report::{
    AssemblyBond, AssemblyCut, AssemblyReport, AssemblyStereoLoss, AssemblyStructure,
};
