//! What building an assembly changed: the bonds it cut and created and the
//! stereo it lost.
use crate::structure::Structure;
use crate::topology::{InstanceAtomId, InstanceBondId};

use super::AssemblyCorrespondence;

/// An assembly built from a structure, with the bonds the build changed and
/// where each atom came from.
#[derive(Debug, Clone)]
pub struct AssemblyStructure {
    pub(super) structure: Structure,
    pub(super) report: AssemblyReport,
    pub(super) correspondence: AssemblyCorrespondence,
}

impl AssemblyStructure {
    /// The assembly.
    pub fn structure(&self) -> &Structure {
        &self.structure
    }

    /// Takes the assembly.
    pub fn into_structure(self) -> Structure {
        self.structure
    }

    /// The bonds the build cut and created.
    pub fn report(&self) -> &AssemblyReport {
        &self.report
    }

    /// The source atom and the copy of every atom of the assembly.
    pub fn correspondence(&self) -> &AssemblyCorrespondence {
        &self.correspondence
    }

    /// Splits into the assembly, its report, and its correspondence.
    pub fn into_parts(self) -> (Structure, AssemblyReport, AssemblyCorrespondence) {
        (self.structure, self.report, self.correspondence)
    }
}

/// The bonds building an assembly cut and created; see
/// [`Assembly::to_structure`](super::Assembly::to_structure).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AssemblyReport {
    pub(super) cut_bonds: Vec<AssemblyCut>,
    pub(super) lost_stereo: Vec<AssemblyStereoLoss>,
    pub(super) created_bonds: Vec<AssemblyBond>,
}

impl AssemblyReport {
    /// The source bonds a copy lost because no copy under its operation
    /// holds the partner, in copy order. Its atom with a fixed hydrogen count
    /// took a hydrogen in the bond's place.
    pub fn cut_bonds(&self) -> &[AssemblyCut] {
        &self.cut_bonds
    }

    /// The source stereo elements a copy lost because they name atoms of
    /// chains outside its generator, in copy order.
    pub fn lost_stereo(&self) -> &[AssemblyStereoLoss] {
        &self.lost_stereo
    }

    /// The disulfides formed between copies, nearest first.
    pub fn created_bonds(&self) -> &[AssemblyBond] {
        &self.created_bonds
    }
}

/// A source bond one copy of an assembly lost.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AssemblyCut {
    pub(super) bond: InstanceBondId,
    pub(super) operation: String,
}

impl AssemblyCut {
    /// The bond in the source structure.
    pub const fn bond(&self) -> InstanceBondId {
        self.bond
    }

    /// The name of the operation that placed the copy; see
    /// [`AssemblyOperation::name`](super::AssemblyOperation::name).
    pub fn operation(&self) -> &str {
        &self.operation
    }
}

/// A source stereo element one copy of an assembly lost.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AssemblyStereoLoss {
    pub(super) atoms: Vec<InstanceAtomId>,
    pub(super) operation: String,
}

impl AssemblyStereoLoss {
    /// The element's focus in the source structure: a tetrahedral center,
    /// or the two atoms of a double bond or axis.
    pub fn atoms(&self) -> &[InstanceAtomId] {
        &self.atoms
    }

    /// The name of the operation that placed the copy; see
    /// [`AssemblyOperation::name`](super::AssemblyOperation::name).
    pub fn operation(&self) -> &str {
        &self.operation
    }
}

/// A bond building an assembly created between copies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AssemblyBond {
    pub(super) atoms: [InstanceAtomId; 2],
}

impl AssemblyBond {
    /// The bonded atoms in the assembly.
    pub const fn atoms(&self) -> [InstanceAtomId; 2] {
        self.atoms
    }
}
