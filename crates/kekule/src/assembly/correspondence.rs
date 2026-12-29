//! Where each atom of an assembly came from.
use std::sync::Arc;

use crate::topology::{InstanceAtomId, Topology, TopologyAtomIndex};

use super::AssemblyOperation;

/// Where the atoms of an assembly came from: for each, the atom of the
/// source structure and the copy, whose operation moved it there.
///
/// Copies are per atom, not per molecule instance, because bonds between
/// copies join them into one molecule. A host carries a column of per-atom
/// values over in one pass:
///
/// ```no_run
/// use kekule::mmcif;
///
/// let document = mmcif::parse_str(&std::fs::read_to_string("4hhb.cif")?, Default::default())?;
/// let entry = document.interpret(Default::default())?;
/// let assembly = &entry.provenance().assemblies()[0];
/// let built = assembly.to_structure(entry.structure())?;
///
/// let colors = vec!["gray"; entry.structure().atom_count()];
/// let correspondence = built.correspondence();
/// let carried = correspondence
///     .source_atom_indices()
///     .iter()
///     .map(|source| colors[source.index()])
///     .collect::<Vec<_>>();
/// for &atom in built.structure().topology().atom_ids() {
///     let (source, copy) = correspondence.atom(atom).expect("an assembly atom");
///     println!("{atom} is {source} moved by {}", copy.operation().name());
/// }
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct AssemblyCorrespondence {
    pub(super) source: Arc<Topology>,
    pub(super) target: Arc<Topology>,
    pub(super) copies: Vec<AssemblyCopy>,
    pub(super) source_atom_indices: Vec<TopologyAtomIndex>,
    pub(super) atom_copies: Vec<usize>,
}

impl AssemblyCorrespondence {
    /// The topology of the structure the assembly was built from.
    pub fn source_topology(&self) -> &Topology {
        &self.source
    }

    /// The topology of the assembly.
    pub fn target_topology(&self) -> &Topology {
        &self.target
    }

    /// The copies the assembly placed, in generator and operation order. A
    /// generator none of whose chains has atoms in the source places none.
    pub fn copies(&self) -> &[AssemblyCopy] {
        &self.copies
    }

    /// The source dense atom index of every assembly atom, in the
    /// assembly's dense order.
    pub fn source_atom_indices(&self) -> &[TopologyAtomIndex] {
        &self.source_atom_indices
    }

    /// The position in [`Self::copies`] of every assembly atom's copy, in
    /// the assembly's dense order.
    pub fn copy_indices(&self) -> &[usize] {
        &self.atom_copies
    }

    /// The source atom of an assembly atom and the copy it belongs to, or
    /// `None` when `target` is not in the assembly.
    pub fn atom(&self, target: InstanceAtomId) -> Option<(InstanceAtomId, &AssemblyCopy)> {
        let index = self.target.atom_index(target)?.index();
        Some((
            self.source.atom_ids()[self.source_atom_indices[index].index()],
            &self.copies[self.atom_copies[index]],
        ))
    }
}

/// One copy of a generator's chains an assembly placed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AssemblyCopy {
    pub(super) generator: usize,
    pub(super) operation: AssemblyOperation,
}

impl AssemblyCopy {
    /// The position of its generator in [`Assembly::generators`](super::Assembly::generators).
    pub const fn generator(&self) -> usize {
        self.generator
    }

    /// The operation that placed it.
    pub const fn operation(&self) -> &AssemblyOperation {
        &self.operation
    }
}
