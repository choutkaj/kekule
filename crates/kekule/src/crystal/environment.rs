//! A structure together with the residues of its symmetry mates.

use std::sync::Arc;

use crate::diagnostics::TopologyMismatch;
use crate::math::{Matrix3, Vector3};
use crate::structure::{Structure, StructureEditor};
use crate::topology::{AtomSelection, Topology, TopologyAtomIndex};

use super::{CrystalError, SymmetryCopy, SymmetryMates};

/// How much of a copy [`SymmetryMates::to_structure`] builds around its
/// mates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[non_exhaustive]
pub enum MateScope {
    /// Every residue with a mate, whole. A bond to a residue that is left
    /// out is cut and capped as a subset caps it: the atom takes an implicit
    /// hydrogen in its place.
    #[default]
    Residues,
    /// Every molecule with a mate, whole, so no bond is cut: a protein chain
    /// comes complete when one of its atoms is a mate.
    Molecules,
}

/// A structure with its crystal environment: the structure's own atoms,
/// then the residues or molecules of its symmetry mates, copy by copy;
/// built by [`SymmetryMates::to_structure`].
#[derive(Debug, Clone)]
pub struct CrystalEnvironment {
    structure: Structure,
    copies: Vec<SymmetryCopy>,
    sources: Vec<TopologyAtomIndex>,
    atom_copies: Vec<Option<usize>>,
}

impl CrystalEnvironment {
    /// The structure of the model and its environment. It has no cell: the
    /// copies stand for the lattice.
    pub const fn structure(&self) -> &Structure {
        &self.structure
    }

    /// Takes the structure.
    pub fn into_structure(self) -> Structure {
        self.structure
    }

    /// The copies whose atoms the structure holds, in order.
    pub fn copies(&self) -> &[SymmetryCopy] {
        &self.copies
    }

    /// For each atom of [`Self::structure`], in dense order, the atom of
    /// the source structure it is, or is a copy of.
    pub fn sources(&self) -> &[TopologyAtomIndex] {
        &self.sources
    }

    /// For each atom of [`Self::structure`], in dense order, the copy that
    /// holds it, as its index in [`Self::copies`]; `None` for an atom of
    /// the source structure itself.
    pub fn atom_copies(&self) -> &[Option<usize>] {
        &self.atom_copies
    }

    /// The atoms of [`Self::structure`] that belong to a symmetry copy
    /// rather than to the source structure, as a selection.
    pub fn environment(&self) -> AtomSelection {
        self.selection(true)
    }

    /// The atoms of [`Self::structure`] that are the source structure's
    /// own, as a selection: the other side of [`Self::environment`].
    pub fn model(&self) -> AtomSelection {
        self.selection(false)
    }

    fn selection(&self, copied: bool) -> AtomSelection {
        AtomSelection::from_indices(
            self.structure.shared_topology(),
            self.atom_copies
                .iter()
                .enumerate()
                .filter(|(_, copy)| copy.is_some() == copied)
                .map(|(index, _)| atom_index(index)),
        )
        .expect("the indices are atoms of the structure")
    }
}

impl SymmetryMates {
    /// Builds `structure`, the one the mates were found for or one with its
    /// layout, together with its environment: after the structure's own
    /// atoms, for each copy the residues or molecules of `scope` that hold
    /// a mate, placed by the copy.
    ///
    /// A copied atom keeps its chemistry, perception, residue, occupancy, B
    /// factor and entity properties. The chains of a copy append its name to
    /// their identifiers, label and author alike: chain `A` of copy `2_655`
    /// is `A-2_655`. Copies are placed from the positions `structure` has
    /// now. The result has no cell and none of the structure's own
    /// properties. Interaction and hydrogen-bond perception then run across
    /// the crystal contact as within the model.
    ///
    /// # Errors
    ///
    /// [`CrystalError::TopologyMismatch`] when `structure` has another
    /// layout than the mates' structure, [`CrystalError::ImproperCopy`] when
    /// a copy with a mate is a mirror image, and the errors of taking the
    /// residues and publishing the copies.
    pub fn to_structure(
        &self,
        structure: &Structure,
        scope: MateScope,
    ) -> Result<CrystalEnvironment, CrystalError> {
        let topology = structure.shared_topology();
        if !topology.shares_layout(self.shared_topology())
            && !topology.same_layout(self.shared_topology())
        {
            return Err(CrystalError::TopologyMismatch(TopologyMismatch::Structure));
        }
        let edit = |error| CrystalError::Edit(Box::new(error));
        let owners = owners(&topology, scope);
        let mut editor = StructureEditor::new();
        let same_ids =
            |label: &str, author: Option<&str>| (label.to_owned(), author.map(str::to_owned));
        let own = editor
            .append_moved_copy(structure, Matrix3::identity(), Vector3::zero(), &same_ids)
            .map_err(edit)?;
        // Handles of the placed atoms with their source atom and copy.
        let mut placed = own
            .atoms
            .values()
            .copied()
            .zip(sorted_sources(&topology, None))
            .map(|(handle, source)| (handle, source, None))
            .collect::<Vec<_>>();
        let operations = self.crystal().space_group().operations();
        let mut first = 0;
        for (index, &copy) in self.copies().iter().enumerate() {
            let count = self.atom_copies()[first..]
                .iter()
                .take_while(|&&of| of == index)
                .count();
            let mates = &self.atoms()[first..first + count];
            first += count;
            if !operations[copy.operation()].is_proper() {
                return Err(CrystalError::ImproperCopy {
                    operation: copy.operation() + 1,
                });
            }
            // Every atom that shares a residue or molecule with a mate.
            let mut wanted = vec![false; owners.len()];
            for atom in mates {
                wanted[owners[atom.index()]] = true;
            }
            let selection = AtomSelection::from_indices(
                Arc::clone(&topology),
                (0..topology.atom_count())
                    .filter(|&atom| wanted[owners[atom]])
                    .map(atom_index),
            )
            .map_err(CrystalError::Selection)?;
            let part = structure
                .subset(&selection)
                .map_err(|error| CrystalError::Structure(Box::new(error)))?;
            let placement = self.crystal().placement(copy)?;
            let name = copy.to_string();
            let mapping = editor
                .append_moved_copy(
                    &part,
                    placement.matrix,
                    placement.shift,
                    &|label, author| {
                        (
                            format!("{label}-{name}"),
                            author.map(|author| format!("{author}-{name}")),
                        )
                    },
                )
                .map_err(edit)?;
            placed.extend(
                mapping
                    .atoms
                    .values()
                    .copied()
                    .zip(sorted_sources(part.topology(), Some(&selection)))
                    .map(|(handle, source)| (handle, source, Some(index))),
            );
        }
        let (built, published) = editor.finish_with_correspondence().map_err(edit)?;
        let mut sources = vec![TopologyAtomIndex::new(0); built.atom_count()];
        let mut atom_copies = vec![None; built.atom_count()];
        for (handle, source, copy) in placed {
            let (_, atom) = published
                .atom(handle)
                .expect("appended atoms are published");
            sources[atom.index()] = source;
            atom_copies[atom.index()] = copy;
        }
        Ok(CrystalEnvironment {
            structure: built,
            copies: self.copies().to_vec(),
            sources,
            atom_copies,
        })
    }
}

/// The dense index of an atom of a published topology.
fn atom_index(index: usize) -> TopologyAtomIndex {
    TopologyAtomIndex::new(u32::try_from(index).expect("a topology's atoms fit its indices"))
}

/// For each atom, in dense order, a number its residue or molecule shares.
/// An atom without a residue is alone in its own.
fn owners(topology: &Topology, scope: MateScope) -> Vec<usize> {
    let mut owners = vec![usize::MAX; topology.atom_count()];
    let mut next = 0;
    match scope {
        MateScope::Residues => {
            for residue in topology.residues() {
                for site in residue.atom_sites() {
                    owners[site.atom_index().index()] = next;
                }
                next += 1;
            }
        }
        MateScope::Molecules => {
            for instance in topology.instances() {
                for atom in instance.atoms() {
                    owners[atom.index().index()] = next;
                }
                next += 1;
            }
        }
    }
    for owner in &mut owners {
        if *owner == usize::MAX {
            *owner = next;
            next += 1;
        }
    }
    owners
}

/// The source atom of each atom of `part`, in the order of its atom
/// identifiers, which is the order an append maps them in. `part` is the
/// subset of `selection`, or the source itself.
fn sorted_sources(part: &Topology, selection: Option<&AtomSelection>) -> Vec<TopologyAtomIndex> {
    let mut sources = match selection {
        Some(selection) => part
            .atom_ids()
            .iter()
            .copied()
            .zip(selection.indices().iter().copied())
            .collect::<Vec<_>>(),
        None => part
            .atom_ids()
            .iter()
            .copied()
            .zip((0..part.atom_count()).map(atom_index))
            .collect(),
    };
    sources.sort_unstable_by_key(|&(atom, _)| atom);
    sources.into_iter().map(|(_, source)| source).collect()
}
