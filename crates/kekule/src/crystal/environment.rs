//! A structure together with the residues of its symmetry mates.

use std::sync::Arc;

use crate::diagnostics::TopologyMismatch;
use crate::fixed_u32_id::FixedId;
use crate::math::{Point3, Vector3};
use crate::structure::{Geometry, Structure};
use crate::topology::{AtomIndex, AtomSelection, Topology, TopologyEditError, TopologyEditor};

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
    sources: Vec<AtomIndex>,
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
    pub fn sources(&self) -> &[AtomIndex] {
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
        AtomSelection::from_sorted_indices(
            self.structure.shared_topology(),
            self.atom_copies
                .iter()
                .enumerate()
                .filter(|(_, copy)| copy.is_some() == copied)
                .map(|(index, _)| AtomIndex::from_index(index))
                .collect(),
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
    /// A copied atom keeps its chemistry, residue, occupancy, B factor and
    /// atom properties; the result is not perceived. The chains of a copy
    /// append its name to their identifiers, label and author alike: chain
    /// `A` of copy `2_655` is `A-2_655`. Copies are placed from the positions `structure` has
    /// now. The result has no cell and none of the structure's own
    /// properties. Interaction and hydrogen-bond perception then run across
    /// the crystal contact as within the model.
    ///
    /// # Errors
    ///
    /// [`CrystalError::TopologyMismatch`] when `structure` neither shares
    /// the layout of the mates' structure nor equals its topology,
    /// [`CrystalError::ImproperCopy`] when a copy with a mate is a mirror
    /// image, and the errors of taking the residues and publishing the
    /// copies.
    pub fn to_structure(
        &self,
        structure: &Structure,
        scope: MateScope,
    ) -> Result<CrystalEnvironment, CrystalError> {
        let topology = structure.shared_topology();
        if !topology.shares_layout(self.shared_topology()) && *topology != **self.shared_topology()
        {
            return Err(CrystalError::TopologyMismatch(TopologyMismatch::Structure));
        }
        let edit = |error: TopologyEditError| CrystalError::Edit(Box::new(error.into()));
        let owners = owners(&topology, scope);
        let mut editor = TopologyEditor::new();
        editor.append(&topology).map_err(edit)?;
        let mut sources = topology.atom_ids().collect::<Vec<_>>();
        let mut atom_copies = vec![None; topology.atom_count()];
        let mut parts = Vec::with_capacity(self.copies().len());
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
            let selection = AtomSelection::from_sorted_indices(
                Arc::clone(&topology),
                topology
                    .atom_ids()
                    .filter(|atom| wanted[owners[atom.index()]])
                    .collect(),
            )
            .map_err(CrystalError::Selection)?;
            let part = structure
                .subset(&selection)
                .map_err(|error| CrystalError::Structure(Box::new(error)))?;
            let placement = self.crystal().placement(copy)?;
            let name = copy.to_string();
            let map = editor.append(part.topology()).map_err(edit)?;
            for chain in part.topology().chains() {
                let renamed = map.chain(chain.index()).expect("an appended chain");
                editor
                    .set_chain_identifiers(
                        renamed,
                        format!("{}-{name}", chain.label_id()),
                        chain.author_id().map(|author| format!("{author}-{name}")),
                    )
                    .map_err(edit)?;
            }
            let moved = part
                .positions()
                .values()
                .iter()
                .map(|point| {
                    let turned = placement
                        .matrix
                        .transform_vector(Vector3::new(point.x, point.y, point.z));
                    Point3::new(
                        turned.x + placement.shift.x,
                        turned.y + placement.shift.y,
                        turned.z + placement.shift.z,
                    )
                })
                .collect::<Vec<_>>();
            sources.extend_from_slice(selection.indices());
            atom_copies.extend(std::iter::repeat_n(Some(index), part.atom_count()));
            parts.push((part, moved));
        }
        // Appending onto an empty draft numbers atoms densely and deletes
        // none, so the published atoms are the appended ones in order.
        let (built, appended) = editor.publish().map_err(edit)?;
        debug_assert!(appended
            .atoms()
            .iter()
            .enumerate()
            .all(|(slot, atom)| atom.map(AtomIndex::index) == Some(slot)));
        let geometry = Geometry::concatenated(
            std::iter::once((&**structure, structure.positions().values().to_vec()))
                .chain(parts.iter().map(|(part, moved)| (&**part, moved.clone()))),
        )
        .map_err(|error| CrystalError::Structure(Box::new(error)))?;
        let built = Structure::from_parts(built, geometry)
            .map_err(|error| CrystalError::Structure(Box::new(error)))?;
        Ok(CrystalEnvironment {
            structure: built,
            copies: self.copies().to_vec(),
            sources,
            atom_copies,
        })
    }
}

/// For each atom, in dense order, a number its residue or molecule shares.
/// An atom without a residue is alone in its own.
fn owners(topology: &Topology, scope: MateScope) -> Vec<usize> {
    let mut owners = vec![usize::MAX; topology.atom_count()];
    let mut next = 0;
    match scope {
        MateScope::Residues => {
            for residue in topology.residues() {
                for atom in residue.atoms() {
                    owners[atom.index()] = next;
                }
                next += 1;
            }
        }
        MateScope::Molecules => {
            for molecule in topology.molecules() {
                for atom in molecule.atoms() {
                    owners[atom.index()] = next;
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
