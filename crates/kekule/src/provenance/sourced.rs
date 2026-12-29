//! Structures and structure sets joined with their source's provenance.
use std::fmt;

use crate::fixed_u32_id::FixedId;
use crate::structure::{Structure, StructureSet};
use crate::topology::{AtomIndex, ChainIndex, ResidueIndex};

use super::{PolymerEntity, StructureProvenance};

/// A structure with its source's provenance: an interpretation without its
/// report, and what the [native format](crate::native) stores of one.
#[derive(Debug, Clone, PartialEq)]
pub struct SourcedStructure {
    pub(crate) structure: Structure,
    pub(crate) provenance: StructureProvenance,
}

impl SourcedStructure {
    /// The structure.
    pub fn structure(&self) -> &Structure {
        &self.structure
    }

    /// What the structure's source states beyond it.
    pub fn provenance(&self) -> &StructureProvenance {
        &self.provenance
    }

    /// The structure, discarding the provenance.
    pub fn into_structure(self) -> Structure {
        self.structure
    }

    /// The structure and its provenance; [`Self::from_parts`] takes them
    /// back.
    pub fn into_parts(self) -> (Structure, StructureProvenance) {
        (self.structure, self.provenance)
    }

    /// `structure` with `provenance`, which must be the provenance of that
    /// structure: the one it was read or stored with, or one that followed
    /// its edits ([`StructureProvenance::follow_edit`]).
    ///
    /// The check is of identifiers alone and costs one lookup for each of
    /// them. It does not tell a provenance of the structure from one of
    /// another structure that has the atoms, chains, and residues it names,
    /// as the structure before an edit that deleted nothing may have.
    ///
    /// # Errors
    ///
    /// [`SourcedStructureError`] when the provenance names an atom, a chain,
    /// or a residue that the structure's topology does not have: the first
    /// such atom of its atom records, coordination records, and links to
    /// symmetry mates, in that order, else the first such chain or residue of
    /// its polymer entities.
    pub fn from_parts(
        structure: Structure,
        provenance: StructureProvenance,
    ) -> Result<Self, SourcedStructureError> {
        let topology = structure.topology();
        let recorded = (provenance.atoms.iter().enumerate())
            .filter(|(_, atom)| atom.is_some())
            .map(|(index, _)| AtomIndex::from_index(index));
        let atoms = recorded
            .chain(
                provenance
                    .coordination
                    .iter()
                    .flat_map(|record| record.atoms),
            )
            .chain(provenance.symmetry_links.iter().flat_map(|link| link.atoms));
        for atom in atoms {
            if topology.atom(atom).is_none() {
                return Err(SourcedStructureError::UnknownAtom(atom));
            }
        }
        let instances = (provenance.polymer_entities.iter()).flat_map(PolymerEntity::instances);
        for instance in instances {
            if let Some(chain) = instance.chain().filter(|&id| topology.chain(id).is_none()) {
                return Err(SourcedStructureError::UnknownChain(chain));
            }
            for residue in instance.positions().iter().filter_map(|at| at.residue()) {
                if topology.residue(residue).is_none() {
                    return Err(SourcedStructureError::UnknownResidue(residue));
                }
            }
        }
        Ok(Self {
            structure,
            provenance,
        })
    }
}

/// A structure and a provenance that [`SourcedStructure::from_parts`] does
/// not join: the provenance names something the structure's topology does
/// not have, so it describes another structure. A provenance read with a
/// structure names that structure as read; after an edit,
/// [`StructureProvenance::follow_edit`] gives the provenance of the edited
/// structure.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SourcedStructureError {
    /// The provenance names this atom: one with source identity, a partner
    /// of a coordination record, or a partner of a link to a symmetry mate.
    UnknownAtom(AtomIndex),
    /// The provenance names this chain as the chain of a polymer entity's
    /// instance.
    UnknownChain(ChainIndex),
    /// The provenance names this residue as the residue at a position of a
    /// polymer entity's instance.
    UnknownResidue(ResidueIndex),
}

impl fmt::Display for SourcedStructureError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownAtom(atom) => write!(
                formatter,
                "The provenance names {atom}. The structure has no such atom."
            ),
            Self::UnknownChain(chain) => write!(
                formatter,
                "The provenance names {chain}. The structure has no such chain."
            ),
            Self::UnknownResidue(residue) => write!(
                formatter,
                "The provenance names {residue}. The structure has no such residue."
            ),
        }
    }
}

impl std::error::Error for SourcedStructureError {}

/// A structure set with its source's provenance, one per geometry: an
/// interpretation without its reports, and what the
/// [native format](crate::native) stores of one.
#[derive(Debug, Clone)]
pub struct SourcedStructureSet {
    pub(crate) set: StructureSet,
    pub(crate) provenance: Vec<StructureProvenance>,
}

impl SourcedStructureSet {
    /// The structure set.
    pub fn structure_set(&self) -> &StructureSet {
        &self.set
    }

    /// One provenance per geometry, in geometry order.
    pub fn provenance(&self) -> &[StructureProvenance] {
        &self.provenance
    }

    /// The structure set, discarding the provenance.
    pub fn into_structure_set(self) -> StructureSet {
        self.set
    }

    /// The structure set and its per-geometry provenance.
    pub fn into_parts(self) -> (StructureSet, Vec<StructureProvenance>) {
        (self.set, self.provenance)
    }
}
