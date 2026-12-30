//! Structures and structure sets joined with their source's provenance.
use std::fmt;

use crate::fixed_u32_id::FixedId;
use crate::structure::{Structure, StructureSet};
use crate::topology::{AtomIndex, ChainIndex, ResidueIndex, Topology};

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
    /// or a residue that the structure's topology does not have, or a
    /// symmetry operation its crystal does not have: the first such atom of
    /// its atom records, coordination records, and links to symmetry mates,
    /// in that order, else the first such operation of its links, else the
    /// first such chain or residue of its polymer entities.
    pub fn from_parts(
        structure: Structure,
        provenance: StructureProvenance,
    ) -> Result<Self, SourcedStructureError> {
        provenance.check(structure.topology())?;
        Ok(Self {
            structure,
            provenance,
        })
    }
}

impl StructureProvenance {
    /// Whether every atom, chain, residue, and symmetry operation this
    /// provenance names exists in `topology` and in its crystal; see
    /// [`SourcedStructure::from_parts`].
    pub(crate) fn check(&self, topology: &Topology) -> Result<(), SourcedStructureError> {
        let recorded = (self.atoms.iter().enumerate())
            .filter(|(_, atom)| atom.is_some())
            .map(|(index, _)| AtomIndex::from_index(index));
        let coordinated = self.coordination.iter().flatten().copied();
        let linked = self.symmetry_links.iter().flat_map(|link| link.atoms);
        if let Some(atom) = recorded
            .chain(coordinated)
            .chain(linked)
            .find(|&atom| topology.atom(atom).is_none())
        {
            return Err(SourcedStructureError::UnknownAtom(atom));
        }
        let operations = self
            .crystal
            .as_ref()
            .map_or(0, |crystal| crystal.space_group().operations().len());
        if let Some(operation) = (self.symmetry_links.iter())
            .flat_map(|link| link.copies)
            .map(|copy| copy.operation())
            .find(|&operation| operation >= operations)
        {
            return Err(SourcedStructureError::UnknownOperation(operation));
        }
        for instance in self
            .polymer_entities
            .iter()
            .flat_map(PolymerEntity::instances)
        {
            if let Some(chain) = instance.chain().filter(|&id| topology.chain(id).is_none()) {
                return Err(SourcedStructureError::UnknownChain(chain));
            }
            for residue in instance.positions().iter().filter_map(|at| at.residue()) {
                if topology.residue(residue).is_none() {
                    return Err(SourcedStructureError::UnknownResidue(residue));
                }
            }
        }
        Ok(())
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
    /// A link to a symmetry mate names this operation, which the
    /// provenance's crystal does not have.
    UnknownOperation(usize),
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
            Self::UnknownOperation(operation) => write!(
                formatter,
                "The provenance names symmetry operation {operation}. Its crystal has no such operation."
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
