//! Structures and structure sets joined with their source's provenance.
use kekule_core::diagnostics::EditError;

use kekule_core::fixed_u32_id::FixedId;
use kekule_core::structure::{Structure, StructureSet};
use kekule_core::topology::{AtomIndex, Topology};

use super::{PolymerEntity, StructureProvenance};

/// A structure with its source's provenance: an interpretation without its
/// report, and what the [native format](kekule_native::native) stores of one.
#[derive(Debug, Clone, PartialEq)]
pub struct SourcedStructure {
    #[doc(hidden)]
    pub structure: Structure,
    #[doc(hidden)]
    pub provenance: StructureProvenance,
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
    /// [`EditError`](kekule_core::diagnostics::EditError) when the provenance names an atom, a chain,
    /// or a residue that the structure's topology does not have, or a
    /// symmetry operation its crystal does not have: the first such atom of
    /// its atom records, coordination records, and links to symmetry mates,
    /// in that order, else the first such operation of its links, else the
    /// first such chain or residue of its polymer entities.
    pub fn from_parts(
        structure: Structure,
        provenance: StructureProvenance,
    ) -> Result<Self, EditError> {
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
    #[doc(hidden)]
    pub fn check(&self, topology: &Topology) -> Result<(), EditError> {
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
            return Err(EditError::unknown_provenance_atom(atom));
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
            return Err(EditError::unknown_provenance_operation(operation));
        }
        for instance in self
            .polymer_entities
            .iter()
            .flat_map(PolymerEntity::instances)
        {
            if let Some(chain) = instance.chain().filter(|&id| topology.chain(id).is_none()) {
                return Err(EditError::unknown_provenance_chain(chain));
            }
            for residue in instance.positions().iter().filter_map(|at| at.residue()) {
                if topology.residue(residue).is_none() {
                    return Err(EditError::unknown_provenance_residue(residue));
                }
            }
        }
        Ok(())
    }
}

/// A structure set with its source's provenance, one per geometry: an
/// interpretation without its reports, and what the
/// [native format](kekule_native::native) stores of one.
#[derive(Debug, Clone)]
pub struct SourcedStructureSet {
    #[doc(hidden)]
    pub set: StructureSet,
    #[doc(hidden)]
    pub provenance: Vec<StructureProvenance>,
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
