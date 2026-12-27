use crate::diagnostics::{CapacityExceeded, Countable, LengthMismatch};
use crate::draft::Draft;
use std::fmt;
use std::sync::Arc;

use crate::molecule::Molecule;
use crate::topology::{
    HierarchyBuilder, InstanceAtomId, MoleculeClass, MoleculeDefinitionId, MoleculeInstanceId,
    Topology, TopologyBuildError, TopologyBuilder,
};

use super::{
    DenseArrayError, Geometry, GeometryData, GeometryError, Positions, Structure, StructureError,
};

/// Convenience builder that assembles topology and one complete structure.
///
/// Each call to [`Self::add_molecule`] adds one molecule instance and its
/// dense positions. [`Self::build`] publishes the coordinate-free topology and
/// the matching structure transactionally. The staged [`Geometry`] follows
/// staged dense atom order: [`Self::geometry`] reads it and
/// [`Self::geometry_mut`] edits it; use [`Self::atom_index`] to address it by
/// atom ID. Adding atoms clears staged velocities and forces, which cover the
/// earlier atoms only.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct StructureBuilder {
    topology: TopologyBuilder,
    geometry: Geometry,
    extending_structure: bool,
}

impl Default for StructureBuilder {
    fn default() -> Self {
        Self {
            topology: TopologyBuilder::default(),
            geometry: Geometry::from_data(GeometryData::default()),
            extending_structure: false,
        }
    }
}

impl Draft for StructureBuilder {
    type Published = Structure;
    type Error = StructureBuildError;
    fn into_published(self) -> Result<Structure, StructureBuildError> {
        self.build()
    }
}

impl StructureBuilder {
    /// An empty builder with no molecules or positions.
    pub(crate) fn new() -> Self {
        Self::default()
    }

    /// A builder that extends `topology` and its bound `geometry`, as
    /// `Structure::to_builder` returns.
    pub(super) fn extending(topology: Arc<Topology>, geometry: Geometry) -> Self {
        Self {
            topology: TopologyBuilder::from_shared(topology),
            geometry,
            extending_structure: true,
        }
    }

    /// The staged topology.
    /// Dimension-preserving mutable access to the staged geometry.
    #[cfg(test)]
    pub(crate) fn geometry_mut(&mut self) -> crate::structure::GeometryMut<'_> {
        crate::structure::GeometryMut::new(&mut self.geometry)
    }

    pub(crate) fn topology(&self) -> &TopologyBuilder {
        &self.topology
    }

    /// The staged topology edits that add no atoms. It cannot replace the
    /// topology or add instances without their coordinates.
    pub(crate) fn topology_mut(&mut self) -> StructureBuilderTopologyMut<'_> {
        StructureBuilderTopologyMut {
            topology: &mut self.topology,
        }
    }

    /// Replaces the dense atom order with a permutation of every staged atom.
    ///
    /// Staged structure atom state and topology atom properties move with
    /// their atoms. See [`TopologyBuilder::set_atom_order`]. A rejected order
    /// leaves the builder unchanged.
    pub(crate) fn set_atom_order(
        &mut self,
        order: impl IntoIterator<Item = InstanceAtomId>,
    ) -> Result<(), StructureBuildError> {
        let previous = self.topology.reorder_atoms(order)?;
        self.geometry.data_in_place().reorder_atoms(&previous);
        Ok(())
    }

    /// Adds an instance with dense positions in its definition's atom order.
    pub(crate) fn add_instance(
        &mut self,
        definition: MoleculeDefinitionId,
        positions: &Positions,
    ) -> Result<MoleculeInstanceId, StructureBuildError> {
        let molecule = self.topology.require_definition(definition)?.molecule();
        let added_bonds = molecule.bond_count();
        validate_position_count(molecule.atom_count(), positions.len())?;
        self.reserve(positions.len())?;
        let instance = self.topology.add_instance(definition)?;
        self.extend(positions, added_bonds);
        Ok(instance)
    }

    /// Adds a molecule and dense positions in that molecule's atom order.
    pub(crate) fn add_molecule(
        &mut self,
        molecule: Molecule,
        positions: &Positions,
    ) -> Result<MoleculeInstanceId, StructureBuildError> {
        validate_position_count(molecule.atom_count(), positions.len())?;
        self.reserve(positions.len())?;
        let bonds = molecule.bond_count();
        let instance = self.topology.add_molecule(molecule)?;
        self.extend(positions, bonds);
        Ok(instance)
    }

    /// Validates and publishes the staged topology and structure.
    pub(crate) fn build(self) -> Result<Structure, StructureBuildError> {
        let topology = Arc::new(self.topology.build()?);
        Ok(Structure::from_parts(topology, self.geometry)?)
    }

    fn reserve(&mut self, additional: usize) -> Result<(), StructureBuildError> {
        self.geometry
            .data_in_place()
            .try_reserve_atoms(additional)
            .map_err(|_| {
                StructureBuildError::CapacityExceeded(CapacityExceeded::new(Countable::Atom))
            })
    }

    fn extend(&mut self, positions: &Positions, added_bonds: usize) {
        let data = self.geometry.data_in_place();
        data.extend(positions, added_bonds);
        if self.extending_structure {
            data.properties.owner_mut().clear();
        }
    }
}

fn validate_position_count(expected: usize, actual: usize) -> Result<(), StructureBuildError> {
    if actual != expected {
        return Err(StructureBuildError::InstancePositionCountMismatch(
            LengthMismatch::new(Countable::Position, expected, actual),
        ));
    }
    Ok(())
}

/// A structure builder edit or the final build was rejected.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StructureBuildError {
    /// An added instance's positions do not match its molecule's atom count.
    InstancePositionCountMismatch(LengthMismatch),
    /// The structure cannot hold more atoms or residues.
    CapacityExceeded(CapacityExceeded),
    /// A topology edit or the topology build failed; see the source.
    Topology(TopologyBuildError),
    /// A chain, residue or atom-site edit failed; see the source.
    Hierarchy(crate::topology::HierarchyError),
    /// Final structure validation failed after topology publication.
    Structure(StructureError),
}

impl fmt::Display for StructureBuildError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InstancePositionCountMismatch(error) => error.fmt(formatter),
            Self::CapacityExceeded(error) => error.fmt(formatter),
            Self::Topology(_) => formatter.write_str("Cannot build the topology."),
            Self::Hierarchy(_) => formatter.write_str("Cannot build the hierarchy."),
            Self::Structure(error) => error.fmt(formatter),
        }
    }
}

impl std::error::Error for StructureBuildError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Topology(e) => Some(e),
            Self::Hierarchy(e) => Some(e),
            Self::Structure(e) => e.source(),
            _ => None,
        }
    }
}

impl From<DenseArrayError> for StructureBuildError {
    fn from(error: DenseArrayError) -> Self {
        StructureError::from(error).into()
    }
}

impl From<GeometryError> for StructureBuildError {
    fn from(error: GeometryError) -> Self {
        StructureError::from(error).into()
    }
}

/// The edits of a [`StructureBuilder`]'s staged topology that add no atoms:
/// definitions, classes, hierarchy and static annotations. Accessors consume
/// the view, so what they return stays bound to the builder borrow.
#[derive(Debug)]
pub(crate) struct StructureBuilderTopologyMut<'a> {
    topology: &'a mut TopologyBuilder,
}

impl<'a> StructureBuilderTopologyMut<'a> {
    /// See [`TopologyBuilder::hierarchy_mut`].
    pub(crate) fn hierarchy_mut(self) -> &'a mut HierarchyBuilder {
        self.topology.hierarchy_mut()
    }
    /// Stages a reusable definition without an instance; see
    /// [`StructureBuilder::add_instance`].
    pub(crate) fn add_molecule_definition(
        &mut self,
        molecule: Molecule,
    ) -> Result<MoleculeDefinitionId, TopologyBuildError> {
        self.topology.add_molecule_definition(molecule)
    }
    /// See [`TopologyBuilder::set_molecule_class`].
    pub(crate) fn set_molecule_class(
        &mut self,
        definition: MoleculeDefinitionId,
        class: MoleculeClass,
    ) -> Result<(), TopologyBuildError> {
        self.topology.set_molecule_class(definition, class)
    }
}

impl From<StructureError> for StructureBuildError {
    fn from(error: StructureError) -> Self {
        Self::Structure(error)
    }
}

impl From<TopologyBuildError> for StructureBuildError {
    fn from(error: TopologyBuildError) -> Self {
        Self::Topology(error)
    }
}

impl From<crate::topology::HierarchyError> for StructureBuildError {
    fn from(error: crate::topology::HierarchyError) -> Self {
        Self::Hierarchy(error)
    }
}
