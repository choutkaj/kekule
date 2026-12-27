//! One-structure coordination over the coordinate-free structural editor.
mod append;
mod inversion;
mod placement;
pub use append::{StructureAppend, StructureAppendReport};

use super::scalars::{b_factor_quantity, canonical_b_factor};
use super::{
    DenseArrayError, Geometry, GeometryData, GeometryError, Positions, Structure, StructureError,
};
use crate::ccd::ComponentLibrary;
use crate::diagnostics::{Countable, LengthMismatch};
use crate::draft::{Draft, DraftError};
use crate::fixed_u32_id::FixedId;
use crate::math::{PeriodicCell, Point3};
use crate::molecule::{Atom, BondOrder, Molecule};
use crate::properties::{LiveRows, OwnerProperties, PropertyError, PropertyTableMut};
use crate::topology::{
    edit::{
        EditAtomId, EditAtomSite, EditAtomSiteId, EditBond, EditBondId, EditChain, EditChainId,
        EditMolecule, EditPropertiesMut, EditPropertyTable, EditResidue, EditResidueId,
        TopologyEditError, TopologyEditor,
    },
    AtomSiteMetadata, MoleculeClass, MoleculeDefinitionId, MoleculeInstanceId, ResidueClass,
    TopologyAtomIndex,
};
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};
use std::fmt;
use std::sync::Arc;

/// Detached structural editing for one geometry-bearing molecular system.
///
/// Positions accompany atom insertion and follow stable editing handles through
/// deletion, splitting and merging. The coordinate-free [`TopologyEditor`] is
/// readable through [`Self::topology`] (`editor.topology().atoms()`, ...);
/// structural changes go through the coordinated methods here so geometry stays
/// in step, and [`Self::topology_mut`] reaches the topology edits that need no
/// coordination: static annotations and class assignments. Structure
/// annotations are addressed by editing handle through [`Self::properties_mut`].
/// Generic coordinate changes preserve stored annotations without asserting
/// that arbitrary derived values remain valid. Velocities and forces follow
/// surviving atoms; an edit that adds atoms clears them, since they cover the
/// earlier atoms only.
///
/// A coordinated structural edit fails with [`StructureEditError::Topology`]
/// when the [`TopologyEditor`] method of the same name would fail, for example
/// on a handle that names no live entity, and a failed edit changes nothing.
///
/// ```
/// use kekule::{molecule::{Atom, Element, BondOrder}, math::Point3,
///     structure::StructureEditor, units::{Quantity, ANGSTROM}};
/// let mut editor = StructureEditor::new();
/// let c = editor.add_atom(Atom::new(Element::from_symbol("C").unwrap()),
///     Quantity::new(Point3::origin(), ANGSTROM))?;
/// let o = editor.add_atom(Atom::new(Element::from_symbol("O").unwrap()),
///     Quantity::new(Point3::new(1.4, 0.0, 0.0), ANGSTROM))?;
/// editor.add_bond(c, o, BondOrder::Single)?;
/// let structure = editor.finish()?;
/// assert_eq!(structure.topology().instance_count(), 1);
/// assert_eq!(structure.atom_count(), 2);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct StructureEditor {
    topology: TopologyEditor,
    /// Geometry state in private editor slot order.
    slots: GeometryData,
    /// The caller's templates, which name new atoms before the bundled ones.
    components: Option<Arc<ComponentLibrary>>,
}

impl Structure {
    /// Starts a detached draft from a copy of this structure.
    pub fn to_editor(&self) -> StructureEditor {
        self.clone().into_editor()
    }
    /// Moves the geometry state into a draft while retaining the shared
    /// topology. Source slots are source dense indices. The draft shares the
    /// source's positions, occupancies, B factors, velocities, and forces
    /// until one is written.
    pub fn into_editor(self) -> StructureEditor {
        let (topology, geometry) = self.into_parts();
        StructureEditor {
            topology: TopologyEditor::from_topology(topology),
            slots: geometry.into_data(),
            components: None,
        }
    }
}

impl Default for StructureEditor {
    fn default() -> Self {
        Self::new()
    }
}

impl Draft for StructureEditor {
    type Published = Structure;
    type Error = StructureEditError;
    fn into_published(self) -> Result<Structure, StructureEditError> {
        self.finish()
    }
}

impl StructureEditor {
    /// An empty draft with no atoms, positions, cell or annotations, for
    /// building a structure atom by atom with derived coordinates
    /// ([`Self::place_atom`], [`Self::place_fragment`]).
    pub fn new() -> Self {
        Self {
            topology: TopologyEditor::new(),
            slots: GeometryData::default(),
            components: None,
        }
    }
    /// The templates that name new atoms, besides the
    /// [bundled](ComponentLibrary::bundled) ones; none in a new draft.
    pub fn components(&self) -> Option<&Arc<ComponentLibrary>> {
        self.components.as_ref()
    }
    /// Sets [`Self::components`]. A hydrogen that a placement edit adds, as
    /// [`Self::add_hydrogens`] and [`Self::attach_atom`] do, takes the name its
    /// residue's component gives the hydrogens of the atom it is bonded to.
    /// Without a template it takes a number, `H1`. The caller's template of a
    /// component applies before the bundled one, as in
    /// [`ConnectivityOptions::with_components`](crate::macromolecular::ConnectivityOptions::with_components).
    ///
    /// For the components of a dictionary, load those the structure names:
    ///
    /// ```no_run
    /// use std::sync::Arc;
    /// use kekule::components::ComponentDictionary;
    /// use kekule::hydrogens::AddHydrogensOptions;
    /// use kekule::structure::Structure;
    ///
    /// fn protonate(
    ///     structure: &Structure,
    ///     dictionary: &ComponentDictionary,
    /// ) -> Result<Structure, Box<dyn std::error::Error>> {
    ///     let names = structure.topology().residues().map(|residue| residue.name());
    ///     let components = dictionary.library(names)?;
    ///     let mut editor = structure.to_editor();
    ///     editor.set_components(Some(Arc::new(components)));
    ///     let atoms = editor.topology().atoms().map(|(atom, _)| atom).collect::<Vec<_>>();
    ///     editor.add_hydrogens(atoms, AddHydrogensOptions::default())?;
    ///     Ok(editor.finish()?)
    /// }
    /// ```
    pub fn set_components(&mut self, components: Option<Arc<ComponentLibrary>>) {
        self.components = components;
    }
    /// Clears structure, geometry, hierarchy, cell and annotations in the draft.
    /// [`Self::components`] stay.
    pub fn clear(&mut self) {
        self.topology.clear();
        self.slots = GeometryData::default();
    }
    /// The coordinate-free structural draft.
    pub fn topology(&self) -> &TopologyEditor {
        &self.topology
    }
    /// The topology edits that need no coordination with geometry: static
    /// annotations and class assignments.
    pub fn topology_mut(&mut self) -> StructureEditorTopologyMut<'_> {
        StructureEditorTopologyMut {
            topology: &mut self.topology,
        }
    }
    /// Structure annotations, addressed by editing handle.
    pub fn properties(&self) -> StructureEditorProperties<'_> {
        StructureEditorProperties { editor: self }
    }
    /// Mutable structure annotations, addressed by editing handle. Structural
    /// edits clear the owner annotations.
    pub fn properties_mut(&mut self) -> StructureEditorPropertiesMut<'_> {
        StructureEditorPropertiesMut { editor: self }
    }
    /// Gives an intact source instance the stereo elements and enhanced stereo
    /// groups of `molecule`, which has its atoms and bonds; see
    /// [`TopologyEditor::replace_source_instance_stereo`]. Positions are kept.
    pub fn replace_source_instance_stereo(
        &mut self,
        instance: MoleculeInstanceId,
        molecule: &crate::molecule::Molecule,
    ) -> Result<(), StructureEditError> {
        self.structural(|topology| topology.replace_source_instance_stereo(instance, molecule))
    }

    /// Adds an isolated atom at `position`, accepting any length unit.
    ///
    /// Bond it to an existing atom or publish it as a new molecule instance; see
    /// [`TopologyEditor::add_atom`].
    ///
    /// # Errors
    ///
    /// Returns [`StructureEditError::Position`] when the unit is not a length,
    /// [`StructureEditError::NonFinitePosition`] when the converted position is not
    /// finite, and [`StructureEditError::Geometry`] when capacity is exhausted. The
    /// draft is unchanged on error.
    pub fn add_atom(
        &mut self,
        atom: Atom,
        position: Quantity<Point3>,
    ) -> Result<EditAtomId, StructureEditError> {
        let point = checked_point(position, None)?;
        self.slots.try_reserve_atoms(1)?;
        let id = self.structural(|topology| topology.add_atom(atom))?;
        let slot = self.topology.atom_slot(id)?;
        self.slots
            .positions
            .set(slot, Quantity::new(point, CANONICAL_LENGTH_UNIT))?;
        Ok(id)
    }
    /// Adds a complete molecule instance with positions in the molecule's atom
    /// order; see [`TopologyEditor::add_molecule`].
    ///
    /// # Errors
    ///
    /// Returns [`StructureEditError::Position`] when the position count differs from
    /// the molecule's atom count, [`StructureEditError::Geometry`] when capacity is
    /// exhausted, and [`StructureEditError::Topology`] when the molecule is rejected.
    pub fn add_molecule(
        &mut self,
        molecule: impl Into<Arc<Molecule>>,
        positions: &Positions,
    ) -> Result<EditMolecule, StructureEditError> {
        let molecule = molecule.into();
        if positions.len() != molecule.atom_count() {
            return Err(DenseArrayError::CountMismatch(LengthMismatch::new(
                Countable::Row,
                molecule.atom_count(),
                positions.len(),
            ))
            .into());
        }
        self.slots.try_reserve_atoms(positions.len())?;
        let first = self.topology.atom_slot_count();
        let added = self.structural(|topology| topology.add_molecule(molecule))?;
        let staged = (first..)
            .zip(positions.values().value().iter().copied())
            .collect::<Vec<_>>();
        self.slots.positions.set_canonical_batch(&staged)?;
        Ok(added)
    }
    /// Adds an instance of one of the source topology's definitions with
    /// positions in the definition's atom order; see
    /// [`TopologyEditor::add_instance`].
    ///
    /// # Errors
    ///
    /// Returns [`StructureEditError::Position`] when the position count differs from
    /// the definition's atom count, [`StructureEditError::Geometry`] when capacity is
    /// exhausted, and [`StructureEditError::Topology`] when the source has no
    /// such definition.
    pub fn add_instance(
        &mut self,
        definition: MoleculeDefinitionId,
        positions: &Positions,
    ) -> Result<EditMolecule, StructureEditError> {
        let atoms = self
            .topology
            .source_topology()
            .and_then(|source| source.definition(definition))
            .map(|stored| stored.molecule().atom_count())
            .ok_or(TopologyEditError::InvalidSourceDefinition(definition))?;
        if positions.len() != atoms {
            return Err(DenseArrayError::CountMismatch(LengthMismatch::new(
                Countable::Row,
                atoms,
                positions.len(),
            ))
            .into());
        }
        self.slots.try_reserve_atoms(positions.len())?;
        let first = self.topology.atom_slot_count();
        let added = self.structural(|topology| topology.add_instance(definition))?;
        let staged = (first..)
            .zip(positions.values().value().iter().copied())
            .collect::<Vec<_>>();
        self.slots.positions.set_canonical_batch(&staged)?;
        Ok(added)
    }
    /// Replaces the chemistry of one atom, keeping its position and annotations,
    /// and returns the previous atom.
    pub fn replace_atom(&mut self, id: EditAtomId, atom: Atom) -> Result<Atom, StructureEditError> {
        self.structural(|t| t.replace_atom(id, atom))
    }
    /// Deletes one atom, its incident bonds, hierarchy site, position and
    /// annotations, and returns the deleted atom.
    pub fn delete_atom(&mut self, id: EditAtomId) -> Result<Atom, StructureEditError> {
        self.structural(|t| t.delete_atom(id))
    }
    /// Deletes several atoms as [`Self::delete_atom`] does, returning them in
    /// handle order. Every handle is validated before any atom is deleted;
    /// duplicates are ignored.
    pub fn delete_atoms(
        &mut self,
        ids: impl IntoIterator<Item = EditAtomId>,
    ) -> Result<Vec<(EditAtomId, Atom)>, StructureEditError> {
        self.structural(|t| t.delete_atoms(ids))
    }
    /// Deletes every live atom not in `ids`, returning the deleted atoms in
    /// handle order.
    pub fn retain_atoms(
        &mut self,
        ids: impl IntoIterator<Item = EditAtomId>,
    ) -> Result<Vec<(EditAtomId, Atom)>, StructureEditError> {
        self.structural(|t| t.retain_atoms(ids))
    }
    /// Deletes surviving atoms of a source instance and their geometry.
    /// See [`TopologyEditor::delete_instance`] for semantics after splits/merges.
    pub fn delete_instance(
        &mut self,
        id: MoleculeInstanceId,
    ) -> Result<Vec<(EditAtomId, Atom)>, StructureEditError> {
        self.structural(|t| t.delete_instance(id))
    }
    /// Adds an asserted bond between two live atoms; atoms of different
    /// instances are merged. See [`TopologyEditor::add_bond`].
    pub fn add_bond(
        &mut self,
        a: EditAtomId,
        b: EditAtomId,
        order: BondOrder,
    ) -> Result<EditBondId, StructureEditError> {
        self.structural(|t| t.add_bond(a, b, order))
    }
    /// Deletes one bond and its annotations, returning it. Positions are kept.
    pub fn delete_bond(&mut self, id: EditBondId) -> Result<EditBond, StructureEditError> {
        self.structural(|t| t.delete_bond(id))
    }
    /// Deletes several bonds, returning them in handle order. Every handle is
    /// validated first; duplicates are ignored.
    pub fn delete_bonds(
        &mut self,
        ids: impl IntoIterator<Item = EditBondId>,
    ) -> Result<Vec<(EditBondId, EditBond)>, StructureEditError> {
        self.structural(|t| t.delete_bonds(ids))
    }
    /// Changes the represented order of one bond; see
    /// [`TopologyEditor::set_bond_order`].
    pub fn set_bond_order(
        &mut self,
        id: EditBondId,
        order: BondOrder,
    ) -> Result<(), StructureEditError> {
        self.structural(|t| t.set_bond_order(id, order))
    }
    /// Rewires one bond, keeping its handle and annotations; see
    /// [`TopologyEditor::set_bond_endpoints`].
    pub fn set_bond_endpoints(
        &mut self,
        id: EditBondId,
        a: EditAtomId,
        b: EditAtomId,
    ) -> Result<(), StructureEditError> {
        self.structural(|t| t.set_bond_endpoints(id, a, b))
    }
    /// Replaces the endpoints and order of one bond transactionally, returning
    /// the previous bond.
    pub fn replace_bond(
        &mut self,
        id: EditBondId,
        replacement: EditBond,
    ) -> Result<EditBond, StructureEditError> {
        self.structural(|t| t.replace_bond(id, replacement))
    }
    /// Copies positions in live atom-handle order, the order of
    /// [`TopologyEditor::atom_ids`]. Publication keeps it, except that an
    /// added atom joins its residue's atoms.
    pub fn positions(&self) -> Positions {
        self.slots
            .positions
            .select_indices(&self.atom_slots())
            .expect("live atoms have position slots")
    }
    /// The draft position of one atom, or `None` when `id` names no live atom.
    pub fn position(&self, id: EditAtomId) -> Option<Quantity<Point3>> {
        self.slots.positions.get(self.topology.atom_slot(id).ok()?)
    }
    /// Replaces the draft position of one atom, accepting any length unit.
    ///
    /// # Errors
    ///
    /// Returns [`StructureEditError::Topology`] when `id` names no live atom and
    /// [`StructureEditError::Geometry`] when the unit is not a length or the converted
    /// position is not finite.
    pub fn set_position(
        &mut self,
        id: EditAtomId,
        position: Quantity<Point3>,
    ) -> Result<(), StructureEditError> {
        let slot = self.topology.atom_slot(id)?;
        Ok(self.slots.positions.set(slot, position)?)
    }
    /// Replaces all live positions transactionally in [`TopologyEditor::atom_ids`] order.
    pub fn set_positions<T: AsRef<[Point3]>>(
        &mut self,
        positions: Quantity<T>,
    ) -> Result<(), StructureEditError> {
        let positions = Positions::new(positions)?;
        if positions.len() != self.topology.atom_count() {
            return Err(DenseArrayError::CountMismatch(LengthMismatch::new(
                Countable::Row,
                self.topology.atom_count(),
                positions.len(),
            ))
            .into());
        }
        let staged = self
            .atom_slots()
            .into_iter()
            .zip(positions.values().value().iter().copied())
            .collect::<Vec<_>>();
        Ok(self.slots.positions.set_canonical_batch(&staged)?)
    }
    /// Checked sparse coordinate batch; repeated handles are applied in input order.
    pub fn set_atom_positions(
        &mut self,
        values: impl IntoIterator<Item = (EditAtomId, Quantity<Point3>)>,
    ) -> Result<(), StructureEditError> {
        let staged = values
            .into_iter()
            .map(|(id, value)| {
                Ok((
                    self.topology.atom_slot(id)?,
                    checked_point(value, Some(id))?,
                ))
            })
            .collect::<Result<Vec<_>, StructureEditError>>()?;
        Ok(self.slots.positions.set_canonical_batch(&staged)?)
    }
    /// The draft periodic cell, or `None` for a non-periodic structure.
    pub fn cell(&self) -> Option<&PeriodicCell> {
        self.slots.cell.as_ref()
    }
    /// Replaces the draft periodic cell; positions are not wrapped or rescaled.
    pub fn set_cell(&mut self, cell: Option<PeriodicCell>) {
        self.slots.cell = cell;
    }
    /// The draft occupancy of one atom; `None` when it is unset or `id` names
    /// no live atom.
    pub fn occupancy(&self, id: EditAtomId) -> Option<f64> {
        self.slots
            .occupancies
            .get(atom_row(self.topology.atom_slot(id).ok()?))
    }
    /// Sets or, with `None`, clears the draft occupancy of one atom.
    ///
    /// # Errors
    ///
    /// Returns [`StructureEditError::Topology`] when `id` names no live atom and
    /// [`StructureEditError::Geometry`] when the occupancy is not finite.
    pub fn set_occupancy(
        &mut self,
        id: EditAtomId,
        value: Option<f64>,
    ) -> Result<(), StructureEditError> {
        let slot = self.topology.atom_slot(id)?;
        let len = self.slots.positions.len();
        Ok(self.slots.occupancies.set(atom_row(slot), len, value)?)
    }
    /// The draft B-factor of one atom; `None` when it is unset or `id` names
    /// no live atom.
    pub fn b_factor(&self, id: EditAtomId) -> Option<Quantity<f64>> {
        b_factor_quantity(
            self.slots
                .b_factors
                .get(atom_row(self.topology.atom_slot(id).ok()?)),
        )
    }
    /// Sets or, with `None`, clears the draft isotropic B-factor of one atom,
    /// accepting any area unit.
    ///
    /// # Errors
    ///
    /// Returns [`StructureEditError::Topology`] when `id` names no live atom and
    /// [`StructureEditError::Geometry`] when the unit is not an area or the value is
    /// not finite.
    pub fn set_b_factor(
        &mut self,
        id: EditAtomId,
        value: Option<Quantity<f64>>,
    ) -> Result<(), StructureEditError> {
        let slot = self.topology.atom_slot(id)?;
        let value = canonical_b_factor(value)?;
        let len = self.slots.positions.len();
        Ok(self.slots.b_factors.set(atom_row(slot), len, value)?)
    }

    /// Adds a hierarchy chain with a label and optional author identifier; see
    /// [`TopologyEditor::add_chain`].
    pub fn add_chain(
        &mut self,
        label: impl Into<String>,
        author: Option<String>,
    ) -> Result<EditChainId, StructureEditError> {
        self.structural(|t| t.add_chain(label, author))
    }
    /// Adds a residue to a chain; see [`TopologyEditor::add_residue`].
    pub fn add_residue(
        &mut self,
        chain: EditChainId,
        name: impl Into<String>,
        label_seq: Option<i32>,
        author_seq: Option<String>,
        insertion: Option<String>,
    ) -> Result<EditResidueId, StructureEditError> {
        self.structural(|t| t.add_residue(chain, name, label_seq, author_seq, insertion))
    }
    /// Adds a residue just before another in its chain; see
    /// [`TopologyEditor::add_residue_before`].
    pub fn add_residue_before(
        &mut self,
        next: EditResidueId,
        name: impl Into<String>,
        label_seq: Option<i32>,
        author_seq: Option<String>,
        insertion: Option<String>,
    ) -> Result<EditResidueId, StructureEditError> {
        self.structural(|t| t.add_residue_before(next, name, label_seq, author_seq, insertion))
    }
    /// Adds a residue just after another in its chain; see
    /// [`TopologyEditor::add_residue_after`].
    pub fn add_residue_after(
        &mut self,
        previous: EditResidueId,
        name: impl Into<String>,
        label_seq: Option<i32>,
        author_seq: Option<String>,
        insertion: Option<String>,
    ) -> Result<EditResidueId, StructureEditError> {
        self.structural(|t| t.add_residue_after(previous, name, label_seq, author_seq, insertion))
    }
    /// Places one atom in a residue as an atom site; see
    /// [`TopologyEditor::add_atom_site`].
    pub fn add_atom_site(
        &mut self,
        residue: EditResidueId,
        atom: EditAtomId,
        metadata: AtomSiteMetadata,
    ) -> Result<EditAtomSiteId, StructureEditError> {
        self.structural(|t| t.add_atom_site(residue, atom, metadata))
    }
    /// Renames one residue in place; see [`TopologyEditor::set_residue_name`].
    pub fn set_residue_name(
        &mut self,
        id: EditResidueId,
        name: impl Into<String>,
    ) -> Result<(), StructureEditError> {
        self.structural(|t| t.set_residue_name(id, name))
    }
    /// See [`TopologyEditor::set_residue_component_ids`].
    pub fn set_residue_component_ids(
        &mut self,
        id: EditResidueId,
        label: Option<String>,
        author: Option<String>,
    ) -> Result<(), StructureEditError> {
        self.structural(|t| t.set_residue_component_ids(id, label, author))
    }
    /// Replaces the label and author identifiers of one chain.
    pub fn set_chain_identifiers(
        &mut self,
        id: EditChainId,
        label: impl Into<String>,
        author: Option<String>,
    ) -> Result<(), StructureEditError> {
        self.structural(|t| t.set_chain_identifiers(id, label, author))
    }
    /// Replaces the metadata of one atom site.
    pub fn set_atom_site_metadata(
        &mut self,
        id: EditAtomSiteId,
        metadata: AtomSiteMetadata,
    ) -> Result<(), StructureEditError> {
        self.structural(|t| t.set_atom_site_metadata(id, metadata))
    }
    /// Moves one atom site to another residue.
    pub fn set_atom_site_residue(
        &mut self,
        id: EditAtomSiteId,
        residue: EditResidueId,
    ) -> Result<(), StructureEditError> {
        self.structural(|t| t.set_atom_site_residue(id, residue))
    }
    /// Deletes one hierarchy chain, returning it; see
    /// [`TopologyEditor::delete_chain`]. Atoms and positions are kept.
    pub fn delete_chain(&mut self, id: EditChainId) -> Result<EditChain, StructureEditError> {
        self.structural(|t| t.delete_chain(id))
    }
    /// Deletes one hierarchy residue, returning it; see
    /// [`TopologyEditor::delete_residue`]. Atoms and positions are kept.
    pub fn delete_residue(&mut self, id: EditResidueId) -> Result<EditResidue, StructureEditError> {
        self.structural(|t| t.delete_residue(id))
    }
    /// Removes one atom site from the hierarchy, returning it. The atom and its
    /// position are kept.
    pub fn delete_atom_site(
        &mut self,
        id: EditAtomSiteId,
    ) -> Result<EditAtomSite, StructureEditError> {
        self.structural(|t| t.delete_atom_site(id))
    }
    /// The error [`Self::finish`] would return, leaving the draft unchanged.
    pub fn validate(&self) -> Result<(), StructureEditError> {
        self.check()
    }
    /// Publishes the completed structure, preserving coordinates and entity properties.
    /// Editing handles are draft-only; inspect the returned structure for its final IDs.
    pub fn finish(self) -> Result<Structure, StructureEditError> {
        let published = self.topology.into_publication()?;
        structure_from(&self.slots, published)
    }
    /// Publishes the structure and maps surviving draft atom/bond handles to its layout.
    pub fn finish_with_correspondence(
        self,
    ) -> Result<(Structure, crate::topology::edit::EditCorrespondence), StructureEditError> {
        let (published, correspondence) = self.topology.into_mapped_publication()?;
        Ok((structure_from(&self.slots, published)?, correspondence))
    }
    /// Publishes a structure, returning the draft with any publication error.
    pub fn try_finish(self) -> Result<Structure, DraftError<Self, StructureEditError>> {
        self.attempt()
    }

    /// Runs one topology edit and keeps slot rows in step: new slots get rows,
    /// dead slots lose their annotations, and a structural change clears
    /// structure owner properties.
    fn structural<T>(
        &mut self,
        edit: impl FnOnce(&mut TopologyEditor) -> Result<T, TopologyEditError>,
    ) -> Result<T, StructureEditError> {
        let revision = self.topology.structural_revision;
        let mark = self.topology.deletion_mark();
        let result = edit(&mut self.topology)?;
        self.slots.resize_slots(
            self.topology.atom_slot_count(),
            self.topology.bond_slot_count(),
        );
        if self.topology.structural_revision != revision {
            self.slots.properties.owner_mut().clear();
        }
        // Only the rows this edit freed are cleared; earlier ones already were.
        let (atoms, bonds) = self.topology.deleted_slots_since(mark);
        self.slots.clear_atom_rows(atoms);
        self.slots.clear_bond_rows(bonds);
        Ok(result)
    }
    fn atom_slots(&self) -> Vec<usize> {
        self.topology.live_atom_slots()
    }
}

/// The structure of a published topology and the draft geometry rows its
/// atoms and bonds come from.
fn structure_from(
    slots: &GeometryData,
    published: crate::topology::editor::TopologyPublication,
) -> Result<Structure, StructureEditError> {
    let mut data = slots.project(&published.atom_slots, &published.bond_slots)?;
    *data.properties.owner_mut() = slots.properties.owner().clone();
    Ok(Structure::from_parts(
        published.topology,
        Geometry::from_data(data),
    )?)
}

fn atom_row(slot: usize) -> TopologyAtomIndex {
    TopologyAtomIndex::from_index(slot)
}

/// The topology edits of a [`StructureEditor`] that need no coordination with
/// geometry: static annotations and class assignments. Accessors consume the
/// view, so what they return stays bound to the editor borrow.
#[derive(Debug)]
pub struct StructureEditorTopologyMut<'a> {
    topology: &'a mut TopologyEditor,
}

impl<'a> StructureEditorTopologyMut<'a> {
    /// Static topology annotations; see [`TopologyEditor::properties_mut`].
    pub fn properties_mut(self) -> EditPropertiesMut<'a> {
        self.topology.properties_mut()
    }
    /// See [`TopologyEditor::set_molecule_class`].
    pub fn set_molecule_class(
        &mut self,
        atom: EditAtomId,
        class: MoleculeClass,
    ) -> Result<(), TopologyEditError> {
        self.topology.set_molecule_class(atom, class)
    }
    /// See [`TopologyEditor::clear_molecule_class`].
    pub fn clear_molecule_class(&mut self, atom: EditAtomId) -> Result<(), TopologyEditError> {
        self.topology.clear_molecule_class(atom)
    }
    /// See [`TopologyEditor::set_residue_class`].
    pub fn set_residue_class(
        &mut self,
        residue: EditResidueId,
        class: ResidueClass,
    ) -> Result<(), TopologyEditError> {
        self.topology.set_residue_class(residue, class)
    }
    /// See [`TopologyEditor::clear_residue_class`].
    pub fn clear_residue_class(&mut self, residue: EditResidueId) -> Result<(), TopologyEditError> {
        self.topology.clear_residue_class(residue)
    }
}

/// Structure annotations of a [`StructureEditor`], addressed by editing handle.
#[derive(Debug, Clone, Copy)]
pub struct StructureEditorProperties<'a> {
    editor: &'a StructureEditor,
}

impl<'a> StructureEditorProperties<'a> {
    /// Structure-level owner annotations.
    pub fn owner(&self) -> &'a OwnerProperties {
        self.editor.slots.properties.owner()
    }
    /// Atom annotations.
    pub fn atoms(&self) -> EditPropertyTable<'a, EditAtomId> {
        EditPropertyTable::new(
            self.editor.slots.properties.atoms().raw(),
            self.editor.topology.atom_rows(),
        )
    }
    /// Bond annotations.
    pub fn bonds(&self) -> EditPropertyTable<'a, EditBondId> {
        EditPropertyTable::new(
            self.editor.slots.properties.bonds().raw(),
            self.editor.topology.bond_rows(),
        )
    }
}

/// Mutable structure annotations of a [`StructureEditor`], addressed by editing
/// handle; see [`PropertyTableMut`] for the table methods.
#[derive(Debug)]
pub struct StructureEditorPropertiesMut<'a> {
    editor: &'a mut StructureEditor,
}

impl StructureEditorPropertiesMut<'_> {
    /// Structure-level owner annotations.
    pub fn owner(&self) -> &OwnerProperties {
        self.editor.slots.properties.owner()
    }
    /// Structure-level owner annotations. Structural edits clear them.
    pub fn owner_mut(&mut self) -> &mut OwnerProperties {
        self.editor.slots.properties.owner_mut()
    }
    /// Atom annotations.
    pub fn atoms_mut(&mut self) -> PropertyTableMut<'_, EditAtomId> {
        let editor = &mut *self.editor;
        PropertyTableMut::new(
            editor.slots.properties.atom_table_mut(),
            LiveRows::Handles(editor.topology.atom_rows()),
            None,
        )
    }
    /// Bond annotations.
    pub fn bonds_mut(&mut self) -> PropertyTableMut<'_, EditBondId> {
        let editor = &mut *self.editor;
        PropertyTableMut::new(
            editor.slots.properties.bond_table_mut(),
            LiveRows::Handles(editor.topology.bond_rows()),
            None,
        )
    }
}

/// A canonical finite point for editor atom `atom`, or for an atom being
/// added when `atom` is `None`.
fn checked_point(
    position: Quantity<Point3>,
    atom: Option<EditAtomId>,
) -> Result<Point3, StructureEditError> {
    let point = position
        .into_unit(CANONICAL_LENGTH_UNIT)
        .map_err(DenseArrayError::from)?
        .into_value();
    if !point.is_finite() {
        return Err(StructureEditError::NonFinitePosition { atom });
    }
    Ok(point)
}

/// A structure edit was rejected.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StructureEditError {
    /// Editing the topology failed; see the source.
    Topology(TopologyEditError),
    /// Dense per-atom state is invalid; see the source.
    Position(Box<DenseArrayError>),
    /// A position is not finite: of editor atom `atom`, or of the atom being
    /// added when `atom` is `None`.
    NonFinitePosition {
        /// The editor atom.
        atom: Option<EditAtomId>,
    },
    /// A property edit failed; see the source.
    Property(Box<PropertyError>),
    /// Geometry state is invalid; see the source.
    Geometry(GeometryError),
    /// The edited structure is invalid; see the source.
    Structure(StructureError),
    /// A periodic source cannot be imported under the destination's cell.
    IncompatibleAppendCell,
    /// An imported geometry property cannot be combined with its destination table.
    AppendProperty {
        /// The table whose rows could not be appended.
        domain: crate::properties::PropertyDomain,
        /// The cause, also the source.
        error: Box<PropertyError>,
    },
}
impl fmt::Display for StructureEditError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Topology(error) => error.fmt(f),
            Self::Position(error) => error.fmt(f),
            Self::NonFinitePosition { atom: Some(atom) } => {
                write!(f, "The position of {atom} is not finite.")
            }
            Self::NonFinitePosition { atom: None } => {
                f.write_str("The position of the added atom is not finite.")
            }
            Self::Property(error) => error.fmt(f),
            Self::Geometry(error) => error.fmt(f),
            Self::Structure(error) => error.fmt(f),
            Self::IncompatibleAppendCell => f.write_str(
                "The appended structure has a different periodic cell. Set the destination cell or remove the source cell first.",
            ),
            Self::AppendProperty { domain, .. } => {
                write!(f, "Cannot append the {domain} properties.")
            }
        }
    }
}
impl std::error::Error for StructureEditError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Topology(e) => e.source(),
            Self::Position(e) => e.source(),
            Self::Property(e) => e.source(),
            Self::Geometry(e) => e.source(),
            Self::Structure(e) => e.source(),
            Self::AppendProperty { error, .. } => Some(error.as_ref()),
            Self::IncompatibleAppendCell | Self::NonFinitePosition { .. } => None,
        }
    }
}
impl From<TopologyEditError> for StructureEditError {
    fn from(error: TopologyEditError) -> Self {
        Self::Topology(error)
    }
}
impl From<DenseArrayError> for StructureEditError {
    fn from(error: DenseArrayError) -> Self {
        Self::Position(Box::new(error))
    }
}
impl From<PropertyError> for StructureEditError {
    fn from(error: PropertyError) -> Self {
        Self::Property(Box::new(error))
    }
}
impl From<GeometryError> for StructureEditError {
    fn from(error: GeometryError) -> Self {
        Self::Geometry(error)
    }
}
impl From<StructureError> for StructureEditError {
    fn from(error: StructureError) -> Self {
        Self::Structure(error)
    }
}

#[cfg(test)]
mod tests;
