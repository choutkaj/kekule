//! What a source states beyond the structure it was read into.
use crate::assembly::Assembly;
use crate::crystal::Crystal;
use crate::topology::{AtomIndex, Molecule, Topology};

use super::{AtomProvenance, EntityKind, PolymerEntity, SymmetryLink};

/// What the source of one structure states beyond the structure itself: the
/// block and coordinate model it was read from, each atom's source identity,
/// the crystal and links to its symmetry mates, polymer entities, and
/// biological assemblies.
///
/// It holds facts of the source, not how well reading went; the
/// [`StructureInterpretationReport`](crate::formats::StructureInterpretationReport)
/// holds that. Writers state it again, the
/// [native format](crate::native) stores it, and [`Self::follow_edit`] keeps
/// it for an edited structure.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct StructureProvenance {
    pub(crate) block_name: String,
    pub(crate) entity_definitions: usize,
    pub(crate) coordinate_models: usize,
    pub(crate) selected_model: Option<String>,
    pub(crate) ignored_coordinate_models: Vec<String>,
    pub(crate) space_group: Option<String>,
    pub(crate) crystal: Option<Crystal>,
    pub(crate) atoms: Vec<Option<AtomProvenance>>,
    pub(crate) symmetry_links: Vec<SymmetryLink>,
    pub(crate) polymer_entities: Vec<PolymerEntity>,
    pub(crate) assemblies: Vec<Assembly>,
}

impl StructureProvenance {
    /// The interpreted mmCIF data block's name, or the PDB entry's ID code
    /// from its `HEADER` record (empty without one).
    pub fn block_name(&self) -> &str {
        &self.block_name
    }

    /// The number of `_entity` definitions in the block; `0` for PDB entries.
    pub const fn entity_definitions(&self) -> usize {
        self.entity_definitions
    }

    /// The number of coordinate models in the source.
    pub const fn coordinate_models(&self) -> usize {
        self.coordinate_models
    }

    /// The ID of the interpreted coordinate model.
    pub fn selected_model(&self) -> Option<&str> {
        self.selected_model.as_deref()
    }

    /// The IDs of the source's other coordinate models, in source order.
    pub fn ignored_coordinate_models(&self) -> &[String] {
        &self.ignored_coordinate_models
    }

    /// The space group, other than P 1, that the source states with its unit
    /// cell. The coordinates are then the crystal's asymmetric unit, so the
    /// structure has no periodic cell. `None` for any other source.
    pub fn space_group(&self) -> Option<&str> {
        self.space_group.as_deref()
    }

    /// The crystal the source states: its unit cell, placed as the source
    /// fractionalizes its coordinates, and its space group, P 1 included.
    /// [`symmetry_mates`](crate::crystal::symmetry_mates) finds the
    /// structure's neighbours in it. `None` when the source states no cell
    /// or space group, or states ones that cannot be read; the report's
    /// issues say which.
    ///
    /// The space group's operations are those the source lists, in its
    /// order, when it lists them (`_space_group_symop.operation_xyz`,
    /// `_symmetry_equiv.pos_as_xyz`, PDB `REMARK 290`), and else those of
    /// the setting it names.
    ///
    /// The crystal is in the coordinate frame of the source. An edit of the
    /// structure keeps it, also one that moves the atoms: after a rigid
    /// motion of the whole structure the crystal no longer fits the
    /// coordinates.
    pub fn crystal(&self) -> Option<&Crystal> {
        self.crystal.as_ref()
    }

    /// The connection records between atoms of two symmetry copies, in
    /// record order; see [`SymmetryLink`].
    pub fn symmetry_links(&self) -> &[SymmetryLink] {
        &self.symmetry_links
    }

    /// The number of molecules of `topology` with a polymer or branched
    /// entity.
    pub fn macromolecules(&self, topology: &Topology) -> usize {
        self.count_molecules(topology, EntityKind::is_macro)
    }

    /// The number of molecules of `topology` that are not macromolecules,
    /// water included.
    pub fn small_molecules(&self, topology: &Topology) -> usize {
        topology.molecule_count() - self.macromolecules(topology)
    }

    /// The number of molecules of `topology` with a water entity.
    pub fn solvent_molecules(&self, topology: &Topology) -> usize {
        self.count_molecules(topology, |kind| *kind == EntityKind::Water)
    }

    fn count_molecules(&self, topology: &Topology, holds: impl Fn(&EntityKind) -> bool) -> usize {
        topology
            .molecules()
            .filter(|&molecule| self.entity_kinds(molecule).iter().any(&holds))
            .count()
    }

    /// The source identity of `atom`, or `None` when the source has no atom
    /// there, such as for an atom an edit added.
    pub fn atom(&self, atom: AtomIndex) -> Option<&AtomProvenance> {
        self.atoms.get(atom.index())?.as_ref()
    }

    /// The source identity of every atom, in atom order; `None` for atoms
    /// the source has not, such as those an edit added.
    pub fn atoms(&self) -> &[Option<AtomProvenance>] {
        &self.atoms
    }

    /// The entity kinds of `molecule`'s atoms, sorted and distinct.
    pub fn entity_kinds(&self, molecule: Molecule<'_>) -> Vec<EntityKind> {
        let mut kinds = molecule
            .atoms()
            .iter()
            .filter_map(|&atom| Some(self.atom(atom)?.entity_kind.clone()))
            .collect::<Vec<_>>();
        kinds.sort_unstable();
        kinds.dedup();
        kinds
    }

    /// The source entity IDs of `molecule`'s atoms, sorted and distinct;
    /// empty for PDB entries.
    pub fn entity_ids(&self, molecule: Molecule<'_>) -> Vec<&str> {
        let mut ids = molecule
            .atoms()
            .iter()
            .filter_map(|&atom| self.atom(atom)?.entity_id.as_deref())
            .collect::<Vec<_>>();
        ids.sort_unstable();
        ids.dedup();
        ids
    }

    /// The polymer entities the block states, in the block's order, with
    /// their canonical sequences and the structure's residues at each position.
    /// A PDB entry has one for each chain whose `SEQRES` sequence places its
    /// residues. Entities whose
    /// monomers neither `_entity_poly_seq` nor the atom sites give are left
    /// out. [`crate::sequence`] gives the sequences of the chains of any
    /// topology.
    pub fn polymer_entities(&self) -> &[PolymerEntity] {
        &self.polymer_entities
    }

    /// The biological assemblies the source states, in source order: mmCIF
    /// `_pdbx_struct_assembly`, PDB `REMARK 350` biomolecules. Assemblies
    /// that cannot be read are left out, with an issue each.
    /// [`Assembly::to_structure`] builds one.
    pub fn assemblies(&self) -> &[Assembly] {
        &self.assemblies
    }
}
