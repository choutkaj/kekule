//! The source identity of each interpreted atom and molecule instance.
use crate::topology::{InstanceAtomId, MoleculeInstanceId};

use super::EntityKind;

/// Stable source correspondence for one interpreted atom.
///
/// Residue, occurrence, asymmetry, and selected alternate-location fields are
/// retained independently of derived molecule-instance and dense ordering.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AtomProvenance {
    pub(crate) atom: InstanceAtomId,
    pub(crate) type_symbol: String,
    pub(crate) source_line: usize,
    pub(crate) source_order: usize,
    pub(crate) atom_site_id: Option<String>,
    pub(crate) label_atom_name: Option<String>,
    pub(crate) atom_name: String,
    pub(crate) auth_atom_name: Option<String>,
    pub(crate) label_component_id: Option<String>,
    pub(crate) component_id: String,
    pub(crate) auth_component_id: Option<String>,
    pub(crate) label_asym_id: Option<String>,
    pub(crate) asym_id: String,
    pub(crate) auth_asym_id: Option<String>,
    pub(crate) entity_id: Option<String>,
    pub(crate) entity_kind: EntityKind,
    pub(crate) residue_key: String,
    pub(crate) label_sequence_id: Option<i32>,
    pub(crate) author_sequence_id: Option<String>,
    pub(crate) insertion_code: Option<String>,
    pub(crate) occurrence: Option<usize>,
    pub(crate) selected_alternate_location: Option<String>,
}

impl AtomProvenance {
    /// The interpreted atom.
    pub const fn atom(&self) -> InstanceAtomId {
        self.atom
    }

    /// The 1-based source line of the atom's coordinate row or record.
    pub const fn source_line(&self) -> usize {
        self.source_line
    }

    /// `_atom_site.id`, or the PDB atom serial number; `None` when absent.
    pub fn atom_site_id(&self) -> Option<&str> {
        self.atom_site_id.as_deref()
    }

    /// Returns `_atom_site.label_atom_id`, falling back to
    /// `_atom_site.auth_atom_id` when the label identifier is absent.
    pub fn atom_name(&self) -> &str {
        &self.atom_name
    }

    /// Returns the source `_atom_site.label_atom_id`, without applying an
    /// author-identifier fallback.
    pub fn label_atom_name(&self) -> Option<&str> {
        self.label_atom_name.as_deref()
    }

    /// `_atom_site.auth_atom_id`, or the PDB atom name; `None` when absent.
    pub fn auth_atom_name(&self) -> Option<&str> {
        self.auth_atom_name.as_deref()
    }

    /// Returns `_atom_site.label_comp_id`, falling back to
    /// `_atom_site.auth_comp_id` when the label identifier is absent.
    pub fn component_id(&self) -> &str {
        &self.component_id
    }

    /// Returns the source `_atom_site.label_comp_id`, without applying an
    /// author-identifier fallback.
    pub fn label_component_id(&self) -> Option<&str> {
        self.label_component_id.as_deref()
    }

    /// `_atom_site.auth_comp_id`, or the PDB residue name; `None` when absent.
    pub fn auth_component_id(&self) -> Option<&str> {
        self.auth_component_id.as_deref()
    }

    /// Returns `_atom_site.label_asym_id`, falling back to
    /// `_atom_site.auth_asym_id` when the label identifier is absent.
    pub fn asym_id(&self) -> &str {
        &self.asym_id
    }

    /// Returns the source `_atom_site.label_asym_id`, without applying an
    /// author-identifier fallback.
    pub fn label_asym_id(&self) -> Option<&str> {
        self.label_asym_id.as_deref()
    }

    /// Returns the independently preserved author asymmetry identifier.
    pub fn auth_asym_id(&self) -> Option<&str> {
        self.auth_asym_id.as_deref()
    }

    /// `_atom_site.label_entity_id`; always `None` for PDB entries, which declare
    /// no entities.
    pub fn entity_id(&self) -> Option<&str> {
        self.entity_id.as_deref()
    }

    /// Returns the source or explicitly inferred entity kind for this atom.
    pub const fn entity_kind(&self) -> &EntityKind {
        &self.entity_kind
    }

    /// `_atom_site.label_seq_id`; always `None` for PDB entries.
    pub const fn label_sequence_id(&self) -> Option<i32> {
        self.label_sequence_id
    }

    /// `_atom_site.auth_seq_id`, or the PDB residue sequence number, as text;
    /// `None` when absent.
    pub fn author_sequence_id(&self) -> Option<&str> {
        self.author_sequence_id.as_deref()
    }

    /// `_atom_site.pdbx_PDB_ins_code`, or the PDB insertion code; `None` when
    /// absent.
    pub fn insertion_code(&self) -> Option<&str> {
        self.insertion_code.as_deref()
    }

    /// Returns the zero-based source occurrence discriminator used when both
    /// label and author sequence identifiers are absent.
    ///
    /// The discriminator is scoped to one coordinate model, asymmetry
    /// identifier, and component identifier. For a PDB entry it instead
    /// numbers the repeats of a residue identity that recurs in a chain, from
    /// `1`, and is `None` for its first occurrence.
    pub const fn occurrence(&self) -> Option<usize> {
        self.occurrence
    }

    /// Returns the alternate-location label selected for this source atom.
    ///
    /// This is coordinate-row provenance and is not topology atom identity.
    pub fn selected_alternate_location(&self) -> Option<&str> {
        self.selected_alternate_location.as_deref()
    }
}

/// Source correspondence for one interpreted molecule instance: its
/// structural instances, entities, and atoms.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InstanceProvenance {
    pub(crate) molecule: MoleculeInstanceId,
    pub(crate) coordinate_model_id: String,
    pub(crate) asym_ids: Vec<String>,
    pub(crate) entity_ids: Vec<String>,
    pub(crate) entity_kinds: Vec<EntityKind>,
    pub(crate) atoms: Vec<AtomProvenance>,
}

impl InstanceProvenance {
    /// The molecule instance.
    pub const fn instance(&self) -> MoleculeInstanceId {
        self.molecule
    }

    /// The ID of the coordinate model the instance was read from.
    pub fn coordinate_model_id(&self) -> &str {
        &self.coordinate_model_id
    }

    /// The structural instances (`label_asym_id`, or PDB chains) the molecule
    /// spans, sorted and distinct.
    pub fn asym_ids(&self) -> &[String] {
        &self.asym_ids
    }

    /// The source entity IDs the molecule spans, sorted and distinct; empty for
    /// PDB entries.
    pub fn entity_ids(&self) -> &[String] {
        &self.entity_ids
    }

    /// The entity kinds of the molecule's residues, sorted and distinct.
    pub fn entity_kinds(&self) -> &[EntityKind] {
        &self.entity_kinds
    }

    /// Source correspondence of every atom of the molecule.
    pub fn atoms(&self) -> &[AtomProvenance] {
        &self.atoms
    }
}
