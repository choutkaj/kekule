//! The source identity of each interpreted atom.

use super::EntityKind;

/// The source identity of one interpreted atom: its coordinate row, its
/// residue and chain as the source labels them, and its entity.
///
/// [`StructureProvenance::atom`](super::StructureProvenance::atom) gives the
/// one of each atom. Per-atom labels the topology does not carry, such as the
/// type symbol and the label and author chain identifiers, are kept here.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AtomProvenance {
    #[doc(hidden)]
    pub type_symbol: String,
    #[doc(hidden)]
    pub source_line: usize,
    #[doc(hidden)]
    pub source_order: usize,
    #[doc(hidden)]
    pub atom_site_id: Option<String>,
    #[doc(hidden)]
    pub atom_name: String,
    #[doc(hidden)]
    pub label_comp_id: Option<String>,
    #[doc(hidden)]
    pub component_id: String,
    #[doc(hidden)]
    pub author_comp_id: Option<String>,
    #[doc(hidden)]
    pub chain_label_id: Option<String>,
    #[doc(hidden)]
    pub asym_id: String,
    #[doc(hidden)]
    pub chain_author_id: Option<String>,
    #[doc(hidden)]
    pub entity_id: Option<String>,
    #[doc(hidden)]
    pub entity_kind: EntityKind,
    #[doc(hidden)]
    pub residue_key: String,
    #[doc(hidden)]
    pub label_seq_id: Option<i32>,
    #[doc(hidden)]
    pub author_seq_id: Option<String>,
    #[doc(hidden)]
    pub insertion_code: Option<String>,
    #[doc(hidden)]
    pub occurrence: Option<usize>,
    #[doc(hidden)]
    pub selected_alternate_location: Option<String>,
}

impl AtomProvenance {
    /// `_atom_site.type_symbol`, or the PDB element symbol, as the source
    /// writes it.
    pub fn type_symbol(&self) -> &str {
        &self.type_symbol
    }

    /// The atom's position among the interpreted coordinate rows.
    pub const fn source_order(&self) -> usize {
        self.source_order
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

    /// Returns `_atom_site.label_comp_id`, falling back to
    /// `_atom_site.auth_comp_id` when the label identifier is absent.
    pub fn component_id(&self) -> &str {
        &self.component_id
    }

    /// Returns the source `_atom_site.label_comp_id`, without applying an
    /// author-identifier fallback.
    pub fn label_comp_id(&self) -> Option<&str> {
        self.label_comp_id.as_deref()
    }

    /// `_atom_site.auth_comp_id`, or the PDB residue name; `None` when absent.
    pub fn author_comp_id(&self) -> Option<&str> {
        self.author_comp_id.as_deref()
    }

    /// Returns `_atom_site.label_asym_id`, falling back to
    /// `_atom_site.auth_asym_id` when the label identifier is absent.
    pub fn asym_id(&self) -> &str {
        &self.asym_id
    }

    /// Returns the source `_atom_site.label_asym_id`, without applying an
    /// author-identifier fallback.
    pub fn chain_label_id(&self) -> Option<&str> {
        self.chain_label_id.as_deref()
    }

    /// The chain identifier the authors gave: `_atom_site.auth_asym_id`, or the
    /// PDB chain identifier; `None` when absent.
    pub fn chain_author_id(&self) -> Option<&str> {
        self.chain_author_id.as_deref()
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
    pub const fn label_seq_id(&self) -> Option<i32> {
        self.label_seq_id
    }

    /// `_atom_site.auth_seq_id`, or the PDB residue sequence number, as text;
    /// `None` when absent.
    pub fn author_seq_id(&self) -> Option<&str> {
        self.author_seq_id.as_deref()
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
