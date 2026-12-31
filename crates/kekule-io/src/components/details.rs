//! What a dictionary entry states about its component beside the template:
//! its place in the dictionary and its names in other notations.

use kekule_core::diagnostics::FormatError;
use crate::mmcif::cif::MmcifBlock;

use super::dictionary::{category, check_component, parent_ids};

/// What the Chemical Component Dictionary states about a component beside
/// its template: its release status, replacement, synonyms, and descriptors.
///
/// Templates and interpretation use none of it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ComponentDetails {
    pub(super) release_status: Option<String>,
    pub(super) replaced_by: Vec<String>,
    pub(super) modified: Option<String>,
    pub(super) synonyms: Vec<String>,
    pub(super) smiles: Option<String>,
    pub(super) inchi_key: Option<String>,
}

impl ComponentDetails {
    /// The release status (`_chem_comp.pdbx_release_status`), such as `REL`
    /// or `OBS`; `None` when not stated.
    pub fn release_status(&self) -> Option<&str> {
        self.release_status.as_deref()
    }

    /// Whether the dictionary has withdrawn the component (`OBS`). Older
    /// files may still name it.
    pub fn is_obsolete(&self) -> bool {
        self.release_status() == Some("OBS")
    }

    /// The identifiers of the components that replace a withdrawn one
    /// (`_chem_comp.pdbx_replaced_by`); empty when none does.
    pub fn replaced_by(&self) -> &[String] {
        &self.replaced_by
    }

    /// The date of the entry's last change (`_chem_comp.pdbx_modified_date`),
    /// such as `2026-11-13`.
    pub fn modified(&self) -> Option<&str> {
        self.modified.as_deref()
    }

    /// Other names of the component (`_pdbx_chem_comp_synonyms.name`, else
    /// `_chem_comp.pdbx_synonyms`).
    pub fn synonyms(&self) -> &[String] {
        &self.synonyms
    }

    /// The SMILES the entry lists: the canonical isomeric one of the OpenEye
    /// toolkit, else of CACTVS, else its first. It is the dictionary's text,
    /// not one Kekule wrote.
    pub fn smiles(&self) -> Option<&str> {
        self.smiles.as_deref()
    }

    /// The InChIKey the entry lists.
    pub fn inchi_key(&self) -> Option<&str> {
        self.inchi_key.as_deref()
    }

    /// Reads the details of one dictionary entry from its CIF data block.
    ///
    /// # Errors
    ///
    /// An interpretation [`FormatError`] of kind
    /// [`Syntax`](kekule_core::diagnostics::DiagnosticKind::Syntax) for a malformed
    /// category, or
    /// [`Inconsistent`](kekule_core::diagnostics::DiagnosticKind::Inconsistent) for
    /// rows of another component.
    pub fn from_mmcif_block(block: &MmcifBlock) -> Result<Self, FormatError> {
        let scalar = |tag: &str| {
            block
                .item(tag)
                .and_then(|value| value.optional_text())
                .filter(|text| !text.is_empty())
        };
        let id = scalar("_chem_comp.id").unwrap_or(block.name());
        let mut synonyms = Vec::new();
        if let Some(table) = category(block, "_pdbx_chem_comp_synonyms", id)? {
            for row in 0..table.row_count() {
                check_component(id, table.value(row, "_pdbx_chem_comp_synonyms.comp_id"))?;
                let name = table
                    .value(row, "_pdbx_chem_comp_synonyms.name")
                    .and_then(|value| value.optional_text());
                if let Some(name) = name.filter(|name| !name.is_empty()) {
                    synonyms.push(name.to_owned());
                }
            }
        }
        if synonyms.is_empty() {
            synonyms.extend(scalar("_chem_comp.pdbx_synonyms").map(str::to_owned));
        }
        let mut smiles = None;
        let mut inchi_key = None;
        if let Some(table) = category(block, "_pdbx_chem_comp_descriptor", id)? {
            for row in 0..table.row_count() {
                check_component(id, table.value(row, "_pdbx_chem_comp_descriptor.comp_id"))?;
                let text = |tag| {
                    table
                        .value(row, tag)
                        .and_then(|value| value.optional_text())
                        .filter(|text| !text.is_empty())
                };
                let Some(descriptor) = text("_pdbx_chem_comp_descriptor.descriptor") else {
                    continue;
                };
                let program = text("_pdbx_chem_comp_descriptor.program").unwrap_or_default();
                let rank = match text("_pdbx_chem_comp_descriptor.type").unwrap_or_default() {
                    "SMILES_CANONICAL" if program.starts_with("OpenEye") => 0,
                    "SMILES_CANONICAL" if program == "CACTVS" => 1,
                    "SMILES_CANONICAL" | "SMILES" => 2,
                    "InChIKey" => {
                        inchi_key.get_or_insert_with(|| descriptor.to_owned());
                        continue;
                    }
                    _ => continue,
                };
                if smiles.as_ref().is_none_or(|&(best, _)| rank < best) {
                    smiles = Some((rank, descriptor.to_owned()));
                }
            }
        }
        Ok(Self {
            release_status: scalar("_chem_comp.pdbx_release_status").map(str::to_owned),
            replaced_by: scalar("_chem_comp.pdbx_replaced_by")
                .map(parent_ids)
                .unwrap_or_default(),
            modified: scalar("_chem_comp.pdbx_modified_date").map(str::to_owned),
            synonyms,
            smiles: smiles.map(|(_, text)| text),
            inchi_key,
        })
    }
}
