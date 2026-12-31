//! The restore path: a topology rebuilt from decoded parts through a fresh
//! [`TopologyEditor`], so a stored topology passes the checks every reader's
//! topology passes, and keeps every index it stores.
//!
//! The decoder checks codes, value ranges, and counts as it reads. The
//! editor checks the chemistry and the hierarchy, and this module checks
//! that publication kept each stored atom, bond, residue, chain, and stereo
//! element at its stored index, and names what fails.

use kekule_core::diagnostics::{DiagnosticKind, EditError, EditErrorKind, Format, FormatError};
use kekule_core::fixed_u32_id::FixedId;
use kekule_core::topology::{
    AtomIndex, ChainIndex, EditMap, ResidueIndex, ResidueLabels, Topology, TopologyEditor,
    TopologyProperties,
};
use kekule_core::{
    molecule::{Atom, Bond},
    stereo::{StereoElement, StereoElementKind, StereoGroup},
};

/// The editor rejected a stored atom, bond, stereo assertion, or hierarchy
/// entry; `error` is the cause.
fn rejected(error: EditError) -> FormatError {
    FormatError::interpret(
        Format::Native,
        edit_kind(&error),
        "The stored topology is not valid.",
    )
    .with_source(error)
}

/// Publication does not keep the stored parts as `fact` says.
fn not_kept(fact: String) -> FormatError {
    FormatError::interpret(
        Format::Native,
        DiagnosticKind::Inconsistent,
        format!("The stored topology is not valid. {fact}"),
    )
}

/// A stored residue holds no atoms, so publication removes it.
pub(crate) fn empty_residue(residue: ResidueIndex) -> FormatError {
    not_kept(format!("Residue {} holds no atoms.", residue.index()))
}

/// A stored chain holds no residues, so publication removes it.
pub(crate) fn empty_chain(chain: ChainIndex) -> FormatError {
    not_kept(format!("Chain {} holds no residues.", chain.index()))
}

/// The stored residues are not numbered in chain order, so publication
/// renumbers this one.
pub(crate) fn residue_order(residue: ResidueIndex) -> FormatError {
    not_kept(format!(
        "Residue {} is out of chain order. Residues are numbered chain by chain.",
        residue.index()
    ))
}

/// Publication moved stored item `index`, an `Atom`, `Bond`, or `Chain`.
pub(crate) fn moved(item: &str, index: usize) -> FormatError {
    not_kept(format!("{item} {index} does not keep its index."))
}

/// Publication kept `kept` of the `stored` stereo elements.
pub(crate) fn stereo_lost(stored: usize, kept: usize) -> FormatError {
    not_kept(format!(
        "The topology keeps {kept} of its {stored} stored stereo elements."
    ))
}

/// The diagnostic kind of an editor rejection of stored parts.
fn edit_kind(error: &EditError) -> DiagnosticKind {
    match error.kind() {
        EditErrorKind::MissingAtom(_)
        | EditErrorKind::MissingBond(_)
        | EditErrorKind::MissingChain(_)
        | EditErrorKind::MissingResidue(_)
        | EditErrorKind::MissingStereoElement(_)
        | EditErrorKind::MissingStereoGroup(_) => DiagnosticKind::InvalidReference,
        EditErrorKind::InvalidStereo(_)
        | EditErrorKind::SelfBond(_)
        | EditErrorKind::DuplicateBond { .. }
        | EditErrorKind::HydrogenCountOverflow { .. }
        | EditErrorKind::HydrogenDeficit { .. }
        | EditErrorKind::UnnormalizedOxohalogen { .. } => DiagnosticKind::Chemistry,
        EditErrorKind::Capacity(_) => DiagnosticKind::Limit,
        _ => DiagnosticKind::Inconsistent,
    }
}

/// One stored chain.
#[derive(Debug, Clone)]
pub(crate) struct ChainParts {
    pub(crate) label_id: String,
    pub(crate) author_id: Option<String>,
}

/// One stored residue: its chain and labels.
#[derive(Debug, Clone)]
pub(crate) struct ResidueParts {
    pub(crate) chain: ChainIndex,
    pub(crate) labels: ResidueLabels,
}

/// The decoded parts of one topology, every column in index order.
#[derive(Debug, Clone)]
pub(crate) struct TopologyParts<'a> {
    pub(crate) atoms: Vec<Atom>,
    pub(crate) bonds: Vec<Bond>,
    pub(crate) stereo: Vec<StereoElementKind>,
    pub(crate) groups: Vec<StereoGroup>,
    pub(crate) chains: Vec<ChainParts>,
    pub(crate) residues: Vec<ResidueParts>,
    /// Each atom's residue.
    pub(crate) atom_residues: Vec<Option<ResidueIndex>>,
    /// Each atom's label name.
    pub(crate) label_names: Vec<Option<&'a str>>,
    /// Each atom's author name.
    pub(crate) author_names: Vec<Option<&'a str>>,
    /// Owner values and one row per atom, bond, chain, and residue.
    pub(crate) properties: TopologyProperties,
}

/// Rebuilds a topology from stored parts, at the stored indices, with a new
/// layout and no perception.
///
/// The error is a native interpretation error without a location: the
/// decoder places it.
pub(crate) fn topology(parts: TopologyParts<'_>) -> Result<Topology, FormatError> {
    let stored_stereo = parts.stereo.len();
    let (topology, map) = publish(parts).map_err(rejected)?;
    kept_indices(&map)?;
    let kept = topology.stereo_elements().len();
    if kept != stored_stereo {
        return Err(stereo_lost(stored_stereo, kept));
    }
    Ok(topology)
}

/// Adds the stored parts to a fresh editor and publishes it.
fn publish(parts: TopologyParts<'_>) -> Result<(Topology, EditMap), EditError> {
    let TopologyParts {
        atoms,
        bonds,
        stereo,
        groups,
        chains,
        residues,
        atom_residues,
        label_names,
        author_names,
        properties,
    } = parts;
    let mut editor = TopologyEditor::new();
    editor.check_room(atoms.len(), bonds.len())?;
    for atom in atoms {
        editor.add_atom(atom)?;
    }
    for bond in bonds {
        editor.add_bond(bond.a(), bond.b(), bond.order())?;
    }
    for kind in stereo {
        editor.add_stereo_element(StereoElement::new(kind))?;
    }
    for group in groups {
        editor.add_stereo_group(group)?;
    }
    for chain in chains {
        editor.add_chain(chain.label_id, chain.author_id)?;
    }
    for residue in residues {
        editor.insert_residue(residue.chain, None, residue.labels)?;
    }
    for (index, residue) in atom_residues.into_iter().enumerate() {
        if residue.is_some() {
            editor.set_atom_residue(AtomIndex::from_index(index), residue)?;
        }
    }
    for (index, name) in label_names.into_iter().enumerate() {
        if name.is_some() {
            editor.set_label_atom_name(AtomIndex::from_index(index), name)?;
        }
    }
    for (index, name) in author_names.into_iter().enumerate() {
        if name.is_some() {
            editor.set_author_atom_name(AtomIndex::from_index(index), name)?;
        }
    }
    *editor.properties_storage_mut() = properties;
    kekule_chem::normalization::finish_draft(editor)
}

/// Checks that publication kept every stored atom, bond, residue, and chain
/// at its stored index.
fn kept_indices(map: &EditMap) -> Result<(), FormatError> {
    fn first_moved<T: FixedId>(entries: &[Option<T>]) -> Option<(usize, Option<T>)> {
        entries
            .iter()
            .enumerate()
            .find(|(old, new)| new.is_none_or(|new| new.index() != *old))
            .map(|(old, new)| (old, *new))
    }
    if let Some((atom, _)) = first_moved(map.atoms()) {
        return Err(moved("Atom", atom));
    }
    if let Some((bond, _)) = first_moved(map.bonds()) {
        return Err(moved("Bond", bond));
    }
    // A residue without atoms is removed first, and its chain may be left
    // without residues.
    if let Some(residue) = map.residues().iter().position(Option::is_none) {
        return Err(empty_residue(ResidueIndex::from_index(residue)));
    }
    if let Some((chain, new)) = first_moved(map.chains()) {
        return Err(match new {
            None => empty_chain(ChainIndex::from_index(chain)),
            Some(_) => moved("Chain", chain),
        });
    }
    if let Some((residue, _)) = first_moved(map.residues()) {
        return Err(residue_order(ResidueIndex::from_index(residue)));
    }
    Ok(())
}
