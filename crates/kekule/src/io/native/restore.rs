//! The restore path: a topology rebuilt from decoded parts through a fresh
//! [`TopologyEditor`], so a stored topology passes the checks every reader's
//! topology passes, and keeps every index it stores.
//!
//! The decoder checks codes, value ranges, and counts as it reads. The
//! editor checks the chemistry and the hierarchy, and this module checks
//! that publication kept each stored atom, bond, residue, chain, and stereo
//! element at its stored index; [`Violation`] names what fails.

use std::fmt;

use crate::diagnostics::{Capitalized, DiagnosticKind};
use crate::fixed_u32_id::FixedId;
use crate::molecule::{Atom, Bond, StereoElement, StereoElementKind, StereoGroup};
use crate::topology::{
    AtomIndex, BondIndex, ChainIndex, EditMap, ResidueIndex, ResidueLabels, Topology,
    TopologyEditError, TopologyEditor, TopologyProperties,
};

/// Why stored parts do not restore a topology.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Violation {
    /// The editor rejected a stored atom, bond, stereo assertion, or
    /// hierarchy entry.
    Edit(TopologyEditError),
    /// A stored residue holds no atoms, so publication removes it.
    EmptyResidue(ResidueIndex),
    /// A stored chain holds no residues, so publication removes it.
    EmptyChain(ChainIndex),
    /// The stored residues are not numbered in chain order, so publication
    /// renumbers this one.
    ResidueOrder(ResidueIndex),
    /// Publication moved a stored atom, bond, or chain.
    Moved(Moved),
    /// Publication kept fewer stereo elements than are stored.
    StereoLost { stored: usize, kept: usize },
}

/// An atom, bond, or chain whose index publication changed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Moved {
    Atom(AtomIndex),
    Bond(BondIndex),
    Chain(ChainIndex),
}

impl Violation {
    /// The diagnostic kind a read that fails this check reports.
    pub(crate) fn kind(&self) -> DiagnosticKind {
        match self {
            Self::Edit(error) => edit_kind(error),
            Self::EmptyResidue(_)
            | Self::EmptyChain(_)
            | Self::ResidueOrder(_)
            | Self::Moved(_)
            | Self::StereoLost { .. } => DiagnosticKind::Inconsistent,
        }
    }
}

/// The diagnostic kind of an editor rejection of stored parts.
fn edit_kind(error: &TopologyEditError) -> DiagnosticKind {
    match error {
        TopologyEditError::InvalidAtom(_)
        | TopologyEditError::InvalidBond(_)
        | TopologyEditError::InvalidChain(_)
        | TopologyEditError::InvalidResidue(_)
        | TopologyEditError::InvalidStereoElement(_)
        | TopologyEditError::InvalidStereoGroup(_) => DiagnosticKind::InvalidReference,
        TopologyEditError::InvalidStereo(_)
        | TopologyEditError::SelfBond(_)
        | TopologyEditError::DuplicateBond { .. }
        | TopologyEditError::HydrogenCountOverflow { .. }
        | TopologyEditError::HydrogenDeficit { .. }
        | TopologyEditError::UnnormalizedOxohalogen { .. } => DiagnosticKind::Chemistry,
        TopologyEditError::CapacityExceeded(_) => DiagnosticKind::Limit,
        TopologyEditError::TopologyMismatch(_)
        | TopologyEditError::Property(_)
        | TopologyEditError::AppendProperty { .. } => DiagnosticKind::Inconsistent,
    }
}

impl fmt::Display for Violation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Edit(error) => error.fmt(f),
            Self::EmptyResidue(residue) => write!(f, "{} holds no atoms.", Capitalized(residue)),
            Self::EmptyChain(chain) => write!(f, "{} holds no residues.", Capitalized(chain)),
            Self::ResidueOrder(residue) => write!(
                f,
                "{} is out of chain order. Residues are numbered chain by chain.",
                Capitalized(residue)
            ),
            Self::Moved(Moved::Atom(atom)) => {
                write!(f, "{} does not keep its index.", Capitalized(atom))
            }
            Self::Moved(Moved::Bond(bond)) => {
                write!(f, "{} does not keep its index.", Capitalized(bond))
            }
            Self::Moved(Moved::Chain(chain)) => {
                write!(f, "{} does not keep its index.", Capitalized(chain))
            }
            Self::StereoLost { stored, kept } => write!(
                f,
                "The topology keeps {kept} of its {stored} stored stereo elements."
            ),
        }
    }
}

impl std::error::Error for Violation {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Edit(error) => error.source(),
            _ => None,
        }
    }
}

impl From<TopologyEditError> for Violation {
    fn from(error: TopologyEditError) -> Self {
        Self::Edit(error)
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
pub(crate) fn topology(parts: TopologyParts<'_>) -> Result<Topology, Violation> {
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
    let stored_stereo = stereo.len();
    let mut editor = TopologyEditor::new();
    editor.check_room(atoms.len(), bonds.len())?;
    for atom in atoms {
        editor.add_atom(atom)?;
    }
    for bond in bonds {
        editor.add_bond(bond.a(), bond.b(), bond.order)?;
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
    let (topology, map) = crate::io::finish_draft(editor)?;
    kept_indices(&map)?;
    let kept = topology.stereo_elements().len();
    if kept != stored_stereo {
        return Err(Violation::StereoLost {
            stored: stored_stereo,
            kept,
        });
    }
    Ok(topology)
}

/// Checks that publication kept every stored atom, bond, residue, and chain
/// at its stored index.
fn kept_indices(map: &EditMap) -> Result<(), Violation> {
    fn first_moved<T: FixedId>(entries: &[Option<T>]) -> Option<(usize, Option<T>)> {
        entries
            .iter()
            .enumerate()
            .find(|(old, new)| new.is_none_or(|new| new.index() != *old))
            .map(|(old, new)| (old, *new))
    }
    if let Some((atom, _)) = first_moved(map.atoms()) {
        return Err(Violation::Moved(Moved::Atom(AtomIndex::from_index(atom))));
    }
    if let Some((bond, _)) = first_moved(map.bonds()) {
        return Err(Violation::Moved(Moved::Bond(BondIndex::from_index(bond))));
    }
    // A residue without atoms is removed first, and its chain may be left
    // without residues.
    if let Some(residue) = map.residues().iter().position(Option::is_none) {
        return Err(Violation::EmptyResidue(ResidueIndex::from_index(residue)));
    }
    if let Some((chain, new)) = first_moved(map.chains()) {
        return Err(match new {
            None => Violation::EmptyChain(ChainIndex::from_index(chain)),
            Some(_) => Violation::Moved(Moved::Chain(ChainIndex::from_index(chain))),
        });
    }
    if let Some((residue, _)) = first_moved(map.residues()) {
        return Err(Violation::ResidueOrder(ResidueIndex::from_index(residue)));
    }
    Ok(())
}
