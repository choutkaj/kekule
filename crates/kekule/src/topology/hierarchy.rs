//! The residue and chain hierarchy of a topology, and the atom-name column.
use std::fmt;
use std::sync::Arc;

use super::{AtomIndex, ChainIndex, ResidueIndex};
use crate::fixed_u32_id::FixedId;

/// The labels of one chain.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ChainLabels {
    pub(crate) label_id: Arc<str>,
    pub(crate) author_id: Option<Arc<str>>,
}

/// The source labels of one residue.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ResidueLabels {
    pub(crate) name: Arc<str>,
    pub(crate) label_comp_id: Option<Arc<str>>,
    pub(crate) author_comp_id: Option<Arc<str>>,
    pub(crate) label_seq_id: Option<i32>,
    pub(crate) author_seq_id: Option<Arc<str>>,
    pub(crate) insertion_code: Option<Arc<str>>,
}

impl ResidueLabels {
    /// The labels of a new residue, whose name is also its label component
    /// identifier until [`Self::with_component_ids`] replaces it.
    pub(crate) fn new(
        name: String,
        label_seq_id: Option<i32>,
        author_seq_id: Option<String>,
        insertion_code: Option<String>,
    ) -> Self {
        let name = Arc::<str>::from(name);
        Self {
            label_comp_id: Some(Arc::clone(&name)),
            name,
            author_comp_id: None,
            label_seq_id,
            author_seq_id: author_seq_id.map(Arc::from),
            insertion_code: insertion_code.map(Arc::from),
        }
    }

    /// These labels with other label and author component identifiers.
    pub(crate) fn with_component_ids(
        &self,
        label_comp_id: Option<String>,
        author_comp_id: Option<String>,
    ) -> Self {
        Self {
            label_comp_id: label_comp_id.map(Arc::from),
            author_comp_id: author_comp_id.map(Arc::from),
            ..self.clone()
        }
    }

    /// These labels with another name, which is also the label and author
    /// component identifier where they state one.
    pub(crate) fn renamed(&self, name: String) -> Self {
        let name = Arc::<str>::from(name);
        Self {
            label_comp_id: self.label_comp_id.as_ref().map(|_| Arc::clone(&name)),
            author_comp_id: self.author_comp_id.as_ref().map(|_| Arc::clone(&name)),
            name,
            ..self.clone()
        }
    }

    /// The component identifier classification reads: the label one, else
    /// the author one, else the name.
    pub(crate) fn component(&self) -> &str {
        self.label_comp_id
            .as_deref()
            .or(self.author_comp_id.as_deref())
            .unwrap_or(&self.name)
    }
}

/// One residue of a hierarchy.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ResidueRecord {
    pub(crate) chain: ChainIndex,
    pub(crate) labels: ResidueLabels,
}

/// The two names of one atom: the label name (mmCIF `label_atom_id`) and the
/// author name (`auth_atom_id`), each in its own namespace.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct AtomNames {
    pub(crate) label: Option<Arc<str>>,
    pub(crate) author: Option<Arc<str>>,
}

impl AtomNames {
    fn is_empty(&self) -> bool {
        self.label.is_none() && self.author.is_none()
    }
}

/// The hierarchy of a published topology.
///
/// Chains hold residues and residues hold atoms. Residues are numbered in
/// chain order, so chain `c` holds residues `chain_starts[c]..chain_starts[c
/// + 1]`. Every atom has a row in `atom_residues` and `atom_names`; the atoms
/// of each residue, in atom order, are derived from them.
#[derive(Debug, Clone, Default)]
pub(crate) struct Hierarchy {
    chains: Vec<ChainLabels>,
    chain_starts: Vec<u32>,
    residues: Vec<ResidueRecord>,
    atom_residues: Vec<Option<ResidueIndex>>,
    atom_names: Vec<AtomNames>,
    residue_atom_starts: Vec<u32>,
    residue_atoms: Vec<AtomIndex>,
}

impl PartialEq for Hierarchy {
    fn eq(&self, other: &Self) -> bool {
        // The residue atom lists derive from the atom columns.
        self.chains == other.chains
            && self.residues == other.residues
            && self.atom_residues == other.atom_residues
            && self.atom_names == other.atom_names
    }
}

impl Hierarchy {
    /// A hierarchy of `atoms` atoms in no residue and without names.
    pub(crate) fn empty(atoms: usize) -> Self {
        Self::new(
            Vec::new(),
            Vec::new(),
            vec![None; atoms],
            vec![AtomNames::default(); atoms],
        )
    }

    /// A hierarchy from checked columns: residues grouped by chain in chain
    /// order, and one residue and name per atom.
    pub(crate) fn new(
        chains: Vec<ChainLabels>,
        residues: Vec<ResidueRecord>,
        atom_residues: Vec<Option<ResidueIndex>>,
        atom_names: Vec<AtomNames>,
    ) -> Self {
        debug_assert_eq!(atom_residues.len(), atom_names.len());
        debug_assert!(residues
            .windows(2)
            .all(|pair| pair[0].chain <= pair[1].chain));
        let mut chain_starts = vec![0u32; chains.len() + 1];
        for residue in &residues {
            chain_starts[residue.chain.index() + 1] += 1;
        }
        for chain in 0..chains.len() {
            chain_starts[chain + 1] += chain_starts[chain];
        }
        let mut residue_atom_starts = vec![0u32; residues.len() + 1];
        for residue in atom_residues.iter().flatten() {
            residue_atom_starts[residue.index() + 1] += 1;
        }
        for residue in 0..residues.len() {
            residue_atom_starts[residue + 1] += residue_atom_starts[residue];
        }
        let mut next = residue_atom_starts.clone();
        let mut residue_atoms =
            vec![AtomIndex::new(0); residue_atom_starts[residues.len()] as usize];
        for (atom, residue) in atom_residues.iter().enumerate() {
            if let Some(residue) = residue {
                let slot = &mut next[residue.index()];
                residue_atoms[*slot as usize] = AtomIndex::from_index(atom);
                *slot += 1;
            }
        }
        Self {
            chains,
            chain_starts,
            residues,
            atom_residues,
            atom_names,
            residue_atom_starts,
            residue_atoms,
        }
    }

    /// The columns, for an editor draft.
    pub(crate) fn into_columns(
        self,
    ) -> (
        Vec<ChainLabels>,
        Vec<ResidueRecord>,
        Vec<Option<ResidueIndex>>,
        Vec<AtomNames>,
    ) {
        (
            self.chains,
            self.residues,
            self.atom_residues,
            self.atom_names,
        )
    }

    pub(crate) fn chain_count(&self) -> usize {
        self.chains.len()
    }

    pub(crate) fn residue_count(&self) -> usize {
        self.residues.len()
    }

    pub(crate) fn chain(&self, chain: ChainIndex) -> Option<&ChainLabels> {
        self.chains.get(chain.index())
    }

    pub(crate) fn residue(&self, residue: ResidueIndex) -> Option<&ResidueRecord> {
        self.residues.get(residue.index())
    }

    /// The residues of a chain the caller checked, as a range of indices.
    pub(crate) fn chain_residues(&self, chain: ChainIndex) -> std::ops::Range<usize> {
        self.chain_starts[chain.index()] as usize..self.chain_starts[chain.index() + 1] as usize
    }

    /// The atoms of a residue the caller checked, in atom order.
    pub(crate) fn residue_atoms(&self, residue: ResidueIndex) -> &[AtomIndex] {
        let start = self.residue_atom_starts[residue.index()] as usize;
        let end = self.residue_atom_starts[residue.index() + 1] as usize;
        &self.residue_atoms[start..end]
    }

    pub(crate) fn atom_residue(&self, atom: AtomIndex) -> Option<ResidueIndex> {
        self.atom_residues.get(atom.index()).copied().flatten()
    }

    pub(crate) fn label_atom_name(&self, atom: AtomIndex) -> Option<&str> {
        self.atom_names.get(atom.index())?.label.as_deref()
    }

    pub(crate) fn author_atom_name(&self, atom: AtomIndex) -> Option<&str> {
        self.atom_names.get(atom.index())?.author.as_deref()
    }

    pub(crate) fn atom_names(&self, atom: AtomIndex) -> Option<&AtomNames> {
        self.atom_names.get(atom.index())
    }

    /// Whether no chain exists and no atom is named.
    pub(crate) fn is_empty(&self) -> bool {
        self.chains.is_empty() && self.atom_names.iter().all(AtomNames::is_empty)
    }

    /// The hierarchy keeping every chain and residue, with the residue and
    /// name rows of the atoms `rows`, in that order.
    pub(crate) fn with_atom_rows(&self, rows: &[AtomIndex]) -> Self {
        Self::new(
            self.chains.clone(),
            self.residues.clone(),
            rows.iter().map(|&atom| self.atom_residue(atom)).collect(),
            rows.iter()
                .map(|&atom| self.atom_names[atom.index()].clone())
                .collect(),
        )
    }
}

/// The kinds of hierarchy node a lookup finds.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HierarchyIdKind {
    /// Chains.
    Chain,
    /// Residues.
    Residue,
    /// Atoms.
    Atom,
}

impl fmt::Display for HierarchyIdKind {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Chain => "chain",
            Self::Residue => "residue",
            Self::Atom => "atom",
        })
    }
}

/// Why a hierarchy lookup by name or label failed.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HierarchyError {
    /// The lookup found no match.
    NotFound {
        /// The kind of node looked up.
        kind: HierarchyIdKind,
        /// The name or label looked up.
        query: String,
    },
    /// The lookup found more than one match.
    Ambiguous {
        /// The kind of node looked up.
        kind: HierarchyIdKind,
        /// The name or label looked up.
        query: String,
        /// The number of matches.
        matches: usize,
    },
}

impl fmt::Display for HierarchyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFound { kind, query } => write!(f, "No {kind} matches {query}."),
            Self::Ambiguous {
                kind,
                query,
                matches,
            } => write!(f, "{matches} {kind}s match {query}."),
        }
    }
}

impl std::error::Error for HierarchyError {}
