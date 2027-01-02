//! The residue and chain hierarchy of a topology, and the atom-name column.
use crate::diagnostics::{EditError, EditErrorKind};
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

/// The labels of one residue, as
/// [`TopologyEditor::add_residue`](super::TopologyEditor::add_residue) takes
/// them: a name, and the sequence position and component identifiers a source
/// states. A bare name converts into labels without the rest.
///
/// ```
/// use kekule::topology::ResidueLabels;
///
/// let labels = ResidueLabels::new("ALA")
///     .with_label_seq_id(12)
///     .with_author_seq_id("52")
///     .with_insertion_code("A");
/// assert_eq!(labels.label_comp_id.as_deref(), Some("ALA"));
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResidueLabels {
    /// The residue name.
    pub name: Arc<str>,
    /// The label component identifier (mmCIF `label_comp_id`).
    pub label_comp_id: Option<Arc<str>>,
    /// The author component identifier (mmCIF `auth_comp_id`).
    pub author_comp_id: Option<Arc<str>>,
    /// The position in the sequence (mmCIF `label_seq_id`).
    pub label_seq_id: Option<i32>,
    /// The author's residue number (mmCIF `auth_seq_id`).
    pub author_seq_id: Option<Arc<str>>,
    /// The insertion code (mmCIF `pdbx_PDB_ins_code`).
    pub insertion_code: Option<Arc<str>>,
}

impl From<&str> for ResidueLabels {
    fn from(name: &str) -> Self {
        Self::new(name)
    }
}

impl From<String> for ResidueLabels {
    fn from(name: String) -> Self {
        Self::new(name)
    }
}

impl ResidueLabels {
    /// The labels of a residue named `name`, which is also its label
    /// component identifier. It has no sequence position, author number or
    /// insertion code.
    pub fn new(name: impl Into<Arc<str>>) -> Self {
        let name = name.into();
        Self {
            label_comp_id: Some(Arc::clone(&name)),
            name,
            author_comp_id: None,
            label_seq_id: None,
            author_seq_id: None,
            insertion_code: None,
        }
    }

    /// These labels at position `label_seq_id` of the sequence.
    #[must_use]
    pub fn with_label_seq_id(mut self, label_seq_id: i32) -> Self {
        self.label_seq_id = Some(label_seq_id);
        self
    }

    /// These labels with the author's residue number, such as `"52"`.
    #[must_use]
    pub fn with_author_seq_id(mut self, author_seq_id: impl Into<Arc<str>>) -> Self {
        self.author_seq_id = Some(author_seq_id.into());
        self
    }

    /// These labels with an insertion code, such as `"A"`.
    #[must_use]
    pub fn with_insertion_code(mut self, insertion_code: impl Into<Arc<str>>) -> Self {
        self.insertion_code = Some(insertion_code.into());
        self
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
    #[doc(hidden)]
    pub fn renamed(&self, name: String) -> Self {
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
    #[doc(hidden)]
    pub fn component(&self) -> &str {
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

impl AtomNames {}

/// The hierarchy of a published topology.
///
/// Chains hold residues and residues hold atoms. Residues are numbered in chain
/// order, so chain `c` holds residues `chain_starts[c]..chain_starts[c + 1]`.
/// Every atom has a row in `atom_residues` and `atom_names`; the atoms of each
/// residue, in atom order, are derived from them.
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
    /// The atoms the hierarchy names or places.
    pub(crate) fn atom_count(&self) -> usize {
        self.atom_residues.len()
    }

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
}

/// The kinds of hierarchy node a lookup finds.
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

impl EditError {
    /// A hierarchy lookup of a `kind` node by the name or label `query` found
    /// no match.
    pub(crate) fn hierarchy_not_found(kind: HierarchyIdKind, query: &str) -> Self {
        Self::new(
            EditErrorKind::NotFound(kind),
            format!("No {kind} matches {query}."),
        )
    }

    /// A hierarchy lookup of a `kind` node by the name or label `query` found
    /// `matches` matches.
    pub(crate) fn hierarchy_ambiguous(kind: HierarchyIdKind, query: &str, matches: usize) -> Self {
        Self::new(
            EditErrorKind::Ambiguous { kind, matches },
            format!("{matches} {kind}s match {query}."),
        )
    }

    /// A lookup of a chain by the author identifier `author` found `matches`
    /// chains, as mmCIF gives the protein, ligands, and waters its authors
    /// name alike.
    pub(crate) fn chain_author_ambiguous(author: &str, matches: usize) -> Self {
        Self::new(
            EditErrorKind::Ambiguous {
                kind: HierarchyIdKind::Chain,
                matches,
            },
            format!(
                "{matches} chains match author ID \"{author}\", as a protein and the ligands \
                 and waters beside it can share one. Find the chain by its label ID instead."
            ),
        )
    }
}
