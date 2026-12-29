//! Exact, scope-aware hierarchy lookup without identifier fallback.

use super::{AtomIndex, ChainView, HierarchyError, HierarchyIdKind, ResidueView, Topology};

/// ` insertion code "B"` for a residue address with an insertion code.
fn insertion_phrase(insertion: Option<&str>) -> String {
    insertion
        .map(|code| format!(" insertion code \"{code}\""))
        .unwrap_or_default()
}

fn unique<T>(
    mut items: impl Iterator<Item = T>,
    kind: HierarchyIdKind,
    query: impl FnOnce() -> String,
) -> Result<T, HierarchyError> {
    let Some(first) = items.next() else {
        return Err(HierarchyError::NotFound {
            kind,
            query: query(),
        });
    };
    let remaining = items.count();
    if remaining > 0 {
        return Err(HierarchyError::Ambiguous {
            kind,
            query: query(),
            matches: remaining + 1,
        });
    }
    Ok(first)
}

impl Topology {
    /// Finds one residue by its full author address across matching chains.
    /// Author chain IDs may be shared by several label chains, so uniqueness
    /// is checked on the complete (chain, sequence, insertion) address.
    pub fn residue_by_author(
        &self,
        chain: &str,
        sequence: &str,
        insertion: Option<&str>,
    ) -> Result<ResidueView<'_>, HierarchyError> {
        unique(
            self.residues().filter(|residue| {
                residue.chain().author_id() == Some(chain)
                    && residue.author_seq_id() == Some(sequence)
                    && residue.insertion_code() == insertion
            }),
            HierarchyIdKind::Residue,
            || {
                format!(
                    "author chain \"{chain}\" residue \"{sequence}\"{}",
                    insertion_phrase(insertion)
                )
            },
        )
    }

    /// Finds exactly one chain by its label identifier.
    pub fn chain_by_label(&self, label: &str) -> Result<ChainView<'_>, HierarchyError> {
        unique(
            self.chains().filter(|chain| chain.label_id() == label),
            HierarchyIdKind::Chain,
            || format!("label ID \"{label}\""),
        )
    }

    /// Finds exactly one chain by its author identifier, without label fallback.
    pub fn chain_by_author(&self, author: &str) -> Result<ChainView<'_>, HierarchyError> {
        unique(
            self.chains()
                .filter(|chain| chain.author_id() == Some(author)),
            HierarchyIdKind::Chain,
            || format!("author ID \"{author}\""),
        )
    }
}

impl<'a> ChainView<'a> {
    /// Finds exactly one residue with this label sequence number in this chain.
    pub fn residue_by_label(self, sequence: i32) -> Result<ResidueView<'a>, HierarchyError> {
        unique(
            self.residues()
                .filter(|residue| residue.label_seq_id() == Some(sequence)),
            HierarchyIdKind::Residue,
            || format!("label sequence number {sequence} in {}", self.index()),
        )
    }

    /// Finds exactly one residue by author sequence identifier and insertion
    /// code in this chain. `None` requires no insertion code; it is not a wildcard.
    pub fn residue_by_author(
        self,
        sequence: &str,
        insertion: Option<&str>,
    ) -> Result<ResidueView<'a>, HierarchyError> {
        unique(
            self.residues().filter(|residue| {
                residue.author_seq_id() == Some(sequence) && residue.insertion_code() == insertion
            }),
            HierarchyIdKind::Residue,
            || {
                format!(
                    "author residue \"{sequence}\"{} in {}",
                    insertion_phrase(insertion),
                    self.index()
                )
            },
        )
    }
}

impl ResidueView<'_> {
    /// Finds exactly one atom by its label name in this residue.
    pub fn atom_by_label_name(self, name: &str) -> Result<AtomIndex, HierarchyError> {
        let topology = self.topology();
        unique(
            self.atoms()
                .iter()
                .copied()
                .filter(|&atom| topology.label_atom_name(atom) == Some(name)),
            HierarchyIdKind::Atom,
            || format!("label atom name \"{name}\" in {}", self.index()),
        )
    }

    /// Finds exactly one atom by its author name in this residue, without
    /// label fallback.
    pub fn atom_by_author_name(self, name: &str) -> Result<AtomIndex, HierarchyError> {
        let topology = self.topology();
        unique(
            self.atoms()
                .iter()
                .copied()
                .filter(|&atom| topology.author_atom_name(atom) == Some(name)),
            HierarchyIdKind::Atom,
            || format!("author atom name \"{name}\" in {}", self.index()),
        )
    }
}
