//! Exact, scope-aware hierarchy lookup without identifier fallback.

use super::{AtomIndex, ChainView, HierarchyIdKind, ResidueView, Topology};
use crate::diagnostics::EditError;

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
) -> Result<T, EditError> {
    let Some(first) = items.next() else {
        return Err(EditError::hierarchy_not_found(kind, &query()));
    };
    let remaining = items.count();
    if remaining > 0 {
        return Err(EditError::hierarchy_ambiguous(
            kind,
            &query(),
            remaining + 1,
        ));
    }
    Ok(first)
}

impl Topology {
    /// Finds one residue by the chain, number and insertion code its authors
    /// gave it, across matching chains.
    ///
    /// An mmCIF file numbers residues twice. *Label* identifiers are
    /// systematic: 1, 2, 3 and so on along the sequence. *Author* identifiers
    /// are those of the scientists who determined the structure, and what
    /// papers, viewers and PDB files use; they may start anywhere, have gaps,
    /// and carry an insertion code, as `52A` does. The catalytic histidine of
    /// trypsin, His57 in the literature, is therefore
    /// `topology.residue_by_author_id("A", "57", None)`, whatever its label
    /// number. An `insertion` of `None` requires a residue without a code; it is
    /// not a wildcard.
    ///
    /// Author chain IDs may be shared by several label chains, so uniqueness
    /// is checked on the complete (chain, sequence, insertion) address.
    ///
    /// ```
    /// use kekule::topology::{ResidueLabels, TopologyEditor};
    /// # use kekule::molecule::{Atom, Element};
    ///
    /// let mut editor = TopologyEditor::new();
    /// let chain = editor.add_chain("A", Some("A".into()))?;
    /// let labels = ResidueLabels::new("HIS")
    ///     .with_label_seq_id(40)
    ///     .with_author_seq_id("57");
    /// let residue = editor.add_residue(chain, labels)?;
    /// # let atom = editor.add_atom(Atom::new(Element::C))?;
    /// # editor.set_atom_residue(atom, Some(residue))?;
    /// let (topology, _) = editor.finish()?;
    ///
    /// let histidine = topology.residue_by_author_id("A", "57", None)?;
    /// assert_eq!(histidine.label_seq_id(), Some(40));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn residue_by_author_id(
        &self,
        chain: &str,
        sequence: &str,
        insertion: Option<&str>,
    ) -> Result<ResidueView<'_>, EditError> {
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
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NotFound`](crate::diagnostics::EditErrorKind::NotFound)
    /// when none matches and
    /// [`EditErrorKind::Ambiguous`](crate::diagnostics::EditErrorKind::Ambiguous)
    /// when several do.
    pub fn chain_by_label_id(&self, label: &str) -> Result<ChainView<'_>, EditError> {
        unique(
            self.chains().filter(|chain| chain.label_id() == label),
            HierarchyIdKind::Chain,
            || format!("label ID \"{label}\""),
        )
    }

    /// Finds exactly one chain by its author identifier, without label fallback.
    ///
    /// An mmCIF entry gives a protein and the ligands and waters beside it one
    /// author identifier and separate label identifiers, so several chains can
    /// match; [`Self::chain_by_label_id`] then finds one of them.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NotFound`](crate::diagnostics::EditErrorKind::NotFound)
    /// when none matches and
    /// [`EditErrorKind::Ambiguous`](crate::diagnostics::EditErrorKind::Ambiguous)
    /// when several do.
    pub fn chain_by_author_id(&self, author: &str) -> Result<ChainView<'_>, EditError> {
        let mut chains = self
            .chains()
            .filter(|chain| chain.author_id() == Some(author));
        let Some(first) = chains.next() else {
            return Err(EditError::hierarchy_not_found(
                HierarchyIdKind::Chain,
                &format!("author ID \"{author}\""),
            ));
        };
        match chains.count() {
            0 => Ok(first),
            others => Err(EditError::chain_author_ambiguous(author, others + 1)),
        }
    }
}

impl<'a> ChainView<'a> {
    /// Finds exactly one residue with this label sequence number in this chain.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NotFound`](crate::diagnostics::EditErrorKind::NotFound)
    /// when none matches and
    /// [`EditErrorKind::Ambiguous`](crate::diagnostics::EditErrorKind::Ambiguous)
    /// when several do.
    pub fn residue_by_label_id(self, sequence: i32) -> Result<ResidueView<'a>, EditError> {
        unique(
            self.residues()
                .filter(|residue| residue.label_seq_id() == Some(sequence)),
            HierarchyIdKind::Residue,
            || format!("label sequence number {sequence} in {}", self.index()),
        )
    }

    /// Finds exactly one residue of this chain by the number and insertion code
    /// its authors gave it; see [`Topology::residue_by_author_id`]. `None`
    /// requires no insertion code; it is not a wildcard.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NotFound`](crate::diagnostics::EditErrorKind::NotFound)
    /// when none matches and
    /// [`EditErrorKind::Ambiguous`](crate::diagnostics::EditErrorKind::Ambiguous)
    /// when several do.
    pub fn residue_by_author_id(
        self,
        sequence: &str,
        insertion: Option<&str>,
    ) -> Result<ResidueView<'a>, EditError> {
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
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NotFound`](crate::diagnostics::EditErrorKind::NotFound)
    /// when none matches and
    /// [`EditErrorKind::Ambiguous`](crate::diagnostics::EditErrorKind::Ambiguous)
    /// when several do.
    pub fn atom_by_label_name(self, name: &str) -> Result<AtomIndex, EditError> {
        let topology = self.topology();
        unique(
            self.atom_indices()
                .iter()
                .copied()
                .filter(|&atom| topology.label_atom_name(atom) == Some(name)),
            HierarchyIdKind::Atom,
            || format!("label atom name \"{name}\" in {}", self.index()),
        )
    }

    /// Finds exactly one atom by its author name in this residue, without
    /// label fallback.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::NotFound`](crate::diagnostics::EditErrorKind::NotFound)
    /// when none matches and
    /// [`EditErrorKind::Ambiguous`](crate::diagnostics::EditErrorKind::Ambiguous)
    /// when several do.
    pub fn atom_by_author_name(self, name: &str) -> Result<AtomIndex, EditError> {
        let topology = self.topology();
        unique(
            self.atom_indices()
                .iter()
                .copied()
                .filter(|&atom| topology.author_atom_name(atom) == Some(name)),
            HierarchyIdKind::Atom,
            || format!("author atom name \"{name}\" in {}", self.index()),
        )
    }
}
