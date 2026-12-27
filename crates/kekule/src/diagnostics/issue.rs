//! The one shape of a non-fatal report entry.
use std::fmt;

use super::SourceLocation;
use crate::topology::{ResidueId, TopologyAtomIndex};

/// How much an [`Issue`] changes the meaning of what a reader returns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Severity {
    /// The reader made a decision the source leaves open, the usual one for
    /// such sources, such as a protonation for a residue without hydrogens.
    Note,
    /// What the reader returns may not be what the source means: content
    /// was left out, or guessed, such as bonds read from distances.
    Warning,
}

named_enum! {
    /// The severity's name: `note` or `warning`.
    Severity, "severity", {
        Note => "note",
        Warning => "warning",
    }
}

/// One non-fatal entry of an interpretation report: something the reader
/// left out, guessed, or decided, which changes the meaning of what it
/// returns.
///
/// Every format reports with this one shape. Its
/// [`message`](Self::message), which `Display` writes, says what happened in
/// one or two sentences, and the issue names what it concerns: the
/// [`residues`](Self::residues) and [`atoms`](Self::atoms) of the returned
/// structure or topology, where they are in it, and the
/// [`location`](Self::location) in the source.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Issue {
    severity: Severity,
    message: String,
    location: Option<SourceLocation>,
    residues: Vec<ResidueId>,
    atoms: Vec<TopologyAtomIndex>,
}

impl Issue {
    pub(crate) fn new(severity: Severity, message: impl Into<String>) -> Self {
        Self {
            severity,
            message: message.into(),
            location: None,
            residues: Vec::new(),
            atoms: Vec::new(),
        }
    }

    pub(crate) fn note(message: impl Into<String>) -> Self {
        Self::new(Severity::Note, message)
    }

    #[must_use]
    pub(crate) fn at(mut self, location: impl Into<Option<SourceLocation>>) -> Self {
        self.location = location.into();
        self
    }

    #[must_use]
    pub(crate) fn at_line(self, line: impl Into<Option<usize>>) -> Self {
        let location = line.into().map(SourceLocation::at_line);
        self.at(location)
    }

    #[must_use]
    pub(crate) fn with_residues(mut self, residues: impl IntoIterator<Item = ResidueId>) -> Self {
        self.residues.extend(residues);
        self.residues.sort_unstable();
        self.residues.dedup();
        self
    }

    #[must_use]
    pub(crate) fn with_atoms(mut self, atoms: impl IntoIterator<Item = TopologyAtomIndex>) -> Self {
        self.atoms.extend(atoms);
        self.atoms.sort_unstable();
        self.atoms.dedup();
        self
    }

    /// Moves every atom by `offset` dense positions, for an issue found in
    /// one component of a topology that holds several.
    #[must_use]
    pub(crate) fn offset_atoms(mut self, offset: u32) -> Self {
        for atom in &mut self.atoms {
            *atom = TopologyAtomIndex::new(atom.raw() + offset);
        }
        self
    }

    /// How much the issue changes the meaning of what the reader returns.
    pub const fn severity(&self) -> Severity {
        self.severity
    }

    /// What happened, in one or two sentences that name the source's
    /// records, lines, residues and atoms as the source does.
    pub fn message(&self) -> &str {
        &self.message
    }

    /// The source line the issue concerns, or the first of several; `None`
    /// when it concerns no one place, or the format has no lines.
    pub const fn location(&self) -> Option<SourceLocation> {
        self.location
    }

    /// The residues of the returned structure the issue concerns, in
    /// hierarchy order; empty when it concerns none, or only ones the
    /// reader left out.
    pub fn residues(&self) -> &[ResidueId] {
        &self.residues
    }

    /// The atoms of the returned structure or topology the issue concerns,
    /// in dense order; empty when it concerns none, or only ones the reader
    /// left out. A record read as several components counts the atoms of
    /// all of them, in order, as its structure does, also in the report of
    /// one component.
    pub fn atoms(&self) -> &[TopologyAtomIndex] {
        &self.atoms
    }
}

/// Writes the [`message`](Issue::message).
impl fmt::Display for Issue {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(&self.message)
    }
}
