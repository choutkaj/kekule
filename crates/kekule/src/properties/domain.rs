//! The entity domains of topology property tables.

use std::fmt;

/// The entities one table of a topology's properties has a row for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum PropertyDomain {
    /// Atoms.
    Atoms,
    /// Bonds.
    Bonds,
    /// Chains.
    Chains,
    /// Residues.
    Residues,
}

impl fmt::Display for PropertyDomain {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Atoms => "atom",
            Self::Bonds => "bond",
            Self::Chains => "chain",
            Self::Residues => "residue",
        })
    }
}
