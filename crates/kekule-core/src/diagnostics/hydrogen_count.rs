use std::fmt;

use crate::topology::AtomIndex;

/// An atom's implicit hydrogen count is inferred but not perceived, so an
/// operation that needs every hydrogen cannot run.
///
/// Missing valence perception is not zero hydrogens. Perceive valence, for
/// example with `Perception::perceive`, before the operation.
///
/// Writes `The hydrogen count of atom 3 is unknown. Perceive valence first,
/// with permissive validation if strict validation fails.`
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct UnknownHydrogenCount {
    atom: AtomIndex,
}

impl UnknownHydrogenCount {
    /// Reports that the hydrogen count of `atom` is unknown.
    pub const fn new(atom: AtomIndex) -> Self {
        Self { atom }
    }

    /// The atom whose implicit hydrogen count is unknown.
    pub const fn atom(&self) -> AtomIndex {
        self.atom
    }
}

impl fmt::Display for UnknownHydrogenCount {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "The hydrogen count of {} is unknown. Perceive valence first, with permissive \
             validation if strict validation fails.",
            self.atom
        )
    }
}

impl std::error::Error for UnknownHydrogenCount {}
