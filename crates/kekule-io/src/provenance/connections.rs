//! Connection records a source states that are no bonds of the structure:
//! metal coordination between residues, and links to symmetry mates.
use kekule_core::crystal::SymmetryCopy;
use kekule_core::topology::AtomIndex;

/// A connection record between atoms of two symmetry copies of the crystal,
/// as `_struct_conn` rows with `ptnr1_symmetry` or `ptnr2_symmetry` and PDB
/// `LINK` and `SSBOND` records with symmetry operators state: a disulfide
/// across a twofold axis, or a metal that two copies of a chain hold.
///
/// It is a crystal contact, never a bond of the structure, so it does not join
/// molecules. Each partner is an atom of the structure with the copy that
/// places it; [`Crystal::image`](kekule_core::crystal::Crystal::image) gives
/// its position.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SymmetryLink {
    #[doc(hidden)]
    pub atoms: [AtomIndex; 2],
    #[doc(hidden)]
    pub copies: [SymmetryCopy; 2],
    #[doc(hidden)]
    pub connection_id: Option<String>,
    #[doc(hidden)]
    pub connection_type: String,
    #[doc(hidden)]
    pub source_line: Option<usize>,
}

impl SymmetryLink {
    /// The two partners, in the order the record names them.
    pub const fn atoms(&self) -> [AtomIndex; 2] {
        self.atoms
    }

    /// The copy of the crystal each partner is in, numbered by the crystal's
    /// operations. The model itself is [the identity's
    /// copy](kekule_core::crystal::SpaceGroup::identity_copy), `1_555` in every
    /// entry of the archive.
    pub const fn copies(&self) -> [SymmetryCopy; 2] {
        self.copies
    }

    /// The source connection ID, if the record has one.
    pub fn connection_id(&self) -> Option<&str> {
        self.connection_id.as_deref()
    }

    /// The source connection type or record name, such as `disulf` or
    /// `LINK`.
    pub fn connection_type(&self) -> &str {
        &self.connection_type
    }

    /// The 1-based source line of the record, if known.
    pub const fn source_line(&self) -> Option<usize> {
        self.source_line
    }
}
