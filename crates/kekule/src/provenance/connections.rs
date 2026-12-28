//! Connection records a source states that are no bonds of the structure:
//! metal coordination between residues, and links to symmetry mates.
use crate::crystal::SymmetryCopy;
use crate::topology::InstanceAtomId;

/// Metal coordination a connection record states between atoms of different
/// residues, such as an mmCIF `metalc` row or a PDB `LINK` from a metal to a
/// non-metal.
///
/// Coordination between residues is source connection metadata, not a bond:
/// covalent connectedness alone decides molecule boundaries, so a metal ion,
/// its ligands, and the protein that coordinates it stay separate molecules.
/// The mmCIF and PDB writers state these records again, as `metalc` rows
/// and `LINK` records, when they are given the provenance. Coordination within
/// one residue, such as heme's Fe-N bonds, stays a dative bond.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CoordinationProvenance {
    pub(crate) atoms: [InstanceAtomId; 2],
    pub(crate) connection_id: Option<String>,
    pub(crate) connection_type: String,
    pub(crate) source_line: Option<usize>,
}

impl CoordinationProvenance {
    /// The two partners, in the order the record names them.
    pub const fn atoms(&self) -> [InstanceAtomId; 2] {
        self.atoms
    }

    /// The source connection ID, if the record has one.
    pub fn connection_id(&self) -> Option<&str> {
        self.connection_id.as_deref()
    }

    /// The source connection type, such as `metalc`, or the record name, such
    /// as `LINK` or `CONECT`.
    pub fn connection_type(&self) -> &str {
        &self.connection_type
    }

    /// The 1-based source line of the record, if known.
    pub const fn source_line(&self) -> Option<usize> {
        self.source_line
    }
}

/// A connection record between atoms of two symmetry copies of the crystal,
/// as `_struct_conn` rows with `ptnr1_symmetry` or `ptnr2_symmetry` and PDB
/// `LINK` and `SSBOND` records with symmetry operators state: a disulfide
/// across a twofold axis, or a metal that two copies of a chain hold.
///
/// It is a crystal contact, never a bond of the structure, so it does not
/// join molecules. Each partner is an atom of the structure with the copy
/// that places it; [`Crystal::image`](crate::crystal::Crystal::image) gives its position.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SymmetryLink {
    pub(crate) atoms: [InstanceAtomId; 2],
    pub(crate) copies: [SymmetryCopy; 2],
    pub(crate) connection_id: Option<String>,
    pub(crate) connection_type: String,
    pub(crate) source_line: Option<usize>,
}

impl SymmetryLink {
    /// The two partners, in the order the record names them.
    pub const fn atoms(&self) -> [InstanceAtomId; 2] {
        self.atoms
    }

    /// The copy of the crystal each partner is in, numbered by the
    /// crystal's operations. The model itself is
    /// [the identity's copy](crate::crystal::SpaceGroup::identity_copy),
    /// `1_555` in every entry of the archive.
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
