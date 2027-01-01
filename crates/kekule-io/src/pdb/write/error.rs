//! The failures specific to the PDB writer.
use std::fmt;

#[cfg(doc)]
use crate::{
    components::ComponentLibrary,
    pdb::{PdbChainIdPolicy, PdbWriteOptions},
};
#[cfg(doc)]
use kekule_core::diagnostics::FormatError;
use kekule_core::diagnostics::{
    bond_order_name, unrepresentable_state, AtomField, CellReason, Count, DiagnosticKind,
    GeometryField, LengthMismatch, Signed,
};
use kekule_core::molecule::BondOrder;
use kekule_core::topology::{AtomIndex, BondIndex};

/// The largest atom serial number five hybrid-36 columns hold.
pub(crate) const MAX_ATOM_SERIAL: i64 = 87_440_031;

/// A failure specific to the PDB writer: the typed
/// [`format_detail`](kekule_core::diagnostics::FormatError::format_detail) of a
/// write-stage [`FormatError`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PdbWriteErrorKind {
    /// The chain identifier is not one printable ASCII character, and under
    /// [`PdbChainIdPolicy::SegmentId`] not up to four, the segment
    /// identifier columns.
    InvalidChainId {
        /// An atom of the chain.
        atom: AtomIndex,
        /// The identifier.
        chain_id: String,
    },
    /// The residue name is longer than PDB's three columns or not printable
    /// ASCII without whitespace.
    InvalidResidueName {
        /// An atom of the residue.
        atom: AtomIndex,
        /// The name.
        name: String,
    },
    /// The atom name is empty, longer than PDB's four columns, or not
    /// printable ASCII without whitespace.
    InvalidAtomName {
        /// The atom.
        atom: AtomIndex,
        /// The name.
        name: String,
    },
    /// Two atoms of one residue have the same name, so a reader could not
    /// tell them apart.
    DuplicateAtomName {
        /// The second atom with the name.
        atom: AtomIndex,
        /// The name.
        name: String,
    },
    /// The insertion code is not one printable ASCII character.
    InvalidInsertionCode {
        /// An atom of the residue.
        atom: AtomIndex,
        /// The code.
        code: String,
    },
    /// The residue has no sequence number, or one that is not an integer
    /// from -999 to 2,436,111, the range of four hybrid-36 columns.
    InvalidResidueNumber {
        /// An atom of the residue.
        atom: AtomIndex,
        /// The author sequence number, if any.
        number: Option<String>,
    },
    /// The residue's atoms are not consecutive in atom order, which writers
    /// keep, so a reader would split the residue. Write the topology
    /// [`in_hierarchy_order`](kekule_core::topology::Topology::in_hierarchy_order).
    NonContiguousResidue {
        /// The first atom that resumes the residue.
        atom: AtomIndex,
    },
    /// More atom and `TER` records than five hybrid-36 columns number.
    TooManyAtoms {
        /// The serial numbers the entry would need.
        serials: usize,
    },
    /// A coordinate does not fit the `%8.3f` columns, -999.999 to 9999.999 Å.
    CoordinateOutOfRange {
        /// The atom.
        atom: AtomIndex,
    },
    /// An occupancy does not fit the `%6.2f` columns, -99.99 to 999.99.
    OccupancyOutOfRange {
        /// The atom.
        atom: AtomIndex,
    },
    /// A B factor does not fit the `%6.2f` columns, -99.99 to 999.99 Å².
    BFactorOutOfRange {
        /// The atom.
        atom: AtomIndex,
    },
    /// A formal charge outside PDB's one-digit range -9..=9.
    FormalChargeOutOfRange {
        /// The atom.
        atom: AtomIndex,
        /// Its charge.
        charge: i8,
    },
    /// An atom has state PDB cannot carry, with
    /// [`PdbWriteOptions::implicit_hydrogens`] (for
    /// [`AtomField::Hydrogens`]) or [`PdbWriteOptions::chemistry`] set to
    /// fail.
    UnsupportedAtomField {
        /// The atom.
        atom: AtomIndex,
        /// The field.
        field: AtomField,
    },
    /// A molecule, by its position in
    /// [`Topology::molecules`](kekule_core::topology::Topology::molecules),
    /// carries represented stereo, with [`PdbWriteOptions::chemistry`] set
    /// to fail.
    UnsupportedStereo(usize),
    /// A bond `CONECT` cannot state, with [`PdbWriteOptions::chemistry`] set
    /// to fail. Readers take a pair listed once as single, twice as double,
    /// and three times as triple; a metal and a non-metal of different
    /// residues as dative whatever the listing; and a metal bond within one
    /// residue as covalent or dative by its non-metal's other bonds. Other
    /// orders, such as zero-order and quadruple bonds, have no listing.
    UnsupportedBondOrder {
        /// The bond.
        bond: BondIndex,
        /// Its order.
        order: BondOrder,
    },
    /// A periodic cell `CRYST1` cannot carry, with
    /// [`PdbWriteOptions::cell`] set to fail.
    UnrepresentableCell {
        /// Why the cell cannot be written.
        reason: CellReason,
    },
    /// The bond between two named heavy atoms of a residue the bundled
    /// [`ComponentLibrary`] covers differs from its template, which a reader
    /// applies whatever `CONECT` lists, with [`PdbWriteOptions::chemistry`]
    /// set to fail; as a heme's iron-nitrogen bonds read from an mmCIF
    /// `_chem_comp_bond` table as single where the dictionary has
    /// coordination.
    DictionaryBondConflict {
        /// The two atoms.
        atoms: [AtomIndex; 2],
        /// The structure's bond order between them, if they are bonded.
        order: Option<BondOrder>,
    },
    /// A reader gives the atom another charge than the structure's, with
    /// [`PdbWriteOptions::chemistry`] set to fail. Readers derive the
    /// charges of residues the dictionary covers, and ignore a stated 0 in
    /// a residue without hydrogens: a neutral lysine `NZ` without
    /// hydrogens reads as +1.
    ChargeNotReadBack {
        /// The atom.
        atom: AtomIndex,
        /// The structure's charge, in e.
        charge: i8,
        /// The charge a reader gives it, in e.
        read: i8,
    },
    /// The structure leaves two atoms unbonded that a reader bonds from
    /// their distance, with [`PdbWriteOptions::chemistry`] set to fail: the
    /// standard polymer link of residues adjacent along a chain, or a
    /// disulfide between cysteine `SG` atoms. No record keeps them apart.
    InferredBond {
        /// The two atoms.
        atoms: [AtomIndex; 2],
    },
    /// The 1-based geometry `geometry` of a structure set has state PDB cannot
    /// carry, with [`PdbWriteOptions::geometry_metadata`],
    /// [`PdbWriteOptions::annotations`], or [`PdbWriteOptions::properties`]
    /// set to fail.
    UnrepresentableGeometry {
        /// The 1-based geometry number.
        geometry: usize,
        /// The state.
        field: GeometryField,
    },
    /// The structure set has no geometries.
    EmptyStructureSet,
    /// The number of provenance records does not match the number of
    /// structures: one for a structure, one per geometry or item.
    ProvenanceCountMismatch(LengthMismatch),
}

impl PdbWriteErrorKind {
    /// The diagnostic kind of a write error with this detail:
    /// [`DiagnosticKind::Inconsistent`] for an empty structure set and for
    /// provenance that does not match the structures, and
    /// [`DiagnosticKind::Unsupported`] otherwise.
    pub const fn kind(&self) -> DiagnosticKind {
        match self {
            Self::EmptyStructureSet | Self::ProvenanceCountMismatch(_) => {
                DiagnosticKind::Inconsistent
            }
            _ => DiagnosticKind::Unsupported,
        }
    }
}

impl fmt::Display for PdbWriteErrorKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidChainId { atom, chain_id } => write!(
                f,
                "Chain ID {chain_id:?} of {atom} does not fit PDB's chain columns."
            ),
            Self::InvalidResidueName { atom, name } => write!(
                f,
                "Residue name {name:?} of {atom} does not fit PDB's three ASCII residue-name \
                 columns."
            ),
            Self::InvalidAtomName { atom, name } => write!(
                f,
                "Atom name {name:?} of {atom} does not fit PDB's four atom-name columns."
            ),
            Self::DuplicateAtomName { atom, name } => write!(
                f,
                "Atom {} repeats atom name {name:?} in its residue.",
                atom.index()
            ),
            Self::InvalidInsertionCode { atom, code } => write!(
                f,
                "Insertion code {code:?} of {atom} does not fit PDB's one ASCII column."
            ),
            Self::InvalidResidueNumber { atom, number } => match number {
                Some(number) => write!(
                    f,
                    "Residue number {number:?} of {atom} is not a PDB residue number."
                ),
                None => write!(f, "The residue of {atom} has no sequence number."),
            },
            Self::NonContiguousResidue { atom } => write!(
                f,
                "Atom {} resumes its residue after atoms of another residue. Order the atoms by residue first.",
                atom.index()
            ),
            Self::TooManyAtoms { serials } => write!(
                f,
                "The entry needs {} serial numbers. PDB has {}.",
                Count(*serials),
                Count(MAX_ATOM_SERIAL as usize)
            ),
            Self::CoordinateOutOfRange { atom } => write!(
                f,
                "A coordinate of {atom} is outside PDB's range of -999.999 to 9999.999 Å."
            ),
            Self::OccupancyOutOfRange { atom } => write!(
                f,
                "The occupancy of {atom} is outside PDB's range of -99.99 to 999.99."
            ),
            Self::BFactorOutOfRange { atom } => write!(
                f,
                "The B factor of {atom} is outside PDB's range of -99.99 to 999.99 Å²."
            ),
            Self::FormalChargeOutOfRange { atom, charge } => write!(
                f,
                "Atom {} has formal charge {charge}, outside PDB's range of -9 to 9.",
                atom.index()
            ),
            Self::UnsupportedAtomField { atom, field } => write!(
                f,
                "The {field} of {atom} {} no PDB representation.",
                field.verb()
            ),
            Self::UnsupportedStereo(molecule) => write!(
                f,
                "The stereochemistry of molecule {molecule} has no PDB representation."
            ),
            Self::UnsupportedBondOrder { bond, order } => write!(
                f,
                "The {} order of {bond} has no CONECT representation.",
                bond_order_name(*order)
            ),
            Self::UnrepresentableCell { reason } => reason.fmt(f),
            Self::ChargeNotReadBack { atom, charge, read } => write!(
                f,
                "Atom {} has charge {}. A PDB reader gives it {}.",
                atom.index(),
                Signed(*charge),
                Signed(*read)
            ),
            Self::DictionaryBondConflict { atoms, order } => match order {
                Some(order) => write!(
                    f,
                    "The {} bond between {} and {} differs from the component dictionary.",
                    bond_order_name(*order),
                    atoms[0],
                    atoms[1]
                ),
                None => write!(
                    f,
                    "Atom {} and {} are not bonded, but the component dictionary bonds them.",
                    atoms[0].index(),
                    atoms[1]
                ),
            },
            Self::InferredBond {
                atoms: [left, right],
            } => write!(
                f,
                "Atom {} and {right} are not bonded, but a reader bonds them from their distance.",
                left.index()
            ),
            Self::UnrepresentableGeometry { geometry, field } => {
                f.write_str(&unrepresentable_state("PDB", *field, Some(*geometry)))
            }
            Self::EmptyStructureSet => f.write_str("The structure set has no geometries."),
            Self::ProvenanceCountMismatch(error) => error.fmt(f),
        }
    }
}
