//! The failures specific to the PDB writer.
use std::fmt;

use crate::diagnostics::{
    bond_order_name, unrepresentable_state, AtomField, Capitalized, CellReason, Count,
    DiagnosticKind, GeometryField, LengthMismatch, Signed,
};
use crate::molecule::BondOrder;
use crate::topology::{InstanceAtomId, InstanceBondId, MoleculeInstanceId};
#[cfg(doc)]
use crate::{
    components::ComponentLibrary,
    diagnostics::FormatError,
    pdb::{PdbChainIdPolicy, PdbWriteOptions},
};

/// The largest atom serial number five hybrid-36 columns hold.
pub(crate) const MAX_ATOM_SERIAL: i64 = 87_440_031;

/// A failure specific to the PDB writer: the typed
/// [`format_detail`](crate::diagnostics::FormatError::format_detail) of a
/// write-stage [`FormatError`].
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PdbWriteErrorKind {
    /// The chain identifier is not one printable ASCII character, and under
    /// [`PdbChainIdPolicy::SegmentId`] not up to four, the segment
    /// identifier columns.
    InvalidChainId {
        /// An atom of the chain.
        atom: InstanceAtomId,
        /// The identifier.
        chain_id: String,
    },
    /// The residue name is longer than PDB's three columns or not printable
    /// ASCII without whitespace.
    InvalidResidueName {
        /// An atom of the residue.
        atom: InstanceAtomId,
        /// The name.
        name: String,
    },
    /// The atom name is empty, longer than PDB's four columns, or not
    /// printable ASCII without whitespace.
    InvalidAtomName {
        /// The atom.
        atom: InstanceAtomId,
        /// The name.
        name: String,
    },
    /// Two atoms of one residue have the same name, so a reader could not
    /// tell them apart.
    DuplicateAtomName {
        /// The second atom with the name.
        atom: InstanceAtomId,
        /// The name.
        name: String,
    },
    /// The insertion code is not one printable ASCII character.
    InvalidInsertionCode {
        /// An atom of the residue.
        atom: InstanceAtomId,
        /// The code.
        code: String,
    },
    /// The residue has no sequence number, or one that is not an integer
    /// from -999 to 2,436,111, the range of four hybrid-36 columns.
    InvalidResidueNumber {
        /// An atom of the residue.
        atom: InstanceAtomId,
        /// The author sequence number, if any.
        number: Option<String>,
    },
    /// The residue's atoms are not consecutive in dense atom order, which
    /// writers keep, so a reader would split the residue.
    NonContiguousResidue {
        /// The first atom that resumes the residue.
        atom: InstanceAtomId,
    },
    /// More atom and `TER` records than five hybrid-36 columns number.
    TooManyAtoms {
        /// The serial numbers the entry would need.
        serials: usize,
    },
    /// A coordinate does not fit the `%8.3f` columns, -999.999 to 9999.999 Å.
    CoordinateOutOfRange {
        /// The atom.
        atom: InstanceAtomId,
    },
    /// An occupancy does not fit the `%6.2f` columns, -99.99 to 999.99.
    OccupancyOutOfRange {
        /// The atom.
        atom: InstanceAtomId,
    },
    /// A B factor does not fit the `%6.2f` columns, -99.99 to 999.99 Å².
    BFactorOutOfRange {
        /// The atom.
        atom: InstanceAtomId,
    },
    /// A formal charge outside PDB's one-digit range -9..=9.
    FormalChargeOutOfRange {
        /// The atom.
        atom: InstanceAtomId,
        /// Its charge.
        charge: i8,
    },
    /// An atom has state PDB cannot carry, with
    /// [`PdbWriteOptions::implicit_hydrogens`] (for
    /// [`AtomField::Hydrogens`]) or [`PdbWriteOptions::chemistry`] set to
    /// fail.
    UnsupportedAtomField {
        /// The atom.
        atom: InstanceAtomId,
        /// The field.
        field: AtomField,
    },
    /// A molecule instance carries represented stereo, with
    /// [`PdbWriteOptions::chemistry`] set to fail.
    UnsupportedStereo(MoleculeInstanceId),
    /// A bond `CONECT` cannot state, with [`PdbWriteOptions::chemistry`] set
    /// to fail. Readers take a pair listed once as single, twice as double,
    /// and three times as triple, and a metal and a non-metal of different
    /// residues as dative whatever their listing. Within one residue, a
    /// metal bond reads as covalent or dative by its non-metal's other
    /// bonds. Zero-order and quadruple bonds, dative bonds between other
    /// pairs, metal bonds within one residue whose order that reading does
    /// not give, and other orders between a metal and a non-metal of
    /// different residues have no listing.
    UnsupportedBondOrder {
        /// The bond.
        bond: InstanceBondId,
        /// Its order.
        order: BondOrder,
    },
    /// A periodic cell `CRYST1` cannot carry, with
    /// [`PdbWriteOptions::cell`] set to fail.
    UnrepresentableCell {
        /// Why the cell cannot be written.
        reason: CellReason,
    },
    /// The bonds between two named heavy atoms of a residue the bundled
    /// [`ComponentLibrary`] covers differ from its template, which a reader
    /// applies to the residue whatever `CONECT` lists, with
    /// [`PdbWriteOptions::chemistry`] set to fail. A source with its own
    /// component bond table, such as an mmCIF `_chem_comp_bond` category that
    /// states a heme's iron-nitrogen bonds as single where the dictionary has
    /// coordination, can hold such bonds.
    DictionaryBondConflict {
        /// The two atoms.
        atoms: [InstanceAtomId; 2],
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
        atom: InstanceAtomId,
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
        atoms: [InstanceAtomId; 2],
    },
    /// The 1-based geometry `geometry` of a structure set has state PDB cannot
    /// carry, with [`PdbWriteOptions::geometry_metadata`] set to fail. A
    /// bare time order is reported for the first geometry.
    UnrepresentableGeometry {
        /// The 1-based geometry number.
        geometry: usize,
        /// The state; see [`PdbWriteOptions::geometry_metadata`].
        field: GeometryField,
    },
    /// The structure set has no geometries.
    EmptyStructureSet,
    /// The structure set reads its geometries from a file on demand; load
    /// them with [`StructureSet::from_reader`](crate::structure::StructureSet::from_reader)
    /// first.
    GeometriesNotInMemory,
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
                "{} repeats atom name {name:?} in its residue.",
                Capitalized(atom)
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
                "{} resumes its residue after atoms of another residue.",
                Capitalized(atom)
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
                "{} has formal charge {charge}, outside PDB's range of -9 to 9.",
                Capitalized(atom)
            ),
            Self::UnsupportedAtomField { atom, field } => write!(
                f,
                "The {field} of {atom} {} no PDB representation.",
                field.verb()
            ),
            Self::UnsupportedStereo(molecule) => write!(
                f,
                "The stereochemistry of {molecule} has no PDB representation."
            ),
            Self::UnsupportedBondOrder { bond, order } => write!(
                f,
                "The {} order of {bond} has no CONECT representation.",
                bond_order_name(*order)
            ),
            Self::UnrepresentableCell { reason } => reason.fmt(f),
            Self::ChargeNotReadBack { atom, charge, read } => write!(
                f,
                "{} has charge {}. A PDB reader gives it {}.",
                Capitalized(atom),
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
                    "{} and {} are not bonded, but the component dictionary bonds them.",
                    Capitalized(atoms[0]),
                    atoms[1]
                ),
            },
            Self::InferredBond {
                atoms: [left, right],
            } => write!(
                f,
                "{} and {right} are not bonded, but a reader bonds them from their distance.",
                Capitalized(left)
            ),
            Self::UnrepresentableGeometry { geometry, field } => {
                f.write_str(&unrepresentable_state("PDB", *field, Some(*geometry)))
            }
            Self::EmptyStructureSet => f.write_str("The structure set has no geometries."),
            Self::GeometriesNotInMemory => {
                f.write_str("The structure set needs its geometries in memory.")
            }
            Self::ProvenanceCountMismatch(error) => error.fmt(f),
        }
    }
}
