//! A rejected edit of a topology, its hierarchy, selections, properties,
//! structures, structure sets or geometry columns.

use super::{
    error_type, CapacityExceeded, GeometryErrorKind, IndexOutOfRange, LengthMismatch,
    TopologyMismatch,
};
use crate::properties::{PropertyDomain, PropertyKey, PropertyUnit};
use crate::stereo::{StereoElementId, StereoGroupId, StereoViolation};
use crate::topology::{AtomIndex, BondIndex, ChainIndex, HierarchyIdKind, ResidueIndex};

error_type!(
    /// A rejected edit of a topology, its hierarchy, selections, properties,
    /// structures, structure sets or geometry columns.
    /// [`kind`](EditError::kind) classifies what a caller can act on, the
    /// `Display` text is the message, and `source()` is the typed cause.
    EditError,
    EditErrorKind
);

/// What kind of edit failed.
#[derive(Debug, Clone, PartialEq)]
pub enum EditErrorKind {
    /// The atom is deleted or not in the topology, structure or provenance.
    MissingAtom(AtomIndex),
    /// The bond is deleted or not in the topology.
    MissingBond(BondIndex),
    /// The chain is deleted or not in the topology's hierarchy.
    MissingChain(ChainIndex),
    /// The residue is deleted or not in the topology's hierarchy.
    MissingResidue(ResidueIndex),
    /// The stereo element does not exist.
    MissingStereoElement(StereoElementId),
    /// The stereo group does not exist.
    MissingStereoGroup(StereoGroupId),
    /// The molecule, by its position in the topology, is not in the topology.
    MissingMolecule(usize),
    /// A link to a symmetry mate names an operation its crystal does not have.
    MissingOperation(usize),
    /// Represented stereo is inconsistent with the graph or with the other
    /// stereo assertions; the message writes the first violation.
    InvalidStereo(Vec<StereoViolation>),
    /// A bond would join an atom to itself.
    SelfBond(AtomIndex),
    /// A bond between these atoms already exists.
    DuplicateBond {
        /// One endpoint.
        a: AtomIndex,
        /// The other endpoint.
        b: AtomIndex,
    },
    /// A new item cannot be given a fixed-width index.
    Capacity(CapacityExceeded),
    /// An edit would raise an atom's fixed implicit-hydrogen count past 255.
    HydrogenCountOverflow {
        /// The atom.
        atom: AtomIndex,
        /// The count it would hold.
        count: usize,
    },
    /// Bonds added to an atom took it past its largest allowed valence, with
    /// no hydrogen left to give up.
    HydrogenDeficit {
        /// The atom.
        atom: AtomIndex,
        /// The hydrogens it lacks.
        missing: usize,
    },
    /// A halogen still has oxo double bonds that publication separates.
    UnnormalizedOxohalogen {
        /// The halogen.
        atom: AtomIndex,
    },
    /// A selection, value or structure of another topology layout was given.
    TopologyMismatch(TopologyMismatch),
    /// A property edit of a topology failed; see the source.
    Property,
    /// Property rows of an appended part could not be copied; see the source.
    AppendProperty {
        /// The table whose rows could not be appended.
        domain: PropertyDomain,
    },
    /// A hierarchy lookup by name or label found no match.
    NotFound(HierarchyIdKind),
    /// A hierarchy lookup by name or label found more than one match.
    Ambiguous {
        /// The kind of node looked up.
        kind: HierarchyIdKind,
        /// The number of matches.
        matches: usize,
    },
    /// An atom is out of order or repeated in input that must strictly
    /// increase.
    UnsortedAtom(AtomIndex),
    /// An atom mask does not have one bit per atom, rounded up to whole words.
    AtomMaskLength {
        /// The number of words the topology's atoms need.
        expected: usize,
        /// The number of words supplied.
        actual: usize,
    },
    /// The text is not a valid property key.
    InvalidPropertyKey,
    /// The text is not a namespaced name.
    InvalidNamespacedName,
    /// A column, row set, array or replacement has the wrong length.
    LengthMismatch(LengthMismatch),
    /// A row or geometry index is outside its table, array or set.
    IndexOutOfRange(IndexOutOfRange),
    /// The property row belongs to an entity deleted from an editor's draft.
    RemovedRow {
        /// The removed row's index.
        index: usize,
    },
    /// A property column or value has another type than the existing column.
    PropertyTypeMismatch {
        /// The key of the existing column.
        key: PropertyKey,
    },
    /// A geometry property has another type or unit than the same property
    /// of the other geometries of its structure set.
    SetPropertyTypeMismatch {
        /// The key of the property.
        key: PropertyKey,
        /// The geometry the value belongs to, where known.
        geometry: Option<usize>,
    },
    /// A value is NaN or infinite.
    NonFinite {
        /// The row of the value, or `None` for a single value.
        index: Option<usize>,
    },
    /// A real value's unit does not convert to the unit of its column.
    IncompatibleUnits {
        /// The unit of the existing column.
        column: PropertyUnit,
        /// The unit of the value or column written to it.
        value: PropertyUnit,
    },
    /// Atoms were added to a geometry whose velocities or forces lack them.
    AddedAtomDynamics {
        /// The number of added atoms.
        added: usize,
    },
    /// An appended structure's periodic cell differs from the parts before it.
    IncompatibleAppendCell {
        /// The position of the source among the appended ones.
        source: usize,
    },
    /// Some appended parts have velocities or forces and others lack them.
    MixedAppendDynamics,
    /// The periodic cell is invalid; the kind says why.
    Cell(GeometryErrorKind),
    /// There are no structures to collect.
    EmptySource,
    /// A geometry of a structure set is invalid; see the source.
    InvalidGeometry,
    /// Projecting a topology onto a selection failed; see the source.
    Subset,
    /// The text is not an element symbol.
    UnknownElementSymbol,
    /// The atomic number is outside 1 to 118.
    InvalidAtomicNumber(u8),
}

/// Errors whose message is the text of a shared payload.
impl EditError {
    #[doc(hidden)]
    pub fn capacity(error: CapacityExceeded) -> Self {
        let message = error.to_string();
        Self::new(EditErrorKind::Capacity(error), message)
    }

    #[doc(hidden)]
    pub fn topology_mismatch(mismatch: TopologyMismatch) -> Self {
        let message = mismatch.to_string();
        Self::new(EditErrorKind::TopologyMismatch(mismatch), message)
    }

    #[doc(hidden)]
    pub fn length_mismatch(error: LengthMismatch) -> Self {
        let message = error.to_string();
        Self::new(EditErrorKind::LengthMismatch(error), message)
    }

    #[doc(hidden)]
    pub fn index_out_of_range(error: IndexOutOfRange) -> Self {
        let message = error.to_string();
        Self::new(EditErrorKind::IndexOutOfRange(error), message)
    }
}

/// A structure and a provenance that [`SourcedStructure::from_parts`](kekule_io::provenance::SourcedStructure::from_parts) does
/// not join: the provenance names something the structure's topology does
/// not have, so it describes another structure. A provenance read with a
/// structure names that structure as read; after an edit,
/// [`StructureProvenance::follow_edit`](kekule_io::provenance::StructureProvenance::follow_edit) gives the provenance of the edited
/// structure.
impl EditError {
    /// The provenance names this atom: one with source identity, a partner
    /// of a coordination record, or a partner of a link to a symmetry mate.
    #[doc(hidden)]
    pub fn unknown_provenance_atom(atom: AtomIndex) -> Self {
        Self::new(
            EditErrorKind::MissingAtom(atom),
            format!("The provenance names {atom}. The structure has no such atom."),
        )
    }

    /// A link to a symmetry mate names this operation, which the
    /// provenance's crystal does not have.
    #[doc(hidden)]
    pub fn unknown_provenance_operation(operation: usize) -> Self {
        Self::new(
            EditErrorKind::MissingOperation(operation),
            format!(
                "The provenance names symmetry operation {operation}. Its crystal has no such operation."
            ),
        )
    }

    /// The provenance names this chain as the chain of a polymer entity's
    /// instance.
    #[doc(hidden)]
    pub fn unknown_provenance_chain(chain: ChainIndex) -> Self {
        Self::new(
            EditErrorKind::MissingChain(chain),
            format!("The provenance names {chain}. The structure has no such chain."),
        )
    }

    /// The provenance names this residue as the residue at a position of a
    /// polymer entity's instance.
    #[doc(hidden)]
    pub fn unknown_provenance_residue(residue: ResidueIndex) -> Self {
        Self::new(
            EditErrorKind::MissingResidue(residue),
            format!("The provenance names {residue}. The structure has no such residue."),
        )
    }
}
