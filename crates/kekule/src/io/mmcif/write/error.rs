//! The failures specific to the mmCIF writer.
use std::fmt;

use crate::diagnostics::{
    bond_order_name, unrepresentable_state, AtomField, Capitalized, CellReason, DiagnosticKind,
    GeometryField, LengthMismatch, Signed,
};
use crate::io::macromolecular::EntityKind;
use crate::molecule::BondOrder;
use crate::topology::{InstanceAtomId, InstanceBondId, MoleculeClass, MoleculeInstanceId};
#[cfg(doc)]
use crate::{
    diagnostics::{FormatError, UnrepresentablePolicy},
    mmcif::{MmcifBlockSource, MmcifWriteOptions},
};

/// The most decimal places the writer gives coordinates.
pub(crate) const MAX_COORDINATE_PRECISION: usize = 15;

/// A failure specific to the mmCIF writer: the typed
/// [`format_detail`](crate::diagnostics::FormatError::format_detail) of a
/// write-stage [`FormatError`].
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MmcifWriteErrorKind {
    /// [`MmcifWriteOptions::block_name`] or
    /// [`MmcifBlockSource::block_name`] is empty or not a valid data block
    /// name.
    InvalidBlockName(String),
    /// Two written data blocks would have this name, compared
    /// case-insensitively as mmCIF block names are.
    DuplicateBlockName(String),
    /// [`MmcifWriteOptions::coordinate_precision`] exceeds the supported
    /// maximum.
    CoordinatePrecisionTooLarge(usize),
    /// Explicit entity semantics leave this molecule instance unclassified.
    MissingEntityClassification(MoleculeInstanceId),
    /// Entity semantics classify this molecule instance more than once.
    DuplicateEntityClassification(MoleculeInstanceId),
    /// The instances one mmCIF entity would cover have different
    /// classifications.
    ConflictingEntityClassifications {
        /// The molecule instance.
        molecule: MoleculeInstanceId,
        /// The conflicting classifications.
        classifications: Vec<EntityKind>,
    },
    /// The classification names an entity type the writer does not support.
    UnsupportedEntityClassification {
        /// The molecule instance.
        molecule: MoleculeInstanceId,
        /// The source entity type.
        classification: String,
    },
    /// Canonical topology classification does not determine one mmCIF entity
    /// kind for this molecule instance.
    UnresolvedCanonicalEntityClassification {
        /// The molecule instance.
        molecule: MoleculeInstanceId,
        /// Its canonical class.
        classification: MoleculeClass,
    },
    /// A structural instance has several source entity IDs.
    ConflictingAsymEntityIds {
        /// The structural instance (`label_asym_id`).
        asym_id: String,
        /// The conflicting entity IDs.
        entity_ids: Vec<String>,
    },
    /// A structural instance has several entity classifications.
    ConflictingAsymEntityClassifications {
        /// The structural instance (`label_asym_id`).
        asym_id: String,
        /// The conflicting classifications.
        classifications: Vec<EntityKind>,
    },
    /// A source entity has several classifications.
    ConflictingSourceEntityClassifications {
        /// The source entity ID.
        entity_id: String,
        /// The conflicting classifications.
        classifications: Vec<EntityKind>,
    },
    /// Entity semantics name a molecule instance the structure does not have.
    UnknownClassifiedMolecule(MoleculeInstanceId),
    /// A hierarchy atom has no biomolecular atom site.
    MissingAtomSite(InstanceAtomId),
    /// An atom appears in more than one biomolecular atom site.
    DuplicateAtomSite(InstanceAtomId),
    /// An atom's atom-site field disagrees with the rest of its residue or
    /// chain.
    InconsistentAtomSite {
        /// The atom.
        atom: InstanceAtomId,
        /// The inconsistent field.
        field: AtomField,
    },
    /// An atom duplicates another atom's identity within one residue.
    DuplicateAtomIdentity(InstanceAtomId),
    /// The provenance names this atom twice.
    DuplicateAtomProvenance(InstanceAtomId),
    /// The provenance names an atom the structure does not have.
    UnknownAtomProvenance(InstanceAtomId),
    /// An atom has state mmCIF cannot carry, with
    /// [`MmcifWriteOptions::implicit_hydrogens`] (for
    /// [`AtomField::Hydrogens`]) or [`MmcifWriteOptions::chemistry`] set to
    /// fail.
    UnsupportedAtomField {
        /// The atom.
        atom: InstanceAtomId,
        /// The unsupported field.
        field: AtomField,
    },
    /// An atom's formal charge is outside the PDBx/mmCIF range -8..=8.
    FormalChargeOutOfRange {
        /// The atom.
        atom: InstanceAtomId,
        /// Its formal charge.
        charge: i8,
    },
    /// A molecule instance carries represented stereo, with
    /// [`MmcifWriteOptions::chemistry`] set to fail.
    UnsupportedStereo(MoleculeInstanceId),
    /// A zero-order bond, which `_struct_conn` cannot state, with
    /// [`MmcifWriteOptions::chemistry`] set to fail.
    UnsupportedBondOrder {
        /// The bond.
        bond: InstanceBondId,
        /// Its order.
        order: BondOrder,
    },
    /// A residue the component dictionary covers lacks a bond its template
    /// has between these two heavy atoms, which a reader adds to the
    /// residue whatever `_struct_conn` states, with
    /// [`MmcifWriteOptions::chemistry`] set to fail.
    DictionaryBondMissing {
        /// The two atoms.
        atoms: [InstanceAtomId; 2],
    },
    /// The structure leaves two atoms unbonded that a reader bonds from
    /// their distance, with [`MmcifWriteOptions::chemistry`] set to fail:
    /// the standard polymer link of residues adjacent along a chain, or a
    /// disulfide between cysteine `SG` atoms. No row keeps them apart.
    InferredBond {
        /// The two atoms.
        atoms: [InstanceAtomId; 2],
    },
    /// A reader gives the atom another charge than the structure's, with
    /// [`MmcifWriteOptions::chemistry`] set to fail. Readers derive the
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
    /// A `_struct_conn` partner cannot select this atom unambiguously.
    AmbiguousConnectionSelector(InstanceAtomId),
    /// A text value cannot be written as a single mmCIF token, for example
    /// because it is empty or spans lines.
    UnsupportedTextValue {
        /// The mmCIF item the value belongs to, such as
        /// `_atom_site.label_atom_id`.
        item: String,
    },
    /// The number of provenance records does not match the number of
    /// structures written.
    ProvenanceCountMismatch(LengthMismatch),
    /// The 1-based geometry `geometry` differs from the first geometry in a
    /// part one mmCIF block shares between models.
    IncompatibleGeometry {
        /// The 1-based geometry number.
        geometry: usize,
        /// The differing part.
        category: MmcifSharedCategory,
    },
    /// A periodic cell mmCIF cannot represent, with
    /// [`UnrepresentablePolicy::Fail`].
    UnrepresentableCell {
        /// Why the cell cannot be written.
        reason: CellReason,
    },
    /// The structure set has no geometries.
    EmptyStructureSet,
    /// A structure set reads its geometries from a file on demand; load
    /// them with [`StructureSet::from_reader`](crate::structure::StructureSet::from_reader)
    /// first.
    GeometriesNotInMemory,
    /// The 1-based geometry `geometry` of a structure set has state mmCIF cannot
    /// represent, with [`MmcifWriteOptions::geometry_metadata`] set to fail. A
    /// bare time order is reported for the first geometry.
    UnrepresentableGeometry {
        /// The 1-based geometry number.
        geometry: usize,
        /// The state; see [`MmcifWriteOptions::geometry_metadata`].
        field: GeometryField,
    },
}

impl MmcifWriteErrorKind {
    /// The diagnostic kind of a write error with this detail.
    pub const fn kind(&self) -> DiagnosticKind {
        match self {
            Self::InvalidBlockName(_)
            | Self::DuplicateBlockName(_)
            | Self::CoordinatePrecisionTooLarge(_) => DiagnosticKind::InvalidValue,
            Self::UnknownClassifiedMolecule(_) | Self::UnknownAtomProvenance(_) => {
                DiagnosticKind::InvalidReference
            }
            Self::UnsupportedEntityClassification { .. }
            | Self::UnresolvedCanonicalEntityClassification { .. }
            | Self::UnsupportedAtomField { .. }
            | Self::FormalChargeOutOfRange { .. }
            | Self::UnsupportedStereo(_)
            | Self::UnsupportedBondOrder { .. }
            | Self::DictionaryBondMissing { .. }
            | Self::InferredBond { .. }
            | Self::ChargeNotReadBack { .. }
            | Self::AmbiguousConnectionSelector(_)
            | Self::UnsupportedTextValue { .. }
            | Self::UnrepresentableGeometry { .. }
            | Self::UnrepresentableCell { .. }
            | Self::GeometriesNotInMemory => DiagnosticKind::Unsupported,
            Self::MissingEntityClassification(_)
            | Self::DuplicateEntityClassification(_)
            | Self::ConflictingEntityClassifications { .. }
            | Self::ConflictingAsymEntityIds { .. }
            | Self::ConflictingAsymEntityClassifications { .. }
            | Self::ConflictingSourceEntityClassifications { .. }
            | Self::MissingAtomSite(_)
            | Self::DuplicateAtomSite(_)
            | Self::InconsistentAtomSite { .. }
            | Self::DuplicateAtomIdentity(_)
            | Self::DuplicateAtomProvenance(_)
            | Self::EmptyStructureSet
            | Self::ProvenanceCountMismatch(_)
            | Self::IncompatibleGeometry { .. } => DiagnosticKind::Inconsistent,
        }
    }
}

impl fmt::Display for MmcifWriteErrorKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidBlockName(name) => write!(
                f,
                "Data block name {name:?} is invalid. Use letters, digits, \"_\", \"-\" and \".\"."
            ),
            Self::DuplicateBlockName(name) => {
                write!(f, "Data block name {name:?} is used twice.")
            }
            Self::CoordinatePrecisionTooLarge(precision) => write!(
                f,
                "Coordinate precision {precision} exceeds the maximum of {MAX_COORDINATE_PRECISION} decimal places."
            ),
            Self::MissingEntityClassification(molecule) => write!(
                f,
                "{} has no entity classification.",
                Capitalized(molecule)
            ),
            Self::DuplicateEntityClassification(molecule) => write!(
                f,
                "{} is classified more than once.",
                Capitalized(molecule)
            ),
            Self::ConflictingEntityClassifications {
                molecule,
                classifications,
            } => write!(
                f,
                "The entity of {molecule} covers instances classified as {}.",
                entity_kinds(classifications)
            ),
            Self::UnsupportedEntityClassification {
                molecule,
                classification,
            } => write!(
                f,
                "{} has unsupported entity type {classification:?}.",
                Capitalized(molecule)
            ),
            Self::UnresolvedCanonicalEntityClassification {
                molecule,
                classification,
            } => write!(
                f,
                "The {} class of {molecule} does not determine one entity type.",
                class_name(*classification)
            ),
            Self::ConflictingAsymEntityIds {
                asym_id,
                entity_ids,
            } => write!(
                f,
                "Structural instance {asym_id:?} has several entity IDs: {}.",
                quoted_list(entity_ids)
            ),
            Self::ConflictingAsymEntityClassifications {
                asym_id,
                classifications,
            } => write!(
                f,
                "Structural instance {asym_id:?} has several entity classifications: {}.",
                entity_kinds(classifications)
            ),
            Self::ConflictingSourceEntityClassifications {
                entity_id,
                classifications,
            } => write!(
                f,
                "Source entity {entity_id:?} has several classifications: {}.",
                entity_kinds(classifications)
            ),
            Self::UnknownClassifiedMolecule(molecule) => write!(
                f,
                "The entity classifications name {molecule}. The structure has no such instance."
            ),
            Self::MissingAtomSite(atom) => {
                write!(f, "{} has no atom site.", Capitalized(atom))
            }
            Self::DuplicateAtomSite(atom) => {
                write!(f, "{} is in more than one atom site.", Capitalized(atom))
            }
            Self::InconsistentAtomSite { atom, field } => write!(
                f,
                "The {field} of {atom} differs from the rest of its residue or chain."
            ),
            Self::DuplicateAtomIdentity(atom) => write!(
                f,
                "{} repeats the identity of another atom of its residue.",
                Capitalized(atom)
            ),
            Self::DuplicateAtomProvenance(atom) => write!(
                f,
                "The provenance has two source records of {atom}."
            ),
            Self::UnknownAtomProvenance(atom) => write!(
                f,
                "The provenance has a source record of {atom}. The structure has no such atom."
            ),
            Self::UnsupportedAtomField { atom, field } => write!(
                f,
                "The {field} of {atom} {} no mmCIF representation.",
                field.verb()
            ),
            Self::FormalChargeOutOfRange { atom, charge } => write!(
                f,
                "{} has formal charge {charge}, outside mmCIF's range of -8 to 8.",
                Capitalized(atom)
            ),
            Self::UnsupportedStereo(molecule) => write!(
                f,
                "The stereochemistry of {molecule} has no mmCIF representation."
            ),
            Self::UnsupportedBondOrder { bond, order } => write!(
                f,
                "The {} order of {bond} has no mmCIF representation.",
                bond_order_name(*order)
            ),
            Self::ChargeNotReadBack { atom, charge, read } => write!(
                f,
                "{} has charge {}. An mmCIF reader gives it {}.",
                Capitalized(atom),
                Signed(*charge),
                Signed(*read)
            ),
            Self::DictionaryBondMissing {
                atoms: [left, right],
            } => write!(
                f,
                "{} and {right} are not bonded, but the component dictionary bonds them.",
                Capitalized(left)
            ),
            Self::InferredBond {
                atoms: [left, right],
            } => write!(
                f,
                "{} and {right} are not bonded, but a reader bonds them from their distance.",
                Capitalized(left)
            ),
            Self::AmbiguousConnectionSelector(atom) => write!(
                f,
                "{} has no unique _struct_conn selector.",
                Capitalized(atom)
            ),
            Self::UnsupportedTextValue { item } => {
                write!(f, "A value of {item} does not fit one mmCIF token.")
            }
            Self::ProvenanceCountMismatch(error) => error.fmt(f),
            Self::IncompatibleGeometry { geometry, category } => write!(
                f,
                "Geometry {geometry} has a different {category} from the first geometry."
            ),
            Self::UnrepresentableCell { reason } => reason.fmt(f),
            Self::EmptyStructureSet => f.write_str("The structure set has no geometries."),
            Self::GeometriesNotInMemory => f.write_str("The structure set needs its geometries in memory."),
            Self::UnrepresentableGeometry { geometry, field } => {
                f.write_str(&unrepresentable_state("mmCIF", *field, Some(*geometry)))
            }
        }
    }
}

/// Names entity kinds in a sentence, such as `polymer and water`.
fn entity_kinds(kinds: &[EntityKind]) -> String {
    let names = kinds
        .iter()
        .map(|kind| match kind {
            EntityKind::Polymer => "polymer".to_owned(),
            EntityKind::Branched => "branched".to_owned(),
            EntityKind::NonPolymer => "non-polymer".to_owned(),
            EntityKind::Water => "water".to_owned(),
            EntityKind::Other(name) => format!("{name:?}"),
        })
        .collect::<Vec<_>>();
    and_list(&names)
}

/// Quotes values in a sentence, such as `"1" and "2"`.
fn quoted_list(values: &[String]) -> String {
    and_list(
        &values
            .iter()
            .map(|value| format!("{value:?}"))
            .collect::<Vec<_>>(),
    )
}

/// Joins items as `a`, `a and b`, or `a, b and c`.
fn and_list(items: &[String]) -> String {
    match items {
        [] => String::new(),
        [only] => only.clone(),
        [rest @ .., last] => format!("{} and {last}", rest.join(", ")),
    }
}

/// The name of a molecule class in a sentence.
fn class_name(class: MoleculeClass) -> &'static str {
    match class {
        MoleculeClass::Protein => "protein",
        MoleculeClass::Dna => "DNA",
        MoleculeClass::Rna => "RNA",
        MoleculeClass::Carbohydrate => "carbohydrate",
        MoleculeClass::Water => "water",
        MoleculeClass::Ion => "ion",
        MoleculeClass::SmallMolecule => "small-molecule",
        MoleculeClass::Other => "other",
    }
}

/// The part of an mmCIF block that its coordinate models share, named by
/// [`MmcifWriteErrorKind::IncompatibleGeometry`].
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MmcifSharedCategory {
    /// The `_entity` representation.
    Entities,
    /// The `_struct_asym` representation.
    StructuralAsymmetry,
    /// The `_struct_conn` and `_chem_comp_bond` representation.
    Connectivity,
    /// The `_atom_site` identity columns.
    AtomSites,
}

impl fmt::Display for MmcifSharedCategory {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Entities => "entity representation",
            Self::StructuralAsymmetry => "structural asymmetry representation",
            Self::Connectivity => "connectivity representation",
            Self::AtomSites => "atom-site representation",
        })
    }
}
