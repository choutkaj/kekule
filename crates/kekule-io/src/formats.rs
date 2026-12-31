//! What structure readers share: the options and reports of the readers that
//! interpret macromolecular sources. Format detection, which knows the native
//! format too, is `kekule-native`'s (`kekule::formats::detect_structure_format`).
//!
//! # Interpretation options and reports
//!
//! The [`mmcif`](crate::mmcif) and [`pdb`](crate::pdb) readers interpret atom
//! sites, alternate locations, coordinate models, and connectivity through
//! one pipeline, so they take the same options and return the same reports:
//!
//! - [`StructureInterpretOptions`] and [`StructureSetInterpretOptions`] select
//!   a coordinate model ([`ModelSelection`]) or a set of them, and say how
//!   alternate locations ([`AltLocPolicy`], [`AltLocSelection`], which names
//!   residues by their [`SourceResidueId`]), connectivity
//!   ([`ConnectivityOptions`]), unknown elements ([`UnknownElementPolicy`]),
//!   and missing entity records ([`EntityMetadataPolicy`]) are read.
//! - [`StructureInterpretation`] and [`StructureSetInterpretation`] hold what
//!   was read and a [`StructureInterpretationReport`]: the alternate location
//!   chosen for each residue ([`AltLocDecision`]) and where each bond came
//!   from ([`BondProvenance`], [`BondEvidence`]).
//!
//! What the source states beyond the structure, such as its crystal and
//! assemblies, is its [`provenance`](crate::provenance).

pub(crate) mod macromolecular;
pub(crate) mod residue_bonds;
pub(crate) mod staged_coordinates;
pub(crate) mod write_policy;

pub use macromolecular::{
    AltLocDecision, AltLocPolicy, AltLocPreference, AltLocResidue, AltLocSelection,
    AltLocSelectionReason, BondEvidence, BondProvenance, ConflictingSelector, ConnectivityOptions,
    CoordinationReading, EntityMetadataPolicy, ModelSelection, SourceResidueId,
    SourceResiduePosition, StructureInterpretOptions, StructureInterpretation,
    StructureInterpretationReport, StructureSetInterpretOptions, StructureSetInterpretation,
    UnknownElementPolicy,
};
