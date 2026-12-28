//! Interpretation types shared by the macromolecular structure formats.
//!
//! Macromolecular formats interpret atom sites, alternate locations, coordinate
//! models, and connectivity through one pipeline. Its options and reports
//! live here, and only here; the format modules [`mmcif`](crate::mmcif)
//! and [`pdb`](crate::pdb) take and return them. What the source states
//! beyond the structure is its [`provenance`](crate::provenance).

pub use crate::io::{
    AltLocDecision, AltLocPolicy, AltLocPreference, AltLocResidue, AltLocSelection,
    AltLocSelectionReason, BondEvidence, BondProvenance, ConflictingSelector, ConnectivityOptions,
    EntityMetadataPolicy, ModelSelection, SourceResidueId, SourceResiduePosition,
    StructureInterpretOptions, StructureInterpretation, StructureInterpretationReport,
    StructureSetInterpretOptions, StructureSetInterpretation, UnknownElementPolicy,
};
