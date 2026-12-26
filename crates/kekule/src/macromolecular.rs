//! Interpretation types shared by the macromolecular structure formats.
//!
//! Macromolecular formats interpret atom sites, alternate locations, coordinate
//! models, and connectivity through one pipeline. Its options, reports, issues,
//! and source provenance live here, and only here; the format modules [`mmcif`](crate::mmcif)
//! and [`pdb`](crate::pdb) take and return them.

pub use crate::diagnostics::vocabulary::EntityKind;
pub use crate::io::{
    AltLocDecision, AltLocPolicy, AltLocPreference, AltLocResidue, AltLocSelection,
    AltLocSelectionReason, Assembly, AssemblyBond, AssemblyCopy, AssemblyCorrespondence,
    AssemblyCut, AssemblyError, AssemblyGenerator, AssemblyOmissionReason, AssemblyOperation,
    AssemblyReport, AssemblyStereoLoss, AssemblyStructure, AtomProvenance, BondEvidence,
    BondProvenance, CellOmissionReason, ConflictingSelector, ConnectionResolutionReason,
    ConnectivityOptions, CoordinationProvenance, CrystalIssue, EntityMetadataPolicy, EntityMonomer,
    EntityPolymerType, InstanceProvenance, ModelSelection, NumberField, PolymerEntity,
    PolymerEntityInstance, ResidueAlternativeReason, SequencePosition, SequenceSource,
    SourceResidueId, SourceResiduePosition, SourcedStructure, SourcedStructureError,
    SourcedStructureSet, StructureInterpretIssue, StructureInterpretOptions,
    StructureInterpretation, StructureInterpretationReport, StructureProvenance,
    StructureSetInterpretOptions, StructureSetInterpretation, SymmetryLink, UnknownElementPolicy,
};
