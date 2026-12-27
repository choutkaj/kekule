//! Interpretation types shared by the macromolecular structure formats.
//!
//! Macromolecular formats interpret atom sites, alternate locations, coordinate
//! models, and connectivity through one pipeline. Its options, reports, issues,
//! and source provenance live here, and only here; the format modules [`mmcif`](crate::mmcif)
//! and [`pdb`](crate::pdb) take and return them.

pub use crate::io::{
    AltLocDecision, AltLocPolicy, AltLocPreference, AltLocResidue, AltLocSelection,
    AltLocSelectionReason, Assembly, AssemblyBond, AssemblyCopy, AssemblyCorrespondence,
    AssemblyCut, AssemblyError, AssemblyGenerator, AssemblyOperation, AssemblyReport,
    AssemblyStereoLoss, AssemblyStructure, AtomProvenance, BondEvidence, BondProvenance,
    ConflictingSelector, ConnectivityOptions, CoordinationProvenance, EntityKind,
    EntityMetadataPolicy, EntityMonomer, EntityPolymerType, InstanceProvenance, ModelSelection,
    PolymerEntity, PolymerEntityInstance, SequencePosition, SequenceSource, SourceResidueId,
    SourceResiduePosition, SourcedStructure, SourcedStructureError, SourcedStructureSet,
    StructureInterpretOptions, StructureInterpretation, StructureInterpretationReport,
    StructureProvenance, StructureSetInterpretOptions, StructureSetInterpretation, SymmetryLink,
    UnknownElementPolicy,
};
