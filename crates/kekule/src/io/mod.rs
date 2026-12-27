//! Format parsing, interpretation, and writing. Items are published through
//! the format modules of the crate root (`smiles`, `molfile`, `sdf`, `mmcif`,
//! `pdb`, `xyz`, `components`, `macromolecular`, `formats`); this module only
//! organizes them.
//!
//! Each format has one directory holding its parser, document types,
//! interpretation, writer, and entry points. Plumbing shared by several
//! formats stays at this level.

mod component_interpretation;
mod definition_reuse;
mod detect;
mod lines;
mod macromolecular;
pub(crate) mod mmcif;
pub(crate) mod molfile;
pub(crate) mod native;
mod normalization;
pub(crate) mod pdb;
pub(crate) mod sdf;
pub(crate) mod smiles;
mod source_stereo;
mod staged_coordinates;
pub(crate) mod write_policy;
pub(crate) mod xyz;

pub use component_interpretation::{
    ComponentCoordinatePreference, ComponentInterpretIssue, ComponentInterpretOptions,
    ComponentInterpretation, ComponentInterpretationReport,
};
pub use detect::{detect_structure_format, StructureFormat};
pub use macromolecular::{
    AltLocDecision, AltLocPolicy, AltLocPreference, AltLocResidue, AltLocSelection,
    AltLocSelectionReason, Assembly, AssemblyBond, AssemblyCopy, AssemblyCorrespondence,
    AssemblyCut, AssemblyError, AssemblyGenerator, AssemblyOmissionReason, AssemblyOperation,
    AssemblyReport, AssemblyStereoLoss, AssemblyStructure, AtomProvenance, BondEvidence,
    BondProvenance, CellOmissionReason, ConflictingSelector, ConnectionResolutionReason,
    ConnectivityOptions, CoordinationProvenance, CrystalIssue, EntityKind, EntityMetadataPolicy,
    EntityMonomer, EntityPolymerType, InstanceProvenance, ModelSelection, NumberField,
    PolymerEntity, PolymerEntityInstance, ResidueAlternativeReason, SequencePosition,
    SequenceSource, SourceResidueId, SourceResiduePosition, SourcedStructure,
    SourcedStructureError, SourcedStructureSet, StructureInterpretIssue, StructureInterpretOptions,
    StructureInterpretation, StructureInterpretationReport, StructureProvenance,
    StructureSetInterpretOptions, StructureSetInterpretation, SymmetryLink, UnknownElementPolicy,
};
pub(crate) use mmcif::{write_mmcif, write_mmcif_to};
pub use mmcif::{
    MmcifBlockSource, MmcifEntityClassifications, MmcifSharedCategory, MmcifWriteErrorKind,
    MmcifWriteOptions,
};
pub(crate) use molfile::{
    parse_molfile_document, parse_molfile_reader, write_molfile, write_molfile_to,
};
pub use molfile::{
    MolfileAtomMapping, MolfileBondMapping, MolfileDocument, MolfileInterpretIssue,
    MolfileInterpretOptions, MolfileInterpretation, MolfileInterpretationReport,
    MolfileParseOptions, MolfileSource, MolfileUnsupported, MolfileUnsupportedContent,
    MolfileVersion, MolfileWriteOptions, MolfileWriteVersion,
};
pub(crate) use native::{inspect_native, read_native, write_native, write_native_to};
pub use native::{
    NativeChunkSummary, NativeInspection, NativeInspectionEnd, NativeKind, NativeObject,
    NativeReadErrorKind, NativeReadOptions, NativeSource, NativeWriteOptions,
    DEFAULT_NATIVE_MAX_ATOMS, DEFAULT_NATIVE_MAX_BONDS, DEFAULT_NATIVE_MAX_INPUT_BYTES,
    DEFAULT_NATIVE_MAX_ITEMS, DEFAULT_NATIVE_MAX_STRING_BYTES, NATIVE_FILE_EXTENSION,
    NATIVE_FORMAT_OLDEST, NATIVE_FORMAT_VERSION,
};
pub use normalization::UnrepresentableStereoReason;
pub(crate) use normalization::{
    canonicalize_molecule_for_publication, localize_source_aromatic_bonds, NormalizationError,
    NormalizationWarning,
};
#[cfg(test)]
pub(crate) use normalization::{
    NormalizationReport, SourceStereoNormalizationError, SourceStereoNormalizationIssue,
};
pub(crate) use pdb::{
    parse_pdb_reader, parse_pdb_str, write_pdb, write_pdb_to, PdbAtom, PdbAtomKind, PdbConect,
    PdbPartner,
};
pub use pdb::{
    PdbChainIdPolicy, PdbDocument, PdbParseOptions, PdbSource, PdbWriteErrorKind, PdbWriteOptions,
};
pub(crate) use sdf::{
    parse_sdf_document, parse_sdf_reader, sdf_structure_set, write_sdf, write_sdf_to,
};
pub use sdf::{
    SdfDataField, SdfDocument, SdfParseOptions, SdfRecord, SdfRecordInterpretation,
    SdfRecordInterpretationReport, SdfRecordSource, SdfRecords, SdfWriteOptions,
    SDF_COORDINATE_FIELD, SDF_COORDINATE_UNIT_FIELD, SDF_STEP_FIELD,
};
pub use smiles::{
    SmilesAtomMapping, SmilesBondMapping, SmilesComponentInterpretation, SmilesDocument,
    SmilesInterpretOptions, SmilesInterpretation, SmilesInterpretationReport, SmilesParseOptions,
    SmilesRecords,
};
pub(crate) use source_stereo::{
    has_specified_double_bond_stereo, molfile_double_bond_geometry_marks, normalize_source_stereo,
    project_molfile_stereo_bond_marks, remove_nonstereogenic_source_stereo,
    remove_unkept_source_stereo, source_tetrahedral_carriers, SourceStereoBondMark,
    SourceStereoBondMarkKind,
};
pub(crate) use xyz::{parse_xyz_reader, parse_xyz_str};
pub use xyz::{
    XyzAtom, XyzDocument, XyzFrame, XyzFrameSelection, XyzFrames, XyzInferredBond,
    XyzInterpretIssue, XyzInterpretOptions, XyzInterpretation, XyzInterpretationReport,
    XyzParseOptions, XyzSource, XyzStructureSetInterpretOptions, XyzStructureSetInterpretation,
    XyzWriteOptions, DEFAULT_XYZ_MAX_ATOM_CONTACTS,
};
