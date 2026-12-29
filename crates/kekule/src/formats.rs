//! What structure readers share: which format a file holds, and the options
//! and reports of the readers that interpret macromolecular sources.
//!
//! # Format detection
//!
//! [`detect_structure_format`] names the [`StructureFormat`] of a file or
//! of pasted text from its name and its first bytes, so a host picks the
//! format module that reads it. Trajectory files are told apart by
//! [`detect_trajectory_format`](crate::traj::io::detect_trajectory_format).
//!
//! ```
//! use kekule::formats::{detect_structure_format, StructureFormat};
//!
//! let text = "HEADER    HYDROLASE\nATOM      1  N   GLY A   1      0.000   0.000   0.000  1.00  0.00           N\n";
//! assert_eq!(detect_structure_format("", text.as_bytes()), Some(StructureFormat::Pdb));
//! assert_eq!(StructureFormat::Pdb.name(), "PDB");
//! ```
//!
//! # Interpretation options and reports
//!
//! The [`mmcif`](crate::mmcif) and [`pdb`](crate::pdb) readers interpret atom
//! sites, alternate locations, coordinate models, and connectivity through
//! one pipeline, so they take the same options and return the same reports,
//! and those live here, and only here:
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

pub use crate::io::{
    detect_structure_format, AltLocDecision, AltLocPolicy, AltLocPreference, AltLocResidue,
    AltLocSelection, AltLocSelectionReason, BondEvidence, BondProvenance, ConflictingSelector,
    ConnectivityOptions, EntityMetadataPolicy, ModelSelection, SourceResidueId,
    SourceResiduePosition, StructureFormat, StructureInterpretOptions, StructureInterpretation,
    StructureInterpretationReport, StructureSetInterpretOptions, StructureSetInterpretation,
    UnknownElementPolicy,
};
