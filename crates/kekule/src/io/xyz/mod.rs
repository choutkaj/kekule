//! XYZ: reading one frame with inferred bonds, multi-frame structure sets,
//! and writing.

pub(crate) mod atom_line;
mod document;
pub(crate) mod entry_points;
pub(crate) mod frame;
pub(crate) mod interpret;
pub(crate) mod write;

pub(crate) use document::{parse_xyz_reader, parse_xyz_str};
pub use document::{XyzAtom, XyzDocument, XyzFrame, XyzFrames, XyzParseOptions};
pub use interpret::{
    XyzFrameSelection, XyzInferredBond, XyzInterpretationReport, XyzRead, XyzReadOptions,
    XyzStructureSetInterpretOptions, XyzStructureSetInterpretation, DEFAULT_XYZ_MAX_ATOM_CONTACTS,
};
pub use write::{XyzFrameWriter, XyzSource, XyzWriteOptions};
