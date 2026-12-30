//! XYZ: frame parsing and interpretation with inferred bonds.

pub(crate) mod atom_line;
mod document;
pub(crate) mod entry_points;
pub(crate) mod frame;
mod interpret;
pub(crate) mod write;

pub(crate) use document::{parse_xyz_reader, parse_xyz_str};
pub use document::{XyzAtom, XyzDocument, XyzFrame, XyzFrames, XyzParseOptions};
pub use interpret::{
    XyzFrameSelection, XyzInferredBond, XyzInterpretOptions, XyzInterpretation,
    XyzInterpretationReport, XyzStructureSetInterpretOptions, XyzStructureSetInterpretation,
    DEFAULT_XYZ_MAX_ATOM_CONTACTS,
};
pub use write::{topology_omissions, write_frame, XyzSource, XyzWriteOptions};
