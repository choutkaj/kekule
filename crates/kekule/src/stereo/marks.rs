//! Stereo marks a source states on bonds (directional bonds, wedges, crossed
//! and drawn double bonds), decoded into stereo elements.
//!
//! [`stereo_from_marks`] reads a molecule and its marks and returns the
//! elements they state and the marks that state none; a reader adds the
//! elements to its draft.
mod decode;

pub use crate::stereo::cleanup::AtomPositionSource;
pub(crate) use decode::could_not_create_stereo_element;
pub(crate) use decode::{
    allene_end_substituents, has_specified_double_bond_stereo, keeps_source_stereo,
    molfile_double_bond_geometry_marks, source_tetrahedral_carriers,
};
pub use decode::{
    stereo_from_marks, BondMark, BondMarkKind, MarkIssue, MarkWarning, MarkedStereo,
    UnrepresentableStereoReason,
};
