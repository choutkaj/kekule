//! Stereo marks a source states on bonds (directional bonds, wedges, crossed
//! and drawn double bonds), decoded into stereo elements.
//!
//! [`stereo_from_marks`] reads a molecule and its marks and returns the
//! elements they state and the marks that state none; a reader adds the
//! elements to its draft.
mod decode;

pub(crate) use decode::could_not_create_stereo_element;
#[doc(hidden)]
pub use decode::{
    allene_end_substituents, has_specified_double_bond_stereo, keeps_source_stereo,
    molfile_double_bond_geometry_marks, source_tetrahedral_carriers,
};
pub use decode::{
    stereo_from_marks, BondMark, BondMarkKind, MarkIssue, MarkWarning, MarkedStereo,
    UnrepresentableStereoReason,
};

/// Positions of a molecule's atoms, looked up by atom index, some perhaps
/// missing: the coordinates a source states, which
/// [`stereo_from_marks`] reads
/// wedges against. Only directions matter, so any length unit serves.
///
/// Readers implement it for their staged source coordinates; a structure's
/// geometry is dense [`Positions`](kekule_core::structure::Positions).
pub trait AtomPositionSource {
    /// The position of `atom`, if the source states one.
    fn position_value(
        &self,
        atom: kekule_core::topology::AtomIndex,
    ) -> Option<kekule_core::math::Point3>;
}
