//! XYZ read options.

#[cfg(doc)]
use crate::TrajectoryIoErrorKind;
use kekule_core::diagnostics::UnsupportedContent;
use kekule_core::units::LengthUnit;

/// XYZ length-unit interpretation, and what happens to columns after the
/// coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct XyzReadOptions {
    /// The length unit of file coordinates; angstrom by default. Positions are
    /// converted to nm on publication.
    pub length_unit: LengthUnit,
    /// What happens to columns after the coordinates, such as extended XYZ
    /// per-atom properties, which Kekule does not read.
    /// [`UnsupportedContent::Reject`] by default: such a frame fails to read
    /// with [`TrajectoryIoErrorKind::UnsupportedVariant`].
    /// [`UnsupportedContent::Report`] omits them, and an indexed reader's
    /// open report counts the frames that have them
    /// ([`TrajectoryOpenNote::XyzExtraColumns`]).
    ///
    /// [`TrajectoryOpenNote::XyzExtraColumns`]: super::super::TrajectoryOpenNote::XyzExtraColumns
    pub extra_columns: UnsupportedContent,
}

impl Default for XyzReadOptions {
    fn default() -> Self {
        Self {
            length_unit: LengthUnit::Angstrom,
            extra_columns: UnsupportedContent::Reject,
        }
    }
}
