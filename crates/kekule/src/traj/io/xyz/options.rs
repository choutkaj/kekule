//! XYZ read options.

use crate::diagnostics::UnsupportedContent;
#[cfg(doc)]
use crate::traj::TrajectoryIoErrorKind;
use crate::units::LengthUnit;

/// XYZ length-unit interpretation, and what happens to columns after the
/// coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct XyzReadOptions {
    pub(super) length_unit: LengthUnit,
    pub(super) extra_columns: UnsupportedContent,
}

impl Default for XyzReadOptions {
    fn default() -> Self {
        Self {
            length_unit: LengthUnit::Angstrom,
            extra_columns: UnsupportedContent::Reject,
        }
    }
}

impl XyzReadOptions {
    /// Sets [`Self::length_unit`].
    #[must_use]
    pub const fn with_length_unit(mut self, length_unit: LengthUnit) -> Self {
        self.length_unit = length_unit;
        self
    }

    /// The length unit of file coordinates; angstrom by default. Positions are
    /// converted to nm on publication.
    pub const fn length_unit(&self) -> LengthUnit {
        self.length_unit
    }

    /// The factor that converts coordinates in [`Self::length_unit`] to nm.
    pub(super) const fn length_unit_scale(&self) -> f64 {
        self.length_unit.nm_per_unit()
    }

    /// Sets [`Self::extra_columns`].
    #[must_use]
    pub const fn with_extra_columns(mut self, extra_columns: UnsupportedContent) -> Self {
        self.extra_columns = extra_columns;
        self
    }

    /// What happens to columns after the coordinates, such as extended XYZ
    /// per-atom properties, which Kekule does not read.
    /// [`UnsupportedContent::Reject`] by default: such a frame fails to read
    /// with [`TrajectoryIoErrorKind::UnsupportedVariant`].
    /// [`UnsupportedContent::Report`] omits them, and an indexed reader's
    /// open report counts the frames that have them
    /// ([`TrajectoryOpenNote::XyzExtraColumns`]).
    ///
    /// [`TrajectoryOpenNote::XyzExtraColumns`]: super::super::TrajectoryOpenNote::XyzExtraColumns
    pub const fn extra_columns(&self) -> UnsupportedContent {
        self.extra_columns
    }
}
