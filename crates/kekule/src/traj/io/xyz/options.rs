//! XYZ read options.

use super::super::codec_context;
use super::FORMAT;
use crate::diagnostics::UnsupportedContent;
use crate::traj::trajectory::reason::Reason;
use crate::traj::{TrajectoryIoError, TrajectoryIoErrorKind, TrajectoryIoOperation};
use crate::units::{Unit, ANGSTROM, CANONICAL_LENGTH_UNIT};

/// Fails unless `unit` is a length.
pub(super) fn validate_length_unit(
    unit: Unit,
    source_label: &str,
) -> Result<(), TrajectoryIoError> {
    unit.conversion_factor_to(CANONICAL_LENGTH_UNIT)
        .map(|_| ())
        .map_err(|error| {
            codec_context(
                TrajectoryIoErrorKind::InconsistentMetadata,
                TrajectoryIoOperation::Open,
                Some(FORMAT),
                source_label,
                Reason::new("The XYZ length unit is not a length."),
            )
            .with_source(error)
        })
}

/// XYZ length-unit interpretation, and what happens to columns after the
/// coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct XyzReadOptions {
    pub(super) length_unit: Unit,
    pub(super) extra_columns: UnsupportedContent,
}

impl Default for XyzReadOptions {
    fn default() -> Self {
        Self {
            length_unit: ANGSTROM,
            extra_columns: UnsupportedContent::Reject,
        }
    }
}

impl XyzReadOptions {
    /// Sets [`Self::length_unit`].
    ///
    /// # Errors
    ///
    /// Returns [`TrajectoryIoErrorKind::InconsistentMetadata`] when
    /// `length_unit` is not a length.
    pub fn with_length_unit(mut self, length_unit: Unit) -> Result<Self, TrajectoryIoError> {
        validate_length_unit(length_unit, "XYZ reader options")?;
        self.length_unit = length_unit;
        Ok(self)
    }

    /// The length unit of file coordinates; angstrom by default. Positions are
    /// converted to nm on publication.
    pub const fn length_unit(&self) -> Unit {
        self.length_unit
    }

    /// The factor that converts coordinates in [`Self::length_unit`] to nm.
    pub(super) fn length_unit_scale(&self) -> f64 {
        self.length_unit
            .conversion_factor_to(CANONICAL_LENGTH_UNIT)
            .expect("the length unit was checked")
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
