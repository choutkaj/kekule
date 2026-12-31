//! The messages of failed [`super::StructureSet`] operations.

use crate::diagnostics::{EditError, EditErrorKind};
use crate::properties::PropertyKey;

impl EditError {
    /// A constructor received no structures.
    #[doc(hidden)]
    pub fn empty_source() -> Self {
        Self::new(
            EditErrorKind::EmptySource,
            "There are no structures to collect.",
        )
    }

    /// A geometry entering the set has an own property of another type or
    /// unit than the same property of the other geometries.
    pub(crate) fn geometry_property_type_mismatch(key: PropertyKey, geometry: usize) -> Self {
        let message = format!(
            "The property \"{key}\" of geometry {geometry} has another type or unit than in the other geometries."
        );
        Self::new(
            EditErrorKind::SetPropertyTypeMismatch {
                key,
                geometry: Some(geometry),
            },
            message,
        )
    }

    /// A geometry's structural state is invalid for the set; `cause` says
    /// why.
    pub(crate) fn invalid_geometry(cause: EditError) -> Self {
        Self::new(EditErrorKind::InvalidGeometry, "A geometry is invalid.").with_source(cause)
    }

    /// Projecting the set's topology onto a selection failed with `cause`.
    pub(crate) fn subset(cause: EditError) -> Self {
        Self::new(EditErrorKind::Subset, "Cannot subset the structure set.").with_source(cause)
    }
}
