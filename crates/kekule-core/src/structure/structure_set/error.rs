//! The messages of failed [`super::StructureSet`] operations.

use crate::diagnostics::{EditError, EditErrorKind};
use crate::topology::AtomIndex;

impl EditError {
    /// A constructor received no structures.
    #[doc(hidden)]
    pub fn empty_source() -> Self {
        Self::new(
            EditErrorKind::EmptySource,
            "There are no structures to collect.",
        )
    }

    /// A multi-topology set was given no topologies.
    pub(crate) fn no_topologies() -> Self {
        Self::new(
            EditErrorKind::EmptySource,
            "There are no topologies to collect.",
        )
    }

    /// The topology entering a multi-topology set at index `topology` has
    /// another number of atoms, or another element at `atom`.
    pub(crate) fn atom_mismatch(topology: usize, atom: Option<AtomIndex>) -> Self {
        let message = match atom {
            Some(atom) => {
                format!("Topology {topology} has another element at {atom} than topology 0.")
            }
            None => format!("Topology {topology} has another number of atoms than topology 0."),
        };
        Self::new(EditErrorKind::AtomMismatch { topology, atom }, message)
    }

    /// A geometry entering the set has an own property of another type than
    /// the same property of the other geometries.
    pub(crate) fn geometry_property_type_mismatch(key: &str, geometry: usize) -> Self {
        let message = format!(
            "The property {key:?} of geometry {geometry} has another type than in the other geometries."
        );
        Self::new(
            EditErrorKind::SetPropertyTypeMismatch {
                key: key.to_owned(),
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
