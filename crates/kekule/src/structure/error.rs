//! The messages of structures and geometries that cannot be built, edited or
//! validated. [`Structure`](super::Structure) and
//! [`Geometry`](super::Geometry) fail with an
//! [`EditError`](crate::diagnostics::EditError).

use crate::diagnostics::{EditError, EditErrorKind, GeometryError};
use crate::topology::AtomIndex;

impl EditError {
    /// The atom is not part of the structure's topology.
    pub(crate) fn atom_not_in_structure(atom: AtomIndex) -> Self {
        Self::new(
            EditErrorKind::MissingAtom(atom),
            format!("Atom {} is not in the structure's topology.", atom.index()),
        )
    }

    /// Atoms were added to a geometry whose velocities or forces have no
    /// values for them.
    pub(crate) fn added_atom_dynamics(added: usize) -> Self {
        Self::new(
            EditErrorKind::AddedAtomDynamics { added },
            format!(
                "The geometry has velocities or forces, which the {added} added atoms lack. Remove them before adding atoms."
            ),
        )
    }

    /// An appended structure's periodic cell differs from the cell of the
    /// parts before it; `source` is its position among the appended ones.
    pub(crate) fn incompatible_append_cell(source: usize) -> Self {
        Self::new(
            EditErrorKind::IncompatibleAppendCell { source },
            format!(
                "Appended structure {source} has another periodic cell than the structure it joins. Give both the same cell before appending."
            ),
        )
    }

    /// Some appended parts with atoms have velocities or forces and others
    /// lack them.
    pub(crate) fn mixed_append_dynamics() -> Self {
        Self::new(
            EditErrorKind::MixedAppendDynamics,
            "Some appended structures have velocities or forces and others lack them. Remove them from every structure or give them to every one before appending.",
        )
    }

    /// A geometry's time is not finite.
    pub(crate) fn non_finite_time() -> Self {
        Self::new(
            EditErrorKind::NonFinite { index: None },
            "The time is not finite.",
        )
    }

    /// The periodic cell is invalid. The error writes the cell error's text,
    /// keeps its kind, and returns its cause.
    pub(crate) fn cell(error: GeometryError) -> Self {
        Self::new(EditErrorKind::Cell(error.kind().clone()), error.to_string())
            .with_shared_source(error.shared_source())
    }
}

#[cfg(test)]
mod tests;
