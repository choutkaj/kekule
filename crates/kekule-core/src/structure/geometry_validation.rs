//! Checks shared by the geometry owners: row indices, atom counts, and
//! property row counts.

use crate::diagnostics::{Countable, EditError, IndexOutOfRange, LengthMismatch};
use crate::structure::GeometryProperties;
use crate::topology::{AtomIndex, Topology};

/// The row of one dense atom index in an owner with `len` atoms.
pub(crate) fn atom_row(len: usize, atom: AtomIndex) -> Result<usize, EditError> {
    let index = atom.index();
    if index >= len {
        return Err(EditError::index_out_of_range(IndexOutOfRange::new(
            Countable::Row,
            index,
            len,
        )));
    }
    Ok(index)
}

/// Fails unless a geometry with `atoms` positions has one per atom of
/// `topology`.
pub(crate) fn check_atom_count(atoms: usize, topology: &Topology) -> Result<(), EditError> {
    if atoms != topology.atom_count() {
        return Err(EditError::length_mismatch(LengthMismatch::new(
            Countable::Row,
            topology.atom_count(),
            atoms,
        )));
    }
    Ok(())
}

/// Checks that replacement properties keep the atom row count.
pub(crate) fn check_property_rows(
    atoms: usize,
    replacement: &GeometryProperties,
) -> Result<(), EditError> {
    if replacement.atoms().len() != atoms {
        return Err(EditError::length_mismatch(LengthMismatch::new(
            Countable::Row,
            atoms,
            replacement.atoms().len(),
        )));
    }
    Ok(())
}
