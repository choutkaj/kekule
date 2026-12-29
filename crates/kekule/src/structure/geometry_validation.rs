//! Checks shared by the geometry owners: row indices, atom counts, and
//! property row counts.

use crate::diagnostics::{Countable, IndexOutOfRange, LengthMismatch};
use crate::structure::GeometryProperties;
use crate::topology::{AtomIndex, Topology};

use super::{DenseArrayError, StructureError};

/// The row of one dense atom index in an owner with `len` atoms.
pub(crate) fn atom_row(len: usize, atom: AtomIndex) -> Result<usize, StructureError> {
    let index = atom.index();
    if index >= len {
        return Err(StructureError::Positions(Box::new(
            DenseArrayError::IndexOutOfRange(IndexOutOfRange::new(Countable::Row, index, len)),
        )));
    }
    Ok(index)
}

/// Fails unless a geometry with `atoms` positions has one per atom of
/// `topology`.
pub(crate) fn check_atom_count(atoms: usize, topology: &Topology) -> Result<(), StructureError> {
    if atoms != topology.atom_count() {
        return Err(StructureError::Positions(Box::new(
            DenseArrayError::CountMismatch(LengthMismatch::new(
                Countable::Row,
                topology.atom_count(),
                atoms,
            )),
        )));
    }
    Ok(())
}

/// Checks that replacement properties keep the atom row count.
pub(crate) fn check_property_rows(
    atoms: usize,
    replacement: &GeometryProperties,
) -> Result<(), StructureError> {
    if replacement.atoms().len() != atoms {
        return Err(StructureError::Positions(Box::new(
            DenseArrayError::CountMismatch(LengthMismatch::new(
                Countable::Row,
                atoms,
                replacement.atoms().len(),
            )),
        )));
    }
    Ok(())
}
