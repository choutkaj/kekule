//! Sparse coordinates staged while a format graph is built.

use kekule_chem::stereo::marks::AtomPositionSource;
use kekule_core::diagnostics::{CapacityExceeded, Countable, EditError, EditErrorKind};
use kekule_core::math::Point3;
use kekule_core::structure::Positions;
use kekule_core::topology::{AtomIndex, Topology};
use kekule_core::units::LengthUnit;

/// Sparse atom-local coordinates used only while a format graph is staged,
/// in the length unit of their source.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct StagedCoordinates {
    positions: Vec<Option<Point3>>,
    unit: LengthUnit,
}

impl StagedCoordinates {
    pub(crate) fn with_atom_capacity(
        atom_capacity: usize,
        unit: LengthUnit,
    ) -> Result<Self, EditError> {
        let mut positions = Vec::new();
        positions
            .try_reserve_exact(atom_capacity)
            .map_err(|_| capacity_overflow())?;
        positions.resize(atom_capacity, None);
        Ok(Self { positions, unit })
    }

    /// Stages `point`, in [`Self::unit`], as the position of `atom`.
    pub(crate) fn set_position(&mut self, atom: AtomIndex, point: Point3) -> Result<(), EditError> {
        if !point.is_finite() {
            return Err(non_finite_position(atom));
        }
        let required_len = atom.index().checked_add(1).ok_or_else(capacity_overflow)?;
        if self.positions.len() < required_len {
            self.positions
                .try_reserve(required_len - self.positions.len())
                .map_err(|_| capacity_overflow())?;
            self.positions.resize(required_len, None);
        }
        self.positions[atom.index()] = Some(point);
        Ok(())
    }

    /// The staged position of `atom`, in [`Self::unit`].
    pub(crate) fn position(&self, atom: AtomIndex) -> Option<Point3> {
        self.position_value(atom)
    }

    /// The staged positions of every atom of `topology`, in atom order.
    pub(crate) fn to_positions(&self, topology: &Topology) -> Result<Positions, EditError> {
        let values = topology
            .atom_indices()
            .map(|atom| {
                self.position_value(atom)
                    .ok_or_else(|| missing_position(atom))
            })
            .collect::<Result<Vec<_>, _>>()?;
        Positions::from_scaled(values, self.unit.nm_per_unit())
    }
}

impl AtomPositionSource for StagedCoordinates {
    fn position_value(&self, atom: AtomIndex) -> Option<Point3> {
        self.positions.get(atom.index()).copied().flatten()
    }
}

/// The staged coordinates cannot address another atom.
fn capacity_overflow() -> EditError {
    EditError::new(
        EditErrorKind::Capacity(CapacityExceeded::new(Countable::Atom)),
        "The coordinates exceed the addressable number of atoms.",
    )
}

/// `atom` has no staged position.
pub(crate) fn missing_position(atom: AtomIndex) -> EditError {
    EditError::new(
        EditErrorKind::MissingAtom(atom),
        format!("Atom {} has no position.", atom.index()),
    )
}

/// The position staged for `atom` is not finite.
fn non_finite_position(atom: AtomIndex) -> EditError {
    EditError::new(
        EditErrorKind::NonFinite {
            index: Some(atom.index()),
        },
        format!("The position of {atom} is not finite."),
    )
}
