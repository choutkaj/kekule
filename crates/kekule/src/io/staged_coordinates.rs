//! Sparse coordinates staged while a format graph is built.

use std::fmt;

use crate::algorithms::AtomPositionSource;
use crate::math::Point3;
use crate::structure::{DenseArrayError, Positions};
use crate::topology::{AtomIndex, Topology};
use crate::units::LengthUnit;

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
    ) -> Result<Self, StagedCoordinateError> {
        let mut positions = Vec::new();
        positions
            .try_reserve_exact(atom_capacity)
            .map_err(|_| StagedCoordinateError::CapacityOverflow)?;
        positions.resize(atom_capacity, None);
        Ok(Self { positions, unit })
    }

    pub(crate) const fn unit(&self) -> LengthUnit {
        self.unit
    }

    /// Stages `point`, in [`Self::unit`], as the position of `atom`.
    pub(crate) fn set_position(
        &mut self,
        atom: AtomIndex,
        point: Point3,
    ) -> Result<(), StagedCoordinateError> {
        if !point.is_finite() {
            return Err(StagedCoordinateError::NonFinitePosition { atom });
        }
        let required_len = atom
            .index()
            .checked_add(1)
            .ok_or(StagedCoordinateError::CapacityOverflow)?;
        if self.positions.len() < required_len {
            self.positions
                .try_reserve(required_len - self.positions.len())
                .map_err(|_| StagedCoordinateError::CapacityOverflow)?;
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
    pub(crate) fn to_positions(
        &self,
        topology: &Topology,
    ) -> Result<Positions, StagedCoordinateError> {
        let values = topology
            .atom_ids()
            .map(|atom| {
                self.position_value(atom)
                    .ok_or(StagedCoordinateError::MissingPosition { atom })
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Positions::from_scaled(values, self.unit.nm_per_unit())?)
    }
}

impl AtomPositionSource for StagedCoordinates {
    fn position_value(&self, atom: AtomIndex) -> Option<Point3> {
        self.positions.get(atom.index()).copied().flatten()
    }
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) enum StagedCoordinateError {
    CapacityOverflow,
    MissingPosition { atom: AtomIndex },
    NonFinitePosition { atom: AtomIndex },
    Position(DenseArrayError),
}

impl fmt::Display for StagedCoordinateError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        use crate::diagnostics::Capitalized;
        match self {
            Self::CapacityOverflow => {
                formatter.write_str("The coordinates exceed the addressable number of atoms.")
            }
            Self::MissingPosition { atom } => {
                write!(formatter, "{} has no position.", Capitalized(atom))
            }
            Self::NonFinitePosition { atom } => {
                write!(formatter, "The position of {atom} is not finite.")
            }
            Self::Position(error) => error.fmt(formatter),
        }
    }
}

impl std::error::Error for StagedCoordinateError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Position(error) => error.source(),
            _ => None,
        }
    }
}

impl From<DenseArrayError> for StagedCoordinateError {
    fn from(error: DenseArrayError) -> Self {
        Self::Position(error)
    }
}
