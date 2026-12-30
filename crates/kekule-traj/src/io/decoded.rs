//! A codec's decoded frame state as a [`Geometry`].

use kekule::diagnostics::EditError;
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::properties::OwnerProperties;
use kekule::structure::{Geometry, GeometryBuilder};
use kekule::topology::Topology;
use kekule::units::LengthUnit;

/// The state of a frame a codec decoded: positions in the unit it decoded
/// them in, cell, velocities in nm/ps, forces in kJ/(mol·nm), and frame
/// properties.
pub(crate) struct DecodedGeometry {
    pub(crate) positions: Vec<Point3>,
    /// The unit of `positions`.
    pub(crate) length_unit: LengthUnit,
    pub(crate) cell: Option<PeriodicCell>,
    pub(crate) velocities: Option<Vec<Vector3>>,
    pub(crate) forces: Option<Vec<Vector3>>,
    pub(crate) owner: Option<OwnerProperties>,
}

impl DecodedGeometry {
    /// The decoded frame of `topology`'s atoms as a geometry, moving the
    /// decoded arrays into it and converting positions to nm in place.
    pub(crate) fn into_geometry(self, topology: &Topology) -> Result<Geometry, EditError> {
        let mut builder = GeometryBuilder::new(self.positions).with_length_unit(self.length_unit);
        if let Some(cell) = self.cell {
            builder = builder.with_cell(cell);
        }
        if let Some(velocities) = self.velocities {
            builder = builder.with_velocities(velocities);
        }
        if let Some(forces) = self.forces {
            builder = builder.with_forces(forces);
        }
        if let Some(owner) = self.owner {
            builder = builder.with_owner_properties(owner);
        }
        builder.build(topology)
    }
}
