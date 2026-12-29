//! A codec's decoded frame state as a [`Geometry`].

use crate::diagnostics::{Countable, LengthMismatch};
use crate::math::{PeriodicCell, Point3, Vector3};
use crate::properties::OwnerProperties;
use crate::structure::GeometryProperties;
use crate::structure::{DenseArrayError, Forces, Positions, StructureError, Velocities};
use crate::topology::Topology;

use crate::structure::{Geometry, GeometryData};

/// The state of a frame a codec decoded: positions in the unit it decoded
/// them in, cell, velocities in nm/ps, forces in kJ/(mol·nm), and frame
/// properties.
pub(crate) struct DecodedGeometry {
    pub(crate) positions: Vec<Point3>,
    /// The factor that converts `positions` to nm.
    pub(crate) position_scale: f64,
    pub(crate) cell: Option<PeriodicCell>,
    pub(crate) velocities: Option<Vec<Vector3>>,
    pub(crate) forces: Option<Vec<Vector3>>,
    pub(crate) owner: Option<OwnerProperties>,
}

impl DecodedGeometry {
    /// The decoded frame of `topology`'s atoms as a geometry, keeping the
    /// decoded arrays and converting positions to nm in place.
    pub(crate) fn into_geometry(self, topology: &Topology) -> Result<Geometry, StructureError> {
        let frame = self;
        let atoms = topology.atom_count();
        let count = |actual: usize| {
            if actual == atoms {
                Ok(())
            } else {
                Err(StructureError::Positions(Box::new(
                    DenseArrayError::CountMismatch(LengthMismatch::new(
                        Countable::Row,
                        atoms,
                        actual,
                    )),
                )))
            }
        };
        count(frame.positions.len())?;
        let positions = Positions::from_scaled(frame.positions, frame.position_scale)?;
        let velocities = frame
            .velocities
            .map(|values| {
                count(values.len())?;
                Ok::<_, StructureError>(Velocities::new(values)?)
            })
            .transpose()?;
        let forces = frame
            .forces
            .map(|values| {
                count(values.len())?;
                Ok::<_, StructureError>(Forces::new(values)?)
            })
            .transpose()?;
        let mut properties = GeometryProperties::new(atoms);
        properties.bind_bond_rows(topology.bond_count());
        if let Some(owner) = frame.owner {
            *properties.owner_mut() = owner;
        }
        let mut data = GeometryData::from_frame_state(positions, frame.cell, properties);
        data.velocities = velocities;
        data.forces = forces;
        Ok(Geometry::from_data(data))
    }
}
