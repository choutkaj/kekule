//! Building a geometry from borrowed frame state, or refilling one in place:
//! [`GeometryBuilder`].

use crate::diagnostics::{Countable, LengthMismatch};
use crate::math::{PeriodicCell, Point3, Vector3};
use crate::properties::OwnerProperties;
use crate::topology::Topology;
use crate::units::{LengthUnit, Time};

use super::scalars::AtomScalars;
use super::{
    DenseArrayError, Forces, Geometry, GeometryPropertiesMut, Positions, StructureError, Velocities,
};

/// The complete state of one geometry, borrowed: positions, and optionally a
/// cell, velocities, forces, a time, an MD step, and the geometry's own
/// properties.
///
/// A reader that decodes a frame into its own buffers builds a geometry
/// from them with [`Self::build`], or refills a caller's geometry with
/// [`Self::fill`], which reuses the geometry's allocations, so streaming
/// frames allocates nothing once the buffers have grown. Both check every
/// value first. A state the builder is not given, such as occupancies, is
/// absent from the result.
///
/// ```
/// use kekule::math::Point3;
/// use kekule::smiles;
/// use kekule::structure::{Geometry, GeometryBuilder};
/// use kekule::units::{LengthUnit, Time};
///
/// let topology = smiles::to_topology("O")?;
/// // A frame decoded in ångström.
/// let decoded = [Point3::new(1.0, 2.0, 3.0)];
/// let mut frame = Geometry::default();
/// GeometryBuilder::new(&decoded)
///     .with_length_unit(LengthUnit::Angstrom)
///     .with_time(Time::from_ps(2.0))
///     .fill(&topology, &mut frame)?;
/// let position = frame.positions().get(0).unwrap();
/// assert!((position - Point3::new(0.1, 0.2, 0.3)).norm() < 1e-15);
/// assert_eq!(frame.time(), Some(Time::from_ps(2.0)));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy)]
pub struct GeometryBuilder<'a> {
    positions: &'a [Point3],
    /// The factor that converts `positions` to nm.
    position_scale: f64,
    cell: Option<PeriodicCell>,
    velocities: Option<&'a [Vector3]>,
    forces: Option<&'a [Vector3]>,
    time: Option<Time>,
    step: Option<u64>,
    owner: Option<&'a OwnerProperties>,
}

impl<'a> GeometryBuilder<'a> {
    /// A geometry of `positions`, in nm unless [`Self::with_length_unit`]
    /// says otherwise, with no other state.
    pub const fn new(positions: &'a [Point3]) -> Self {
        Self {
            positions,
            position_scale: 1.0,
            cell: None,
            velocities: None,
            forces: None,
            time: None,
            step: None,
            owner: None,
        }
    }

    /// Takes the positions to be in `unit`; they are converted to nm.
    pub const fn with_length_unit(mut self, unit: LengthUnit) -> Self {
        self.position_scale = unit.nm_per_unit();
        self
    }

    /// Sets the periodic cell.
    pub const fn with_cell(mut self, cell: PeriodicCell) -> Self {
        self.cell = Some(cell);
        self
    }

    /// Sets per-atom velocities in nm/ps.
    pub const fn with_velocities(mut self, velocities: &'a [Vector3]) -> Self {
        self.velocities = Some(velocities);
        self
    }

    /// Sets per-atom forces in kJ/(mol·nm).
    pub const fn with_forces(mut self, forces: &'a [Vector3]) -> Self {
        self.forces = Some(forces);
        self
    }

    /// Sets the simulation time.
    pub const fn with_time(mut self, time: Time) -> Self {
        self.time = Some(time);
        self
    }

    /// Sets the integration step.
    pub const fn with_step(mut self, step: u64) -> Self {
        self.step = Some(step);
        self
    }

    /// Sets the geometry's own properties, such as a scalar a format stores
    /// per frame.
    pub const fn with_owner_properties(mut self, owner: &'a OwnerProperties) -> Self {
        self.owner = Some(owner);
        self
    }

    /// A new geometry of `topology`'s atoms with this state.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::fill`].
    pub fn build(&self, topology: &Topology) -> Result<Geometry, StructureError> {
        let mut geometry = Geometry::default();
        self.fill(topology, &mut geometry)?;
        Ok(geometry)
    }

    /// Replaces every field of `destination` with this state of `topology`'s
    /// atoms, reusing its allocations. Every value is checked first, so a
    /// failure leaves `destination` unchanged.
    ///
    /// # Errors
    ///
    /// [`StructureError::Positions`] when positions, velocities, or forces
    /// have another count than the topology's atoms or a value that is not
    /// finite in nm, and [`StructureError::NonFiniteTime`] for a time that
    /// is not finite.
    pub fn fill(
        &self,
        topology: &Topology,
        destination: &mut Geometry,
    ) -> Result<(), StructureError> {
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
        count(self.positions.len())?;
        let scale = self.position_scale;
        if let Some(index) = self.positions.iter().position(|point| {
            !Point3::new(point.x * scale, point.y * scale, point.z * scale).is_finite()
        }) {
            return Err(DenseArrayError::NonFinite { index }.into());
        }
        for vectors in [self.velocities, self.forces].into_iter().flatten() {
            count(vectors.len())?;
            if let Some(index) = vectors.iter().position(|vector| !vector.is_finite()) {
                return Err(DenseArrayError::NonFinite { index }.into());
            }
        }
        if self.time.is_some_and(|time| !time.is_finite()) {
            return Err(StructureError::NonFiniteTime);
        }

        // Every check passed; publication cannot fail from here on.
        if destination.atom_count() != atoms {
            *destination = Geometry::new(Positions::zeros(atoms));
        }
        let data = destination.data_in_place();
        GeometryPropertiesMut::new(&mut data.properties).clear();
        data.positions.copy_from_validated(self.positions, scale);
        data.cell = self.cell;
        data.occupancies = AtomScalars::default();
        data.b_factors = AtomScalars::default();
        data.time = self.time;
        data.step = self.step;
        if let Some(owner) = self.owner {
            *data.properties.owner_mut() = owner.clone();
        }
        match (self.velocities, &mut data.velocities) {
            (Some(values), Some(stored)) => stored.set_all(values).expect("validated velocities"),
            (Some(values), None) => {
                data.velocities = Some(Velocities::new(values).expect("validated velocities"));
            }
            (None, stored) => *stored = None,
        }
        match (self.forces, &mut data.forces) {
            (Some(values), Some(stored)) => stored.set_all(values).expect("validated forces"),
            (Some(values), None) => {
                data.forces = Some(Forces::new(values).expect("validated forces"));
            }
            (None, stored) => *stored = None,
        }
        Ok(())
    }
}
