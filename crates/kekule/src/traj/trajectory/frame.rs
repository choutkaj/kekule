//! Publishing a decoded frame into a caller's [`Geometry`]: [`FrameData`].

use crate::diagnostics::{Countable, LengthMismatch};
use crate::math::{PeriodicCell, Point3, Vector3};
use crate::properties::OwnerProperties;
use crate::structure::scalars::AtomScalars;
use crate::structure::{
    DenseArrayError, Forces, Geometry, GeometryData, GeometryPropertiesMut, Positions,
    StructureError, Velocities,
};
use crate::topology::Topology;
use crate::units::Time;

/// Complete borrowed frame state that a decoder publishes into a caller's
/// geometry once it has read one complete frame into its own scratch.
///
/// [`Self::fill`] validates every field before changing the destination,
/// reuses its allocations, and clears every field this value omits.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FrameData<'a> {
    positions: &'a [Point3],
    /// The factor that converts `positions` to nm, for a decoder reading
    /// another unit into its scratch.
    position_scale: f64,
    cell: Option<PeriodicCell>,
    velocities: Option<&'a [Vector3]>,
    forces: Option<&'a [Vector3]>,
    time: Option<Time>,
    step: Option<u64>,
    owner: Option<&'a OwnerProperties>,
}

impl<'a> FrameData<'a> {
    /// Frame data of positions in a unit that `scale` converts to nm.
    pub(crate) const fn scaled(positions: &'a [Point3], scale: f64) -> Self {
        Self {
            positions,
            position_scale: scale,
            cell: None,
            velocities: None,
            forces: None,
            time: None,
            step: None,
            owner: None,
        }
    }

    /// Sets the periodic cell.
    pub(crate) const fn with_cell(mut self, cell: PeriodicCell) -> Self {
        self.cell = Some(cell);
        self
    }

    /// Sets per-atom velocities in nm/ps.
    pub(crate) const fn with_velocities(mut self, velocities: &'a [Vector3]) -> Self {
        self.velocities = Some(velocities);
        self
    }

    /// Sets per-atom forces in kJ/(mol·nm).
    pub(crate) const fn with_forces(mut self, forces: &'a [Vector3]) -> Self {
        self.forces = Some(forces);
        self
    }

    /// Sets the simulation time.
    pub(crate) const fn with_time(mut self, time: Time) -> Self {
        self.time = Some(time);
        self
    }

    /// Sets the integration step.
    pub(crate) const fn with_step(mut self, step: u64) -> Self {
        self.step = Some(step);
        self
    }

    /// Frame-level owner values, such as a decoded format scalar.
    pub(crate) const fn with_owner_properties(mut self, owner: &'a OwnerProperties) -> Self {
        self.owner = Some(owner);
        self
    }

    /// Replaces every field of `destination` with this frame of `topology`'s
    /// atoms, binding it to `topology`. Every value is checked first, so a
    /// failure leaves `destination` unchanged.
    ///
    /// # Errors
    ///
    /// [`StructureError::Positions`] when positions, velocities, or forces
    /// have another count than the topology's atoms or a value that is not
    /// finite, and [`StructureError::NonFiniteTime`] for a time that is not
    /// finite.
    pub(crate) fn fill(
        self,
        destination: &mut Geometry,
        topology: &Topology,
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
        // Columns and bond rows go before binding, so a geometry bound to
        // another topology rebinds.
        let properties = &mut destination.data_in_place().properties;
        GeometryPropertiesMut::new(properties).clear();
        properties.bonds_raw_mut().resize_missing(0);
        GeometryData::bind(destination.data_mut(), topology)
            .expect("the geometry has a position per atom and no bond rows");
        let data = destination.data_in_place();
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
