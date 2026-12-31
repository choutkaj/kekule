//! Building a geometry from decoded frame state, or refilling one in place:
//! [`GeometryBuilder`].

use std::borrow::Cow;

use crate::diagnostics::{Countable, EditError, LengthMismatch};
use crate::math::{PeriodicCell, Point3, Vector3};
use crate::properties::OwnerProperties;
use crate::topology::Topology;
use crate::units::{LengthUnit, Time};

use super::geometry::GeometryData;
use super::scalars::AtomScalars;
use super::{Forces, Geometry, GeometryProperties, GeometryPropertiesMut, Positions, Velocities};

/// The complete state of one geometry: positions, and optionally a cell,
/// velocities, forces, a time, an MD step, and the geometry's own
/// properties. Arrays are borrowed or owned.
///
/// A reader that decodes a frame into its own buffers refills a caller's
/// geometry from borrowed buffers with [`Self::fill`], which reuses the
/// geometry's allocations, so streaming frames allocates nothing once the
/// buffers have grown. A reader that decodes a frame into new arrays hands
/// them over owned, and [`Self::build`] moves them into the new geometry
/// without copying. Both check every value first. A state the builder is
/// not given, such as occupancies, is absent from the result.
///
/// ```
/// use kekule::math::Point3;
/// use kekule::smiles;
/// use kekule::structure::{Geometry, GeometryBuilder};
/// use kekule::units::{LengthUnit, Time};
///
/// let topology = smiles::read("O", &Default::default())?.topology;
/// // A frame decoded in ångström.
/// let decoded = [Point3::new(1.0, 2.0, 3.0)];
/// let mut frame = Geometry::default();
/// GeometryBuilder::new(&decoded[..])
///     .with_length_unit(LengthUnit::Angstrom)
///     .with_time(Time::from_ps(2.0))
///     .fill(&topology, &mut frame)?;
/// let position = frame.positions().get(0).unwrap();
/// assert!((position - Point3::new(0.1, 0.2, 0.3)).norm() < 1e-15);
/// assert_eq!(frame.time(), Some(Time::from_ps(2.0)));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct GeometryBuilder<'a> {
    positions: Cow<'a, [Point3]>,
    /// The factor that converts `positions` to nm.
    position_scale: f64,
    cell: Option<PeriodicCell>,
    velocities: Option<Cow<'a, [Vector3]>>,
    forces: Option<Cow<'a, [Vector3]>>,
    time: Option<Time>,
    step: Option<u64>,
    owner: Option<OwnerProperties>,
}

impl<'a> GeometryBuilder<'a> {
    /// A geometry of `positions`, a slice or an owned `Vec`, in nm unless
    /// [`Self::with_length_unit`] says otherwise, with no other state.
    pub fn new(positions: impl Into<Cow<'a, [Point3]>>) -> Self {
        Self {
            positions: positions.into(),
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
    #[must_use]
    pub fn with_length_unit(mut self, unit: LengthUnit) -> Self {
        self.position_scale = unit.nm_per_unit();
        self
    }

    /// Sets the periodic cell.
    #[must_use]
    pub fn with_cell(mut self, cell: PeriodicCell) -> Self {
        self.cell = Some(cell);
        self
    }

    /// Sets per-atom velocities in nm/ps, a slice or an owned `Vec`.
    #[must_use]
    pub fn with_velocities(mut self, velocities: impl Into<Cow<'a, [Vector3]>>) -> Self {
        self.velocities = Some(velocities.into());
        self
    }

    /// Sets per-atom forces in kJ/(mol·nm), a slice or an owned `Vec`.
    #[must_use]
    pub fn with_forces(mut self, forces: impl Into<Cow<'a, [Vector3]>>) -> Self {
        self.forces = Some(forces.into());
        self
    }

    /// Sets the simulation time.
    #[must_use]
    pub fn with_time(mut self, time: Time) -> Self {
        self.time = Some(time);
        self
    }

    /// Sets the integration step.
    #[must_use]
    pub fn with_step(mut self, step: u64) -> Self {
        self.step = Some(step);
        self
    }

    /// Sets the geometry's own properties, such as a scalar a format stores
    /// per frame.
    #[must_use]
    pub fn with_owner_properties(mut self, owner: OwnerProperties) -> Self {
        self.owner = Some(owner);
        self
    }

    /// A new geometry of `topology`'s atoms with this state. Owned arrays
    /// move into it, positions converted to nm in place; borrowed ones are
    /// copied.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::fill`], checked in the same order.
    pub fn build(self, topology: &Topology) -> Result<Geometry, EditError> {
        let atoms = topology.atom_count();
        count(atoms, self.positions.len())?;
        let positions = Positions::from_scaled(self.positions.into_owned(), self.position_scale)?;
        let velocities = self
            .velocities
            .map(|values| {
                count(atoms, values.len())?;
                Velocities::new(values.into_owned())
            })
            .transpose()?;
        let forces = self
            .forces
            .map(|values| {
                count(atoms, values.len())?;
                Forces::new(values.into_owned())
            })
            .transpose()?;
        if self.time.is_some_and(|time| !time.is_finite()) {
            return Err(EditError::non_finite_time());
        }
        let mut properties = GeometryProperties::new(atoms);
        if let Some(owner) = self.owner {
            *properties.owner_mut() = owner;
        }
        let mut data = GeometryData::from_frame_state(positions, self.cell, properties);
        data.velocities = velocities;
        data.forces = forces;
        data.time = self.time;
        data.step = self.step;
        Ok(Geometry::from_data(data))
    }

    /// Replaces every field of `destination` with this state of `topology`'s
    /// atoms, reusing its allocations. Every value is checked first, so a
    /// failure leaves `destination` unchanged.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch) or [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite) when positions, velocities, or forces
    /// have another count than the topology's atoms or a value that is not
    /// finite in nm, and [`EditErrorKind::NonFinite`](crate::diagnostics::EditErrorKind::NonFinite) for a time that
    /// is not finite.
    pub fn fill(&self, topology: &Topology, destination: &mut Geometry) -> Result<(), EditError> {
        let atoms = topology.atom_count();
        count(atoms, self.positions.len())?;
        let scale = self.position_scale;
        if let Some(index) = self.positions.iter().position(|point| {
            !Point3::new(point.x * scale, point.y * scale, point.z * scale).is_finite()
        }) {
            return Err(EditError::non_finite_row(index));
        }
        for vectors in [&self.velocities, &self.forces].into_iter().flatten() {
            count(atoms, vectors.len())?;
            if let Some(index) = vectors.iter().position(|vector| !vector.is_finite()) {
                return Err(EditError::non_finite_row(index));
            }
        }
        if self.time.is_some_and(|time| !time.is_finite()) {
            return Err(EditError::non_finite_time());
        }

        // Every check passed; publication cannot fail from here on.
        if destination.atom_count() != atoms {
            *destination = Geometry::new(Positions::zeros(atoms));
        }
        let data = destination.data_in_place();
        GeometryPropertiesMut::new(&mut data.properties).clear();
        data.positions.copy_from_validated(&self.positions, scale);
        data.cell = self.cell;
        data.occupancies = AtomScalars::default();
        data.b_factors = AtomScalars::default();
        data.time = self.time;
        data.step = self.step;
        if let Some(owner) = &self.owner {
            data.properties.owner_mut().clone_from(owner);
        }
        match (&self.velocities, &mut data.velocities) {
            (Some(values), Some(stored)) => stored.set_all(values).expect("validated velocities"),
            (Some(values), None) => {
                data.velocities =
                    Some(Velocities::new(values.to_vec()).expect("validated velocities"));
            }
            (None, stored) => *stored = None,
        }
        match (&self.forces, &mut data.forces) {
            (Some(values), Some(stored)) => stored.set_all(values).expect("validated forces"),
            (Some(values), None) => {
                data.forces = Some(Forces::new(values.to_vec()).expect("validated forces"));
            }
            (None, stored) => *stored = None,
        }
        Ok(())
    }
}

/// Fails unless an array of `actual` rows has one per atom of `atoms`.
fn count(atoms: usize, actual: usize) -> Result<(), EditError> {
    if actual == atoms {
        Ok(())
    } else {
        Err(EditError::length_mismatch(LengthMismatch::new(
            Countable::Row,
            atoms,
            actual,
        )))
    }
}
