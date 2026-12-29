//! [`GeometryData`]: the state a [`super::Geometry`] shares, and the row
//! operations of drafts that stage it.

use crate::diagnostics::{Countable, LengthMismatch};
use std::sync::Arc;

use crate::math::{PeriodicCell, Point3, RigidTransform};
use crate::structure::scalars::AtomScalars;
use crate::structure::{
    DenseArrayError, Forces, GeometryProperties, Positions, StructureError, Velocities,
};
use crate::topology::{EditMap, Topology};
use crate::units::Time;

use super::Geometry;

/// The state of a geometry: shared between clones of a [`Geometry`] and
/// copied on write.
///
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct GeometryData {
    pub(crate) positions: Positions,
    pub(crate) cell: Option<PeriodicCell>,
    pub(crate) occupancies: AtomScalars,
    pub(crate) b_factors: AtomScalars,
    pub(crate) properties: GeometryProperties,
    pub(crate) velocities: Option<Velocities>,
    pub(crate) forces: Option<Forces>,
    /// Finite, in ps.
    pub(crate) time: Option<Time>,
    pub(crate) step: Option<u64>,
}

impl Default for GeometryData {
    fn default() -> Self {
        Self::new(Positions::default())
    }
}

impl GeometryData {
    /// Positions alone: no cell, site fields, properties, or dynamics.
    pub(crate) fn new(positions: Positions) -> Self {
        let properties = GeometryProperties::new(positions.len());
        Self::from_frame_state(positions, None, properties)
    }

    /// Positions, a cell, and properties, without site fields or dynamics.
    pub(crate) fn from_frame_state(
        positions: Positions,
        cell: Option<PeriodicCell>,
        properties: GeometryProperties,
    ) -> Self {
        Self {
            positions,
            cell,
            occupancies: AtomScalars::default(),
            b_factors: AtomScalars::default(),
            properties,
            velocities: None,
            forces: None,
            time: None,
            step: None,
        }
    }

    /// Positions and the cell move; velocities and forces rotate.
    pub(crate) fn transformed(&self, transform: RigidTransform) -> Result<Self, StructureError> {
        let rotate = |vector| transform.transform_vector(vector);
        Ok(Self {
            cell: transform_cell(self.cell, transform)?,
            positions: transform_positions(&self.positions, transform)?,
            occupancies: self.occupancies.clone(),
            b_factors: self.b_factors.clone(),
            properties: self.properties.clone(),
            velocities: self
                .velocities
                .as_ref()
                .map(|values| values.rotated(rotate))
                .transpose()?,
            forces: self
                .forces
                .as_ref()
                .map(|values| values.rotated(rotate))
                .transpose()?,
            time: self.time,
            step: self.step,
        })
    }

    /// Replaces the positions of a possibly shared state, copying the
    /// rest of it when it is shared but never the positions being replaced.
    pub(crate) fn replace_positions(data: &mut Arc<Self>, positions: Positions) {
        match Arc::get_mut(data) {
            Some(owned) => owned.positions = positions,
            None => {
                let shared = &**data;
                *data = Arc::new(Self {
                    positions,
                    cell: shared.cell,
                    occupancies: shared.occupancies.clone(),
                    b_factors: shared.b_factors.clone(),
                    properties: shared.properties.clone(),
                    velocities: shared.velocities.clone(),
                    forces: shared.forces.clone(),
                    time: shared.time,
                    step: shared.step,
                });
            }
        }
    }

    /// Checks that a per-atom array has one row per atom.
    pub(crate) fn check_len(&self, actual: usize) -> Result<(), StructureError> {
        if actual != self.positions.len() {
            return Err(StructureError::Positions(Box::new(
                DenseArrayError::CountMismatch(LengthMismatch::new(
                    Countable::Row,
                    self.positions.len(),
                    actual,
                )),
            )));
        }
        Ok(())
    }

    /// Carries every row through an edit: rows of surviving atoms in their
    /// new order, `added` positions for the surviving added atoms, and
    /// missing values for them in every other column. See
    /// [`Geometry::remap`](super::Geometry::remap).
    pub(crate) fn remap(
        &self,
        map: &EditMap,
        topology: &Topology,
        added: &[Point3],
    ) -> Result<Self, StructureError> {
        let source = map.source_atom_count();
        if self.positions.len() != source {
            return Err(DenseArrayError::CountMismatch(LengthMismatch::new(
                Countable::Position,
                source,
                self.positions.len(),
            ))
            .into());
        }
        if added.len() != map.added_atom_count() {
            return Err(StructureError::AddedPositionCountMismatch(
                LengthMismatch::new(Countable::Position, map.added_atom_count(), added.len()),
            ));
        }
        if map.atom_count() != topology.atom_count() {
            return Err(DenseArrayError::CountMismatch(LengthMismatch::new(
                Countable::Atom,
                topology.atom_count(),
                map.atom_count(),
            ))
            .into());
        }
        if !added.is_empty() && (self.velocities.is_some() || self.forces.is_some()) {
            return Err(StructureError::AddedAtomDynamics { added: added.len() });
        }
        if let Some(index) = added.iter().position(|point| !point.is_finite()) {
            return Err(DenseArrayError::NonFinite {
                index: source + index,
            }
            .into());
        }
        let mut rows = vec![None; map.atom_count()];
        for (old, new) in map.atoms().iter().enumerate().take(source) {
            if let Some(new) = new {
                rows[new.index()] = Some(old);
            }
        }
        let mut points = Vec::with_capacity(map.atom_count());
        let mut added = added.iter().copied();
        for row in &rows {
            points.push(match row {
                Some(old) => self.positions.values()[*old],
                None => added.next().expect("one added position per added atom"),
            });
        }
        let kept = rows.iter().flatten().copied().collect::<Vec<_>>();
        Ok(Self {
            positions: Positions::from_nm(points)?,
            cell: self.cell,
            occupancies: self.occupancies.select_optional(&rows),
            b_factors: self.b_factors.select_optional(&rows),
            properties: self.properties.remap(&rows)?,
            velocities: self.velocities.as_ref().map(|values| values.select(&kept)),
            forces: self.forces.as_ref().map(|values| values.select(&kept)),
            time: self.time,
            step: self.step,
        })
    }
}

impl Geometry {
    /// The geometry of a topology that appends the topologies of `parts` in
    /// order ([`TopologyEditor::append`](crate::topology::TopologyEditor::append)
    /// onto an empty draft): each part's geometry with its positions
    /// replaced by the given ones, which follow its atoms. Occupancies,
    /// B-factors, and atom properties are concatenated; the cell,
    /// velocities, forces, and owner properties are not.
    ///
    /// # Errors
    ///
    /// [`StructureError::Positions`] when a part's positions do not match
    /// its geometry, and [`StructureError::Property`] when two parts hold a
    /// property column of the same key with different types.
    pub(crate) fn concatenated<'a>(
        parts: impl IntoIterator<Item = (&'a Geometry, Vec<Point3>)>,
    ) -> Result<Self, StructureError> {
        let mut data = GeometryData::default();
        let mut occupancies = Vec::new();
        let mut b_factors = Vec::new();
        for (geometry, positions) in parts {
            let source = geometry.data();
            source.check_len(positions.len())?;
            let first = data.positions.len();
            let count = positions.len();
            data.positions
                .extend_canonical(&Positions::from_nm(positions)?);
            let atoms = data.positions.len();
            let table = data.properties.atoms_mut();
            table.resize_missing(atoms);
            table.copy_rows_from(
                source.properties.atoms(),
                &(first..atoms).collect::<Vec<_>>(),
            )?;
            let column = |values: Option<&[Option<f64>]>| {
                values.map_or_else(|| vec![None; count], <[Option<f64>]>::to_vec)
            };
            occupancies.extend(column(source.occupancies.values()));
            b_factors.extend(column(source.b_factors.values()));
        }
        let atoms = data.positions.len();
        data.occupancies.replace(atoms, Some(occupancies))?;
        data.b_factors.replace(atoms, Some(b_factors))?;
        Ok(Self::from_data(data))
    }

    pub(crate) fn from_data(data: GeometryData) -> Self {
        Self {
            data: Arc::new(data),
        }
    }

    pub(crate) fn data(&self) -> &Arc<GeometryData> {
        &self.data
    }

    pub(crate) fn data_mut(&mut self) -> &mut Arc<GeometryData> {
        &mut self.data
    }

    /// The data for editing in place: data shared with a clone is copied
    /// first, once. The caller keeps its atom count and values valid.
    pub(crate) fn data_in_place(&mut self) -> &mut GeometryData {
        Arc::make_mut(&mut self.data)
    }
}

/// Applies a rigid transform to every position.
fn transform_positions(
    positions: &Positions,
    transform: RigidTransform,
) -> Result<Positions, StructureError> {
    let points = positions
        .values()
        .iter()
        .map(|point| transform.transform_point(*point))
        .collect::<Vec<_>>();
    Ok(Positions::from_nm(points)?)
}

/// Moves a cell with its atoms: its vectors turned, its origin turned and
/// translated ([`PeriodicCell::transformed`]).
pub(crate) fn transform_cell(
    cell: Option<PeriodicCell>,
    transform: RigidTransform,
) -> Result<Option<PeriodicCell>, StructureError> {
    cell.map(|cell| Ok(cell.transformed(transform)?))
        .transpose()
}
