//! [`Structure::appended`]: a structure with copies of others added.

use crate::diagnostics::EditError;
use std::sync::Arc;

use crate::math::PeriodicCell;
use crate::topology::EditMap;

use super::geometry::GeometryData;
use super::{Forces, Geometry, Structure, StructureView, Velocities};

impl Structure {
    /// This structure with a copy of each of `sources` appended in order,
    /// and the map from each source's topology to the result.
    ///
    /// The topologies append as
    /// [`TopologyEditor::append`](crate::topology::TopologyEditor::append)
    /// appends them: this structure's atoms keep their indices, and each
    /// source's follow in its own order. Every geometry row comes along:
    /// positions as given, occupancies, B-factors, and atom properties,
    /// and velocities and forces when every part with atoms has
    /// them. The result keeps this structure's owner properties, time, and
    /// step; the sources' owner properties describe only their own part and
    /// are not copied.
    ///
    /// A source without a cell takes this structure's cell. This structure,
    /// without atoms or a cell, takes the first source cell. Otherwise each
    /// source cell must have the same periodic axes, origin, and vectors,
    /// within 16 machine epsilons of the largest vector component.
    ///
    /// ```
    /// use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
    ///
    /// let water = Structure::new(
    ///     smiles::read("O", &Default::default())?.topology,
    ///     Positions::from_angstrom(vec![Point3::origin()])?,
    /// )?;
    /// let moved = Structure::new(
    ///     smiles::read("O", &Default::default())?.topology,
    ///     Positions::from_angstrom(vec![Point3::new(3.0, 0.0, 0.0)])?,
    /// )?;
    /// let (pair, maps) = water.appended(&[moved.as_structure_view()])?;
    /// assert_eq!(pair.atom_count(), 2);
    /// let atom = maps[0].atom(moved.topology().atom_ids().next().unwrap()).unwrap();
    /// assert_eq!(pair.position(atom), moved.position(moved.topology().atom_ids().next().unwrap()));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IncompatibleAppendCell`](crate::diagnostics::EditErrorKind::IncompatibleAppendCell) when a source cell differs
    /// from the cell of the parts before it,
    /// [`EditErrorKind::MixedAppendDynamics`](crate::diagnostics::EditErrorKind::MixedAppendDynamics) when some parts with atoms have
    /// velocities or forces and others lack them, the error of
    /// [`TopologyEditor::append`](crate::topology::TopologyEditor::append)
    /// when it fails, and a property error such as
    /// [`EditErrorKind::PropertyTypeMismatch`](crate::diagnostics::EditErrorKind::PropertyTypeMismatch) when two parts hold a geometry
    /// property column of the same key with different types.
    pub fn appended(
        &self,
        sources: &[StructureView<'_>],
    ) -> Result<(Self, Vec<EditMap>), EditError> {
        let mut cell = self.cell().copied();
        let mut atoms = self.atom_count();
        for (index, source) in sources.iter().enumerate() {
            cell = match (cell, source.cell().copied()) {
                (None, cell) if atoms == 0 => cell,
                (cell, None) => cell,
                (Some(left), Some(right)) if compatible_cells(left, right) => Some(left),
                _ => return Err(EditError::incompatible_append_cell(index)),
            };
            atoms += source.atom_count();
        }
        let parts = std::iter::once(&**self)
            .chain(sources.iter().map(|source| &**source))
            .filter(|geometry| geometry.atom_count() > 0)
            .collect::<Vec<&Geometry>>();
        let velocities = dynamics(&parts, |data| {
            data.velocities.as_ref().map(Velocities::values)
        })?
        .map(Velocities::new)
        .transpose()?;
        let forces = dynamics(&parts, |data| data.forces.as_ref().map(Forces::values))?
            .map(Forces::new)
            .transpose()?;
        let mut editor = self.topology().edit();
        let mut maps = Vec::with_capacity(sources.len());
        for source in sources {
            maps.push(editor.append(source.topology())?);
        }
        let (topology, published) = editor.publish()?;
        // A fresh draft deletes nothing, so publication keeps every draft
        // index, and the geometry rows concatenate in part order.
        debug_assert!(published
            .atoms()
            .iter()
            .enumerate()
            .all(|(slot, atom)| atom.map(|atom| atom.index()) == Some(slot)));
        let maps = maps.iter().map(|map| map.then(&published)).collect();
        let mut geometry = Geometry::concatenated(
            std::iter::once(&**self)
                .chain(sources.iter().map(|source| &**source))
                .map(|geometry| (geometry, geometry.positions().values().to_vec())),
        )?;
        let own = Arc::clone((**self).data());
        let data = geometry.data_in_place();
        data.cell = cell;
        data.velocities = velocities;
        data.forces = forces;
        data.time = own.time;
        data.step = own.step;
        *data.properties.owner_mut() = own.properties.owner().clone();
        Ok((Self::from_matching(Arc::new(topology), geometry), maps))
    }
}

/// The concatenated vectors of `parts` when each has them, `None` when none
/// has them.
fn dynamics<'a>(
    parts: &[&'a Geometry],
    values: impl Fn(&'a GeometryData) -> Option<&'a [crate::math::Vector3]>,
) -> Result<Option<Vec<crate::math::Vector3>>, EditError> {
    let present = parts
        .iter()
        .filter(|part| values(part.data()).is_some())
        .count();
    if present == 0 {
        return Ok(None);
    }
    if present < parts.len() {
        return Err(EditError::mixed_append_dynamics());
    }
    Ok(Some(
        parts
            .iter()
            .flat_map(|part| values(part.data()).unwrap_or_default().iter().copied())
            .collect(),
    ))
}

/// Whether two cells are one cell up to floating-point conversion roundoff.
fn compatible_cells(left: PeriodicCell, right: PeriodicCell) -> bool {
    if left.periodic_axes() != right.periodic_axes() {
        return false;
    }
    let (left_origin, right_origin) = (left.origin(), right.origin());
    let left = left.vectors();
    let right = right.vectors();
    let scale = left
        .iter()
        .chain(&right)
        .flat_map(|v| [v.x.abs(), v.y.abs(), v.z.abs()])
        .chain(
            [left_origin, right_origin]
                .iter()
                .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()]),
        )
        .fold(0.0_f64, f64::max);
    let tolerance = 16.0 * f64::EPSILON * scale;
    let close =
        |a: [f64; 3], b: [f64; 3]| a.iter().zip(&b).all(|(a, b)| (a - b).abs() <= tolerance);
    left.iter()
        .zip(&right)
        .all(|(a, b)| close([a.x, a.y, a.z], [b.x, b.y, b.z]))
        && close(
            [left_origin.x, left_origin.y, left_origin.z],
            [right_origin.x, right_origin.y, right_origin.z],
        )
}
