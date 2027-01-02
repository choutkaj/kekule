//! Edits of the Cartesian coordinates of a [`Structure`].
//!
//! A setter finds the connected fragment it moves; a prepared edit finds it
//! once, for many targets. Every edit keeps the topology, properties, and cell.
//! Cells are ignored: make periodic molecules whole first
//! ([`super::periodic`]). Nothing is relaxed.
//!
//! See [`super`] for examples.

use std::{
    collections::BTreeSet,
    f64::consts::{PI, TAU},
    sync::Arc,
};

use crate::diagnostics::{GeometryError, TopologyMismatch};
use crate::math::{Point3, RigidTransform, Vector3};
use crate::topology::{AtomIndex, AtomSelection, Topology};
use crate::units::{Angle, Length};

use super::{measure, Structure, StructureView};

// Private shared bookkeeping; only the three concrete edit types are public.
#[derive(Debug, Clone)]
struct Prepared<const N: usize> {
    atoms: [AtomIndex; N],
    indices: [usize; N],
    moving: AtomSelection,
}

impl<const N: usize> Prepared<N> {
    fn new(
        topology: &Arc<Topology>,
        atoms: [AtomIndex; N],
        moving: Option<&AtomSelection>,
    ) -> Result<Self, GeometryError> {
        let mut indices = [0; N];
        for (i, &atom) in atoms.iter().enumerate() {
            topology
                .atom(atom)
                .ok_or_else(|| GeometryError::missing_atom(atom))?;
            indices[i] = atom.index();
        }
        for (i, &atom) in atoms.iter().enumerate() {
            if atoms[..i].contains(&atom) {
                return Err(GeometryError::repeated_atom(atom));
            }
        }
        let moving = if let Some(moving) = moving {
            moving
                .ensure_compatible(topology)
                .map_err(|_| GeometryError::topology_mismatch(TopologyMismatch::Selection))?;
            if moving.contains(atoms[0]) || !moving.contains(atoms[N - 1]) {
                return Err(GeometryError::invalid_moving_selection());
            }
            moving.clone()
        } else {
            for pair in atoms.windows(2) {
                if !topology
                    .neighbors(pair[0])
                    .ok_or_else(|| GeometryError::missing_atom(pair[0]))?
                    .any(|a| a == pair[1])
                {
                    return Err(GeometryError::not_bonded(pair[0], pair[1]));
                }
            }
            let (left, right) = if N == 2 {
                (atoms[0], atoms[1])
            } else {
                (atoms[1], atoms[2])
            };
            let mut visited = BTreeSet::from([right]);
            let mut pending = vec![right];
            while let Some(atom) = pending.pop() {
                for neighbor in topology
                    .neighbors(atom)
                    .ok_or_else(|| GeometryError::missing_atom(atom))?
                {
                    if (atom == left && neighbor == right) || (atom == right && neighbor == left) {
                        continue;
                    }
                    if neighbor == left || neighbor == atoms[0] {
                        return Err(GeometryError::inseparable_fragment());
                    }
                    if visited.insert(neighbor) {
                        pending.push(neighbor);
                    }
                }
            }
            AtomSelection::from_atoms(Arc::clone(topology), visited)
                .map_err(|_| GeometryError::numerical_failure())?
        };
        Ok(Self {
            atoms,
            indices,
            moving,
        })
    }

    fn ensure_compatible(&self, structure: StructureView<'_>) -> Result<(), GeometryError> {
        self.moving
            .ensure_compatible(&structure.shared_topology())
            .map_err(|_| GeometryError::topology_mismatch(TopologyMismatch::Structure))
    }

    fn points(&self, structure: StructureView<'_>) -> [Point3; N] {
        let values = structure.positions().values();
        self.indices.map(|i| values[i])
    }

    fn value(points: [Point3; N]) -> Result<f64, GeometryError> {
        Ok(match N {
            2 => measure::norm(points[1] - points[0])?,
            3 => measure::angle_points(points[0], points[1], points[2])?,
            4 => measure::dihedral_points(points[0], points[1], points[2], points[3])?,
            _ => unreachable!("only distance, angle, and dihedral edits are constructed"),
        })
    }

    /// The value in nm for a distance, in radians for an angle.
    fn measure(&self, structure: StructureView<'_>) -> Result<f64, GeometryError> {
        self.ensure_compatible(structure)?;
        Self::value(self.points(structure))
    }

    fn apply(&self, structure: &mut Structure, mut target: f64) -> Result<(), GeometryError> {
        self.ensure_compatible(structure.as_structure_view())?;
        if !target.is_finite()
            || (N == 2 && target <= 0.0)
            || (N == 3 && !(0.0..=PI).contains(&target))
        {
            return Err(GeometryError::invalid_target());
        }
        if N == 4 {
            target = signed_angle(target);
        }
        let points = self.points(structure.as_structure_view());
        let current = Self::value(points)?;
        let delta = if N == 4 {
            signed_angle(target - current)
        } else {
            target - current
        };
        if delta == 0.0 {
            return Ok(());
        }
        let motion = match N {
            2 => Motion::Translation(measure::normalized(points[1] - points[0])? * delta),
            3 => {
                let u = measure::normalized(points[0] - points[1])?;
                let v = measure::normalized(points[2] - points[1])?;
                Motion::rotation(points[1], measure::normalized(u.cross(v))?, delta)
            }
            4 => Motion::rotation(
                points[1],
                measure::normalized(points[2] - points[1])?,
                delta,
            ),
            _ => unreachable!(),
        };
        // Pivots are kept bit-for-bit, even if included in the moving selection.
        let pivots = &self.indices[1..N - 1];
        let staged = stage(structure, &self.moving, pivots, |p| motion.apply(p))?;
        let mut result = points;
        for (point, &index) in result.iter_mut().zip(&self.indices) {
            if let Ok(i) = staged.binary_search_by_key(&index, |&(index, _)| index) {
                *point = staged[i].1;
            }
        }
        // Reject finite but unachievable targets (e.g. displacement below the
        // coordinate resolution at a very large offset), rather than report success.
        let achieved = Self::value(result).map_err(|_| GeometryError::numerical_failure())?;
        let residual = if N == 4 {
            signed_angle(achieved - target).abs()
        } else {
            (achieved - target).abs()
        };
        let tolerance = if N == 2 { 1.0e-10 * target } else { 1.0e-10 };
        if residual > tolerance {
            return Err(GeometryError::numerical_failure());
        }
        publish(structure, &staged)
    }
}

macro_rules! prepared_edit {
    ($name:ident, $n:literal, $value:ident, $from:ident, $as:ident, $docs:literal) => {
        #[doc = $docs]
        ///
        /// A prepared edit fits any structure of its topology's layout and sets
        /// an absolute target each time. It keeps the topology, properties, and
        /// cell, ignores periodic images, and relaxes nothing.
        #[derive(Debug, Clone)]
        pub struct $name(Prepared<$n>);

        impl $name {
            /// Prepares an edit that moves the fragment the last atom is bonded
            /// in, cut from the fixed atoms at the bond the type names. Bonds
            /// of any order count.
            ///
            /// # Errors
            ///
            /// [`GeometryErrorKind::MissingAtom`](crate::diagnostics::GeometryErrorKind::MissingAtom),
            /// [`GeometryErrorKind::RepeatedAtom`](crate::diagnostics::GeometryErrorKind::RepeatedAtom),
            /// [`GeometryErrorKind::NotBonded`](crate::diagnostics::GeometryErrorKind::NotBonded)
            /// when consecutive atoms are not bonded, and
            /// [`GeometryErrorKind::InseparableFragment`](crate::diagnostics::GeometryErrorKind::InseparableFragment)
            /// when a ring joins the moving fragment to the fixed atoms.
            pub fn new(
                topology: impl Into<Arc<Topology>>,
                atoms: [AtomIndex; $n],
            ) -> Result<Self, GeometryError> {
                Prepared::new(&topology.into(), atoms, None).map(Self)
            }

            /// Prepares an edit that moves exactly the atoms of `moving`,
            /// except the pivots, which stay. The selection must hold the last
            /// atom and not the first. No bonds are required, and bonds to
            /// unselected atoms may deform.
            ///
            /// # Errors
            ///
            /// [`GeometryErrorKind::MissingAtom`](crate::diagnostics::GeometryErrorKind::MissingAtom),
            /// [`GeometryErrorKind::RepeatedAtom`](crate::diagnostics::GeometryErrorKind::RepeatedAtom),
            /// [`GeometryErrorKind::TopologyMismatch`](crate::diagnostics::GeometryErrorKind::TopologyMismatch)
            /// for a selection of another topology layout, and
            /// [`GeometryErrorKind::InvalidMovingSelection`](crate::diagnostics::GeometryErrorKind::InvalidMovingSelection)
            /// when it lacks the last atom or holds the first.
            pub fn with_moving_atoms(
                topology: impl Into<Arc<Topology>>,
                atoms: [AtomIndex; $n],
                moving: &AtomSelection,
            ) -> Result<Self, GeometryError> {
                Prepared::new(&topology.into(), atoms, Some(moving)).map(Self)
            }

            /// The atoms that define the value, in the order given.
            pub fn atoms(&self) -> [AtomIndex; $n] {
                self.0.atoms
            }

            /// The atoms the edit moves. Pivots a caller selected are listed,
            /// though they stay.
            pub fn moving_atoms(&self) -> &AtomSelection {
                &self.0.moving
            }

            /// The value in `structure` now.
            ///
            /// # Errors
            ///
            /// [`GeometryErrorKind::TopologyMismatch`](crate::diagnostics::GeometryErrorKind::TopologyMismatch)
            /// for a structure of another topology layout,
            /// [`GeometryErrorKind::DegenerateGeometry`](crate::diagnostics::GeometryErrorKind::DegenerateGeometry)
            /// when coincident or collinear atoms leave the value undefined,
            /// and
            /// [`GeometryErrorKind::NumericalFailure`](crate::diagnostics::GeometryErrorKind::NumericalFailure)
            /// when it leaves the range of `f64`.
            pub fn measure<'v>(
                &self,
                structure: impl Into<StructureView<'v>>,
            ) -> Result<$value, GeometryError> {
                let structure = structure.into();
                self.0.measure(structure).map($value::$from)
            }

            /// Moves the atoms so that the value is `target`, to a relative
            /// 1e-10 for a distance and 1e-10 rad for an angle.
            ///
            /// # Errors
            ///
            /// [`GeometryErrorKind::InvalidTarget`](crate::diagnostics::GeometryErrorKind::InvalidTarget)
            /// for a target outside the range the type names,
            /// [`GeometryErrorKind::DegenerateGeometry`](crate::diagnostics::GeometryErrorKind::DegenerateGeometry)
            /// when the atoms define no direction to move along or about,
            /// [`GeometryErrorKind::NumericalFailure`](crate::diagnostics::GeometryErrorKind::NumericalFailure)
            /// when the coordinates cannot reach the target within its
            /// tolerance, and
            /// [`GeometryErrorKind::TopologyMismatch`](crate::diagnostics::GeometryErrorKind::TopologyMismatch)
            /// for a structure of another topology layout. The structure is
            /// then unchanged.
            pub fn apply(
                &self,
                structure: &mut Structure,
                target: $value,
            ) -> Result<(), GeometryError> {
                self.0.apply(structure, target.$as())
            }
        }
    };
}

prepared_edit!(
    DistanceEdit,
    2,
    Length,
    from_nm,
    as_nm,
    "An edit of the distance A–B, which moves B's fragment along A→B.

The moving fragment is cut at the bond A–B, and A stays. Targets are finite
and positive. Two atoms at one point have no direction to move along."
);
prepared_edit!(
    AngleEdit,
    3,
    Angle,
    from_radians,
    as_radians,
    "An edit of the angle A–B–C, which rotates C's fragment about B in the plane
of the three atoms.

The moving fragment is cut at the bond B–C, and A and B stay. Targets are from
0 to pi. Collinear atoms define no plane, so their angle can only be set to
the value it has."
);
prepared_edit!(
    DihedralEdit,
    4,
    Angle,
    from_radians,
    as_radians,
    "An edit of the dihedral A–B–C–D, which rotates C's fragment about the axis
B→C.

The moving fragment is cut at the bond B–C, and A, B, and C stay. Targets have
the sign of [`dihedral`](super::measure::dihedral) and wrap modulo 2 pi. The
rotation is the shorter one, and by +pi for an exact half turn. Three
consecutive collinear atoms leave the dihedral undefined."
);

/// Maps to (-pi, pi], without adding pi to a potentially huge input.
fn signed_angle(angle: f64) -> f64 {
    let wrapped = angle % TAU;
    if wrapped <= -PI {
        wrapped + TAU
    } else if wrapped > PI {
        wrapped - TAU
    } else {
        wrapped
    }
}

enum Motion {
    Translation(Vector3),
    Rotation {
        origin: Point3,
        axis: Vector3,
        sin: f64,
        cos: f64,
    },
}

impl Motion {
    fn rotation(origin: Point3, axis: Vector3, angle: f64) -> Self {
        let (sin, cos) = signed_angle(angle).sin_cos();
        Self::Rotation {
            origin,
            axis,
            sin,
            cos,
        }
    }

    fn apply(&self, point: Point3) -> Point3 {
        match *self {
            Self::Translation(displacement) => point + displacement,
            Self::Rotation {
                origin,
                axis,
                sin,
                cos,
            } => {
                if sin == 0.0 && cos == 1.0 {
                    return point;
                }
                let v = point - origin;
                origin + v * cos + axis.cross(v) * sin + axis * (axis.dot(v) * (1.0 - cos))
            }
        }
    }
}

fn stage(
    structure: &Structure,
    selection: &AtomSelection,
    pivots: &[usize],
    transform: impl Fn(Point3) -> Point3,
) -> Result<Vec<(usize, Point3)>, GeometryError> {
    selection
        .ensure_compatible(&structure.shared_topology())
        .map_err(|_| GeometryError::topology_mismatch(TopologyMismatch::Selection))?;
    let values = structure.positions().values();
    selection
        .indices()
        .iter()
        .map(|index| index.index())
        .filter(|index| !pivots.contains(index))
        .map(|index| {
            let point = transform(values[index]);
            if !point.is_finite() {
                return Err(GeometryError::numerical_failure());
            }
            Ok((index, point))
        })
        .collect()
}

/// Moves the staged atoms, all of them or, when a point is not finite, none.
pub(super) fn publish(
    structure: &mut Structure,
    staged: &[(usize, Point3)],
) -> Result<(), GeometryError> {
    if staged.is_empty() {
        return Ok(());
    }
    structure
        .geometry
        .data_in_place()
        .positions
        .set_canonical_batch(staged)
        .map_err(|_| GeometryError::numerical_failure())
}

impl Structure {
    /// Sets the A–B distance by moving the fragment bonded through B.
    /// [`DistanceEdit`] says which atoms move.
    ///
    /// # Errors
    ///
    /// Those of [`DistanceEdit::new`] and [`DistanceEdit::apply`].
    pub fn set_distance(
        &mut self,
        a: AtomIndex,
        b: AtomIndex,
        target: Length,
    ) -> Result<(), GeometryError> {
        DistanceEdit::new(self.shared_topology(), [a, b])?.apply(self, target)
    }

    /// Sets the A–B–C angle by rotating the fragment bonded through C.
    /// [`AngleEdit`] says which atoms move.
    ///
    /// # Errors
    ///
    /// Those of [`AngleEdit::new`] and [`AngleEdit::apply`].
    pub fn set_angle(
        &mut self,
        a: AtomIndex,
        b: AtomIndex,
        c: AtomIndex,
        target: Angle,
    ) -> Result<(), GeometryError> {
        AngleEdit::new(self.shared_topology(), [a, b, c])?.apply(self, target)
    }

    /// Sets the A–B–C–D dihedral by rotating the fragment bonded through C
    /// about the B→C axis. [`DihedralEdit`] gives the sign convention and says
    /// which atoms move.
    ///
    /// # Errors
    ///
    /// Those of [`DihedralEdit::new`] and [`DihedralEdit::apply`].
    pub fn set_dihedral(
        &mut self,
        a: AtomIndex,
        b: AtomIndex,
        c: AtomIndex,
        d: AtomIndex,
        target: Angle,
    ) -> Result<(), GeometryError> {
        DihedralEdit::new(self.shared_topology(), [a, b, c, d])?.apply(self, target)
    }

    /// Moves the selected atoms by `displacement`, in nm. The cell stays, even
    /// when every atom is selected.
    ///
    /// # Errors
    ///
    /// [`GeometryErrorKind::NonFinite`](crate::diagnostics::GeometryErrorKind::NonFinite)
    /// for a displacement that is not finite,
    /// [`GeometryErrorKind::TopologyMismatch`](crate::diagnostics::GeometryErrorKind::TopologyMismatch)
    /// for a selection of another topology layout, and
    /// [`GeometryErrorKind::NumericalFailure`](crate::diagnostics::GeometryErrorKind::NumericalFailure)
    /// when a moved position is not finite. The structure is then unchanged.
    pub fn translate(
        &mut self,
        selection: &AtomSelection,
        displacement: Vector3,
    ) -> Result<(), GeometryError> {
        if !displacement.is_finite() {
            return Err(GeometryError::non_finite_motion());
        }
        let staged = stage(self, selection, &[], |point| point + displacement)?;
        publish(self, &staged)
    }

    /// Rotates the selected atoms right-handed by `angle` about the axis
    /// through `origin`, which need not be normalized. The cell, velocities,
    /// and forces stay, even when every atom is selected.
    ///
    /// # Errors
    ///
    /// [`GeometryErrorKind::NonFinite`](crate::diagnostics::GeometryErrorKind::NonFinite)
    /// for an origin or axis that is not finite,
    /// [`GeometryErrorKind::InvalidTarget`](crate::diagnostics::GeometryErrorKind::InvalidTarget)
    /// for such an angle,
    /// [`GeometryErrorKind::DegenerateGeometry`](crate::diagnostics::GeometryErrorKind::DegenerateGeometry)
    /// for a zero axis, and the other errors of [`Self::translate`]. The
    /// structure is then unchanged.
    pub fn rotate(
        &mut self,
        selection: &AtomSelection,
        origin: Point3,
        axis: Vector3,
        angle: Angle,
    ) -> Result<(), GeometryError> {
        let angle = angle.as_radians();
        if !origin.is_finite() || !axis.is_finite() {
            return Err(GeometryError::non_finite_motion());
        }
        if !angle.is_finite() {
            return Err(GeometryError::invalid_target());
        }
        // Scale first so any finite nonzero axis, including subnormal and very
        // large components, can be normalized without norm overflow.
        let scale = axis.x.abs().max(axis.y.abs()).max(axis.z.abs());
        if scale == 0.0 {
            return Err(GeometryError::degenerate_geometry());
        }
        let axis = measure::normalized(axis / scale)?;
        let motion = Motion::rotation(origin, axis, angle);
        let staged = stage(self, selection, &[], |point| motion.apply(point))?;
        publish(self, &staged)
    }

    /// Moves the selected atoms by a rigid transform. The cell, velocities, and
    /// forces stay, even when every atom is selected;
    /// [`GeometryMut::apply_rigid_transform`](super::GeometryMut::apply_rigid_transform)
    /// through [`Structure::geometry_mut`] moves the whole structure with them.
    ///
    /// # Errors
    ///
    /// [`GeometryErrorKind::TopologyMismatch`](crate::diagnostics::GeometryErrorKind::TopologyMismatch)
    /// for a selection of another topology layout, and
    /// [`GeometryErrorKind::NumericalFailure`](crate::diagnostics::GeometryErrorKind::NumericalFailure)
    /// when a moved position is not finite. The structure is then unchanged.
    pub fn transform_atoms(
        &mut self,
        selection: &AtomSelection,
        transform: &RigidTransform,
    ) -> Result<(), GeometryError> {
        let staged = stage(self, selection, &[], |point| {
            transform.transform_point(point)
        })?;
        publish(self, &staged)
    }
}

#[cfg(test)]
mod tests;
