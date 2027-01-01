//! Distance, angle, dihedral, and contact measurements over structure views,
//! with the vector kernels that geometry edits share.

use crate::diagnostics::{GeometryError, TopologyMismatch};
use crate::math::{self, Point3, Vector3};
use crate::topology::{AtomIndex, AtomSelection};
use crate::units::{Angle, Length};

use crate::structure::StructureView;

/// Optional topology validation for Cartesian measurements.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum ConnectivityCheck {
    /// Allow arbitrary atoms, without requiring bonds. This is the default.
    #[default]
    Unrestricted,
    /// Require A-B for distance, A-B and B-C for angle, and A-B, B-C, C-D
    /// for dihedral. Bond order is irrelevant. Different molecule instances
    /// and repeated consecutive atoms cannot satisfy this requirement.
    /// Nonconsecutive atoms need not be bonded or distinct.
    ///
    /// All atom IDs are validated before connectivity. The first missing pair
    /// in argument order is reported before any geometric calculation.
    ConsecutiveBonds,
}

fn point(view: StructureView<'_>, atom: AtomIndex) -> Result<Point3, GeometryError> {
    view.topology()
        .atom(atom)
        .ok_or_else(|| GeometryError::missing_atom(atom))?;
    Ok(view.positions().values()[atom.index()])
}

fn check_connectivity(
    view: StructureView<'_>,
    atoms: &[AtomIndex],
    connectivity: ConnectivityCheck,
) -> Result<(), GeometryError> {
    if connectivity == ConnectivityCheck::Unrestricted {
        return Ok(());
    }
    let topology = view.topology();
    for &atom in atoms {
        if topology.atom(atom).is_none() {
            return Err(GeometryError::missing_atom(atom));
        }
    }
    for pair in atoms.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let bonded = topology
            .neighbors(a)
            .ok_or_else(|| GeometryError::missing_atom(a))?
            .any(|neighbor| neighbor == b);
        if !bonded {
            return Err(GeometryError::not_bonded(a, b));
        }
    }
    Ok(())
}

pub(in crate::structure) fn norm(vector: Vector3) -> Result<f64, GeometryError> {
    let value = vector.norm();
    if !value.is_finite() {
        return Err(GeometryError::numerical_failure());
    }
    Ok(value)
}

pub(in crate::structure) fn normalized(vector: Vector3) -> Result<Vector3, GeometryError> {
    vector.normalized().ok_or_else(|| no_direction(&[vector]))
}

/// The error for a measurement that a vector without a direction leaves
/// undefined: a numerical failure where a length overflowed, otherwise
/// degenerate geometry.
fn no_direction(vectors: &[Vector3]) -> GeometryError {
    if vectors.iter().all(|vector| vector.norm().is_finite()) {
        GeometryError::degenerate_geometry()
    } else {
        GeometryError::numerical_failure()
    }
}

/// Measures the stored Cartesian distance. Coincident atoms have distance zero.
///
/// `connectivity` selects whether a bond A-B is required. Connectivity
/// validation precedes geometric calculation; cells are ignored.
pub fn distance<'v>(
    view: impl Into<StructureView<'v>>,
    a: AtomIndex,
    b: AtomIndex,
    connectivity: ConnectivityCheck,
) -> Result<Length, GeometryError> {
    let view = view.into();
    check_connectivity(view, &[a, b], connectivity)?;
    Ok(Length::from_nm(norm(point(view, b)? - point(view, a)?)?))
}

/// Measures the angle A-B-C, with B as vertex, in [0, pi] radians, by
/// [`math::angle`]. A zero-length arm is an error; a straight angle is valid.
///
/// `connectivity` selects whether bonds A-B and B-C are required.
/// Connectivity validation precedes geometric calculation; cells are ignored.
pub fn angle<'v>(
    view: impl Into<StructureView<'v>>,
    a: AtomIndex,
    b: AtomIndex,
    c: AtomIndex,
    connectivity: ConnectivityCheck,
) -> Result<Angle, GeometryError> {
    let view = view.into();
    check_connectivity(view, &[a, b, c], connectivity)?;
    Ok(Angle::from_radians(angle_points(
        point(view, a)?,
        point(view, b)?,
        point(view, c)?,
    )?))
}

pub(in crate::structure) fn angle_points(
    a: Point3,
    b: Point3,
    c: Point3,
) -> Result<f64, GeometryError> {
    math::angle(a, b, c)
        .map(Angle::as_radians)
        .ok_or_else(|| no_direction(&[a - b, c - b]))
}

/// Measures the signed A-B-C-D dihedral in [-pi, pi] radians, by
/// [`math::dihedral`]. Zero-length bonds and collinear defining triples are
/// errors.
///
/// `connectivity` selects whether bonds A-B, B-C, and C-D are required.
/// Connectivity validation precedes geometric calculation; cells are ignored.
pub fn dihedral<'v>(
    view: impl Into<StructureView<'v>>,
    a: AtomIndex,
    b: AtomIndex,
    c: AtomIndex,
    d: AtomIndex,
    connectivity: ConnectivityCheck,
) -> Result<Angle, GeometryError> {
    let view = view.into();
    check_connectivity(view, &[a, b, c, d], connectivity)?;
    let [a, b, c, d] = [
        point(view, a)?,
        point(view, b)?,
        point(view, c)?,
        point(view, d)?,
    ];
    Ok(Angle::from_radians(dihedral_points(a, b, c, d)?))
}

pub(in crate::structure) fn dihedral_points(
    a: Point3,
    b: Point3,
    c: Point3,
    d: Point3,
) -> Result<f64, GeometryError> {
    math::dihedral(a, b, c, d)
        .map(Angle::as_radians)
        .ok_or_else(|| no_direction(&[b - a, c - b, d - c]))
}

/// Selects candidate atoms at Cartesian distance **<= cutoff** from any
/// reference atom. Both selections must share the view's topology layout.
/// Overlapping candidate/reference atoms match even at zero cutoff. Empty
/// references produce an empty selection. The result is a static atom set for
/// this view; call again for each frame when membership should change.
/// Comparisons use canonical floating-point values without an added tolerance.
///
/// Whole-residue expansion is separate: call [`AtomSelection::expand_to_residues`]
/// on the result. Candidate restrictions apply before expansion.
pub fn within<'v>(
    view: impl Into<StructureView<'v>>,
    candidates: &AtomSelection,
    reference: &AtomSelection,
    cutoff: Length,
) -> Result<AtomSelection, GeometryError> {
    let view = view.into();
    let topology = view.shared_topology();
    for selection in [candidates, reference] {
        selection
            .ensure_compatible(&topology)
            .map_err(|_| GeometryError::topology_mismatch(TopologyMismatch::Selection))?;
    }
    let cutoff = cutoff.as_nm();
    if !cutoff.is_finite() || cutoff < 0.0 {
        return Err(GeometryError::invalid_distance_cutoff());
    }
    let points = reference
        .indices()
        .iter()
        .map(|&atom| point(view, atom))
        .collect::<Result<Vec<_>, _>>()?;
    let mut selected = Vec::new();
    if !points.is_empty() {
        // Candidates are measured up to the first missing one, which then
        // fails.
        let mut measured = Vec::new();
        let mut missing = None;
        for &atom in candidates.indices() {
            match point(view, atom) {
                Ok(p) => measured.push((atom, p)),
                Err(error) => {
                    missing = Some(error);
                    break;
                }
            }
        }
        // Coordinates this small keep every distance finite, so measuring
        // only the pairs a grid finds near selects the same atoms and fails
        // alike; few pairs are measured directly.
        let bounded = |p: &Point3| p.x.abs() <= 1e300 && p.y.abs() <= 1e300 && p.z.abs() <= 1e300;
        if measured.len().saturating_mul(points.len()) > 1024
            && points
                .iter()
                .chain(measured.iter().map(|(_, p)| p))
                .all(bounded)
        {
            let mut grid = crate::math::PointGrid::default();
            grid.build(
                points.iter().map(|&q| (q, ())),
                crate::math::bounding_box(points.iter().copied()),
                cutoff,
                measured.len(),
            );
            for &(atom, p) in &measured {
                if grid.any_near(&p, |q, ()| norm(p - *q).is_ok_and(|d| d <= cutoff)) {
                    selected.push(atom);
                }
            }
        } else {
            for &(atom, p) in &measured {
                for q in &points {
                    if norm(p - *q)? <= cutoff {
                        selected.push(atom);
                        break;
                    }
                }
            }
        }
        if let Some(error) = missing {
            return Err(error);
        }
    }
    Ok(AtomSelection::from_atoms(topology.clone(), selected)
        .expect("selected atoms are atoms of the view's topology"))
}
