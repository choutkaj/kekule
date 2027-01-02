//! Distance, angle, dihedral, and contact measurements over structure views,
//! with the vector kernels that geometry edits share.

use crate::diagnostics::{GeometryError, TopologyMismatch};
use crate::math::{self, Point3, Vector3};
use crate::topology::{AtomIndex, AtomSelection};
use crate::units::{Angle, Length};

use crate::structure::StructureView;

/// Whether a measurement requires bonds between its atoms.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum ConnectivityCheck {
    /// Allow arbitrary atoms, without requiring bonds. This is the default.
    #[default]
    Unrestricted,
    /// Require A-B for distance, A-B and B-C for angle, and A-B, B-C, C-D for
    /// dihedral. Bond order is irrelevant. Atoms of different molecules, and an
    /// atom beside itself, are not bonded. Atoms that are not consecutive need
    /// not be bonded or distinct.
    ///
    /// The first pair without a bond, in argument order, is reported.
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

/// Measures the stored Cartesian distance between any two atoms. Coincident
/// atoms have distance zero; cells are ignored. [`distance_with`] can
/// require a bond A-B.
///
/// # Errors
///
/// [`GeometryError`] when an atom is missing or the distance is not finite.
pub fn distance<'v>(
    view: impl Into<StructureView<'v>>,
    a: AtomIndex,
    b: AtomIndex,
) -> Result<Length, GeometryError> {
    distance_with(view, a, b, ConnectivityCheck::Unrestricted)
}

/// [`distance`], with `connectivity` selecting whether a bond A-B is
/// required. Connectivity validation precedes geometric calculation.
///
/// # Errors
///
/// As [`distance`], and [`GeometryError`] when a required bond is missing.
pub fn distance_with<'v>(
    view: impl Into<StructureView<'v>>,
    a: AtomIndex,
    b: AtomIndex,
    connectivity: ConnectivityCheck,
) -> Result<Length, GeometryError> {
    let view = view.into();
    check_connectivity(view, &[a, b], connectivity)?;
    Ok(Length::from_nm(norm(point(view, b)? - point(view, a)?)?))
}

/// Measures the angle A-B-C of any three atoms, with B as vertex, in
/// [0, pi] radians, by [`math::angle`]. A zero-length arm is an error; a
/// straight angle is valid; cells are ignored. [`angle_with`] can require
/// bonds A-B and B-C.
///
/// # Errors
///
/// [`GeometryError`] when an atom is missing or an arm has no direction.
pub fn angle<'v>(
    view: impl Into<StructureView<'v>>,
    a: AtomIndex,
    b: AtomIndex,
    c: AtomIndex,
) -> Result<Angle, GeometryError> {
    angle_with(view, a, b, c, ConnectivityCheck::Unrestricted)
}

/// [`angle`], with `connectivity` selecting whether bonds A-B and B-C are
/// required. Connectivity validation precedes geometric calculation.
///
/// # Errors
///
/// As [`angle`], and [`GeometryError`] when a required bond is missing.
pub fn angle_with<'v>(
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

/// Measures the signed A-B-C-D dihedral of any four atoms in [-pi, pi]
/// radians, by [`math::dihedral`]. Zero-length bonds and collinear defining
/// triples are errors; cells are ignored. [`dihedral_with`] can require
/// bonds A-B, B-C, and C-D.
///
/// # Errors
///
/// [`GeometryError`] when an atom is missing or the geometry leaves the
/// dihedral undefined.
pub fn dihedral<'v>(
    view: impl Into<StructureView<'v>>,
    a: AtomIndex,
    b: AtomIndex,
    c: AtomIndex,
    d: AtomIndex,
) -> Result<Angle, GeometryError> {
    dihedral_with(view, a, b, c, d, ConnectivityCheck::Unrestricted)
}

/// [`dihedral`], with `connectivity` selecting whether bonds A-B, B-C, and
/// C-D are required. Connectivity validation precedes geometric calculation.
///
/// # Errors
///
/// As [`dihedral`], and [`GeometryError`] when a required bond is missing.
pub fn dihedral_with<'v>(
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

/// The atoms of `candidates` at most `cutoff` from any atom of `reference`. An
/// atom in both selections is always within, and an empty reference selects
/// nothing. Distances are compared without a tolerance.
///
/// For whole residues, call [`AtomSelection::expand_to_residues`] on the
/// result.
///
/// # Errors
///
/// [`GeometryErrorKind::TopologyMismatch`](crate::diagnostics::GeometryErrorKind::TopologyMismatch)
/// for a selection of another topology layout,
/// [`GeometryErrorKind::InvalidCutoff`](crate::diagnostics::GeometryErrorKind::InvalidCutoff)
/// for a cutoff that is negative or not finite, and
/// [`GeometryErrorKind::NumericalFailure`](crate::diagnostics::GeometryErrorKind::NumericalFailure)
/// when a distance leaves the range of `f64`.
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
