//! Placement at stored tetrahedral centers. Where a placement decides a
//! center's configuration, as the hydrogen of a center drawn flat, it
//! realizes the stored one; a configuration the atoms already contradict is
//! left as found.
use super::Placement;
use crate::build::placement::stereo_placement;
use crate::build::placement::unit;
use crate::diagnostics::AnalysisError;
use kekule_chem::stereo::cleanup::tetrahedral_orientation_from_points;
use kekule_core::math::{Point3, Vector3};
use kekule_core::stereo::{StereoCarrier, TetrahedralOrientation};
use kekule_core::topology::AtomIndex;
use kekule_core::topology::StoredCenter;

#[cfg(doc)]
use crate::diagnostics::AnalysisErrorKind;

/// Directions within this of a plane, as the sine of their angle to it,
/// lie in it.
const PLANE_TOLERANCE: f64 = 1.0e-6;

impl Placement<'_> {
    /// The specified tetrahedral stereo stored at `atom` that a placement
    /// there must realize, its atoms at `point`: `None` when it has none, or
    /// when those atoms contradict it, which a placement then leaves as it
    /// is.
    pub(super) fn center_to_realize(
        &self,
        atom: AtomIndex,
        point: impl Fn(AtomIndex) -> Point3,
    ) -> Result<Option<StoredCenter>, AnalysisError> {
        let Some(stored) = self
            .topology
            .stored_center(atom)
            .map_err(AnalysisError::edit)?
        else {
            return Ok(None);
        };
        let found = configuration(&stored, point(atom), point, None);
        Ok(found
            .is_none_or(|found| found == stored.orientation)
            .then_some(stored))
    }

    /// Of `directions`, unit directions from `atom`, those along which a new
    /// atom that takes the place of its `taken` carrier, an implicit hydrogen
    /// or a lone pair, realizes its stored configuration
    /// ([`Self::center_to_realize`]), in their order; all of them when there
    /// is none to realize or it has no such carrier. When none does and the
    /// atom's neighbors lie in one plane with it, as a center drawn flat,
    /// the directions mirrored through that plane are tried.
    ///
    /// # Errors
    ///
    /// [`AnalysisErrorKind::StereoPlacement`] when no direction realizes it.
    pub(super) fn realizing_directions(
        &self,
        atom: AtomIndex,
        directions: Vec<Vector3>,
        taken: StereoCarrier,
    ) -> Result<Vec<Vector3>, AnalysisError> {
        let point = |other: AtomIndex| self.point(other);
        let Some(stored) = self
            .center_to_realize(atom, point)?
            .filter(|stored| stored.carriers.contains(&taken))
        else {
            return Ok(directions);
        };
        let center = point(atom);
        let realizing = |directions: &[Vector3]| {
            directions
                .iter()
                .copied()
                .filter(|direction| {
                    configuration(&stored, center, point, Some((taken, center + *direction)))
                        == Some(stored.orientation)
                })
                .collect::<Vec<_>>()
        };
        let found = realizing(&directions);
        if !found.is_empty() {
            return Ok(found);
        }
        let neighbors = self
            .topology
            .require_neighbors(atom)
            .map_err(AnalysisError::edit)?
            .map(point)
            .collect::<Vec<_>>();
        let mirrored = neighbor_plane(center, &neighbors)
            .map(|normal| {
                let mirrored = directions
                    .iter()
                    .map(|direction| reflect(*direction, normal))
                    .collect::<Vec<_>>();
                realizing(&mirrored)
            })
            .unwrap_or_default();
        if mirrored.is_empty() {
            return Err(stereo_placement(atom));
        }
        Ok(mirrored)
    }
}

/// The configuration of `stored` around `center`, its atoms at `point`,
/// and with `placed`, the atom that takes the place of its implicit
/// hydrogen or lone pair at a point; `None` when the points leave it
/// undecided. An implicit hydrogen or lone pair without a point stands at
/// the center, which has the sign of a ligand opposite the others.
pub(super) fn configuration(
    stored: &StoredCenter,
    center: Point3,
    point: impl Fn(AtomIndex) -> Point3,
    placed: Option<(StereoCarrier, Point3)>,
) -> Option<TetrahedralOrientation> {
    let [a, b, c, d] = stored.carriers.map(|carrier| match (carrier, placed) {
        (StereoCarrier::Atom(atom), _) => point(atom),
        (carrier, Some((taken, at))) if carrier == taken => at,
        _ => center,
    });
    tetrahedral_orientation_from_points([center, a, b, c, d])
}

/// Whether placing the atom that takes the implicit hydrogen's place of
/// `stored` at `hydrogen` contradicts it.
pub(super) fn contradicts(
    stored: &StoredCenter,
    center: Point3,
    point: impl Fn(AtomIndex) -> Point3,
    hydrogen: Option<Point3>,
) -> bool {
    let placed = hydrogen.map(|at| (StereoCarrier::ImplicitHydrogen, at));
    configuration(stored, center, point, placed).is_some_and(|found| found != stored.orientation)
}

/// The unit normal of the plane through `center` that holds every point of
/// `neighbors`, when there is one plane: two or more neighbors, not all on
/// one line through the center.
pub(super) fn neighbor_plane(center: Point3, neighbors: &[Point3]) -> Option<Vector3> {
    let directions = neighbors
        .iter()
        .filter_map(|point| unit(*point - center))
        .collect::<Vec<_>>();
    let normal = directions.iter().enumerate().find_map(|(index, first)| {
        directions[index + 1..]
            .iter()
            .map(|second| first.cross(*second))
            .find(|cross| cross.norm() > 1.0e-3)
            .and_then(unit)
    })?;
    directions
        .iter()
        .all(|direction| direction.dot(normal).abs() <= PLANE_TOLERANCE)
        .then_some(normal)
}

/// `direction` mirrored through the plane with unit `normal`.
pub(super) fn reflect(direction: Vector3, normal: Vector3) -> Vector3 {
    direction - normal * (2.0 * direction.dot(normal))
}
