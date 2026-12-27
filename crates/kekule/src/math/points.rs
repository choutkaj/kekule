//! Kernels over bare points: angles, dihedrals, centroids, principal axes
//! and fitted planes.

use super::{Matrix3, Point3, Vector3};
use crate::units::{Quantity, CANONICAL_ANGLE_UNIT};

/// How small the second principal variance of points may be, relative to the
/// first, before they span no plane.
const PLANE_RELATIVE_TOLERANCE: f64 = 1.0e-12;

/// The angle `a`–`vertex`–`b` at `vertex`, from 0 to π, in the canonical
/// angle unit (radians).
///
/// The value is `atan2(|u × v|, u · v)` of the unit arms `u` and `v`, which
/// stays accurate near 0 and π.
///
/// `None` when an arm has zero or non-finite length: `a` or `b` coincides
/// with `vertex`, or a coordinate is not finite. This is the degeneracy rule
/// of [`dihedral`] too: a value is missing only where a vector it needs has
/// no direction, and an angle close to a degenerate one is still returned.
///
/// ```
/// use kekule::math::{angle, Point3};
///
/// let right = angle(
///     Point3::new(1.0, 0.0, 0.0),
///     Point3::origin(),
///     Point3::new(0.0, 2.0, 0.0),
/// );
/// assert_eq!(right.map(|angle| angle.into_value()), Some(std::f64::consts::FRAC_PI_2));
/// assert_eq!(angle(Point3::origin(), Point3::origin(), Point3::new(1.0, 0.0, 0.0)), None);
/// ```
pub fn angle(a: Point3, vertex: Point3, b: Point3) -> Option<Quantity<f64>> {
    let u = (a - vertex).normalized()?;
    let v = (b - vertex).normalized()?;
    Some(Quantity::new(
        u.cross(v).norm().atan2(u.dot(v)),
        CANONICAL_ANGLE_UNIT,
    ))
}

/// The signed dihedral angle `a`–`b`–`c`–`d` about `b`–`c`, from −π to π, in
/// the canonical angle unit (radians).
///
/// With the unit bond vectors `u`, `v` and `w` and the unit normals
/// `n₀ = u × v` and `n₁ = v × w`, the value is
/// `atan2((n₀ × n₁) · v, n₀ · n₁)`: positive when, looking along `b`→`c`,
/// `d` lies clockwise of `a`, as in the IUPAC convention.
///
/// `None` by the degeneracy rule of [`angle`]: when two consecutive points
/// coincide, three consecutive points are exactly collinear, or a coordinate
/// is not finite. Nearly collinear points still give a value, which then
/// depends sensitively on the input.
///
/// ```
/// use kekule::math::{dihedral, Point3};
///
/// let trans = dihedral(
///     Point3::new(0.0, 1.0, 0.0),
///     Point3::origin(),
///     Point3::new(1.0, 0.0, 0.0),
///     Point3::new(1.0, -1.0, 0.0),
/// );
/// assert_eq!(trans.map(|angle| angle.into_value()), Some(std::f64::consts::PI));
/// ```
pub fn dihedral(a: Point3, b: Point3, c: Point3, d: Point3) -> Option<Quantity<f64>> {
    let u = (b - a).normalized()?;
    let v = (c - b).normalized()?;
    let w = (d - c).normalized()?;
    let n0 = u.cross(v).normalized()?;
    let n1 = v.cross(w).normalized()?;
    Some(Quantity::new(
        n0.cross(n1).dot(v).atan2(n0.dot(n1)),
        CANONICAL_ANGLE_UNIT,
    ))
}

/// The mean of `points`; `None` when there are none.
///
/// ```
/// use kekule::math::{centroid, Point3};
///
/// let points = [Point3::new(0.0, 1.0, 2.0), Point3::new(2.0, -1.0, 4.0)];
/// assert_eq!(centroid(points), Some(Point3::new(1.0, 0.0, 3.0)));
/// assert_eq!(centroid([]), None);
/// ```
pub fn centroid(points: impl IntoIterator<Item = Point3>) -> Option<Point3> {
    let mut count = 0_usize;
    let mut sum = Vector3::zero();
    for point in points {
        sum += point - Point3::origin();
        count += 1;
    }
    (count > 0).then(|| Point3::origin() + sum / count as f64)
}

/// The mean of the points weighted by their weights, such as a center of
/// mass; `None` when the total weight is not finite and positive.
///
/// ```
/// use kekule::math::{weighted_centroid, Point3};
///
/// let points = [(Point3::origin(), 3.0), (Point3::new(4.0, 0.0, 0.0), 1.0)];
/// assert_eq!(weighted_centroid(points), Some(Point3::new(1.0, 0.0, 0.0)));
/// ```
pub fn weighted_centroid(points: impl IntoIterator<Item = (Point3, f64)>) -> Option<Point3> {
    let mut total = 0.0;
    let mut sum = Vector3::zero();
    for (point, weight) in points {
        sum += (point - Point3::origin()) * weight;
        total += weight;
    }
    (total.is_finite() && total > 0.0).then(|| Point3::origin() + sum / total)
}

/// The principal axes of points about their centroid, from
/// [`principal_axes`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PrincipalAxes {
    centroid: Point3,
    axes: [Vector3; 3],
    variances: [f64; 3],
}

impl PrincipalAxes {
    /// The centroid of the points, which the axes pass through.
    pub const fn centroid(&self) -> Point3 {
        self.centroid
    }

    /// The axes as a right-handed orthonormal frame: the direction of most
    /// spread first and the normal of the best-fitting plane last. The sign
    /// of the first two is arbitrary.
    pub const fn axes(&self) -> [Vector3; 3] {
        self.axes
    }

    /// The mean squared distance of the points from the centroid along each
    /// axis, in the squared unit of the points, largest first.
    pub const fn variances(&self) -> [f64; 3] {
        self.variances
    }
}

/// The principal axes of `points`: the eigenvectors of their covariance
/// about the centroid, by [`Matrix3::symmetric_eigen`].
///
/// `None` when there are no points or a coordinate is not finite. Points
/// that span no line or plane still have axes: the variances say how many
/// are meaningful, and the axes of equal variances are any orthonormal
/// directions spanning them.
///
/// ```
/// use kekule::math::{principal_axes, Point3, Vector3};
///
/// let points = [-2.0, -1.0, 1.0, 2.0].map(|x| Point3::new(x, 0.5 * x, 0.0));
/// let axes = principal_axes(&points).unwrap();
/// let along = Vector3::new(2.0, 1.0, 0.0).normalized().unwrap();
/// assert!((axes.axes()[0].dot(along).abs() - 1.0).abs() < 1e-12);
/// assert!(axes.variances()[1].abs() < 1e-12);
/// ```
pub fn principal_axes(points: &[Point3]) -> Option<PrincipalAxes> {
    let center = centroid(points.iter().copied())?;
    let mut sums = [[0.0_f64; 3]; 3];
    for point in points {
        let delta = *point - center;
        let delta = [delta.x, delta.y, delta.z];
        for (row, sum) in sums.iter_mut().enumerate() {
            for (column, entry) in sum.iter_mut().enumerate() {
                *entry += delta[row] * delta[column];
            }
        }
    }
    let count = points.len() as f64;
    let [a, b, c] = sums.map(|row| Vector3::new(row[0], row[1], row[2]) / count);
    let eigen = Matrix3::from_columns(a, b, c).symmetric_eigen()?;
    let [first, second, third] = eigen.vectors();
    let third = if first.cross(second).dot(third) < 0.0 {
        -third
    } else {
        third
    };
    Some(PrincipalAxes {
        centroid: center,
        axes: [first, second, third],
        variances: eigen.values().map(|value| value.max(0.0)),
    })
}

/// A plane through a point, with a unit normal, from [`fit_plane`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Plane {
    point: Point3,
    normal: Vector3,
}

impl Plane {
    /// A point on the plane.
    pub const fn point(&self) -> Point3 {
        self.point
    }

    /// The plane's unit normal.
    pub const fn normal(&self) -> Vector3 {
        self.normal
    }

    /// The distance of `point` from the plane, positive on the side the
    /// normal points to, in the unit of the points.
    pub fn signed_distance(&self, point: Point3) -> f64 {
        (point - self.point).dot(self.normal)
    }
}

/// The least-squares plane of `points`: through their centroid, normal to
/// their least principal axis.
///
/// `None` when [`principal_axes`] has none or the points span no plane:
/// fewer than three, or a second principal variance of at most 1e-12 times
/// the first, which collinear points have to rounding.
///
/// ```
/// use kekule::math::{fit_plane, Point3};
///
/// let square = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
///     .map(|(x, y)| Point3::new(x, y, 2.0));
/// let plane = fit_plane(&square).unwrap();
/// assert!((plane.normal().z.abs() - 1.0).abs() < 1e-12);
/// assert!(plane.signed_distance(Point3::new(5.0, 5.0, 2.0)).abs() < 1e-12);
/// assert_eq!(fit_plane(&square[..2]), None);
/// ```
pub fn fit_plane(points: &[Point3]) -> Option<Plane> {
    if points.len() < 3 {
        return None;
    }
    let axes = principal_axes(points)?;
    let [first, second, _] = axes.variances();
    (second > first * PLANE_RELATIVE_TOLERANCE).then(|| Plane {
        point: axes.centroid(),
        normal: axes.axes()[2],
    })
}
