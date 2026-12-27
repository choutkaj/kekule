use std::f64::consts::{FRAC_PI_2, PI};

use kekule::math::{
    angle, centroid, dihedral, fit_plane, principal_axes, weighted_centroid, CellParameters,
    Lattice, Matrix3, PeriodicCell, PeriodicCellError, Point3, RigidTransform, RigidTransformError,
    Vector3,
};
use kekule::units::{Quantity, ANGSTROM, CANONICAL_ANGLE_UNIT, DEGREE, KELVIN, NANOMETER};

#[test]
fn vector_norm_preserves_representable_extreme_magnitudes() {
    for scale in [1e-200, 1.0, 1e200] {
        let norm = Vector3::new(3.0 * scale, -4.0 * scale, 0.0).norm();
        assert!((norm / (5.0 * scale) - 1.0).abs() < 1e-15);
    }
    for magnitude in [f64::from_bits(1), f64::MIN_POSITIVE, f64::MAX] {
        assert_eq!(Vector3::new(0.0, 0.0, magnitude).norm(), magnitude);
    }
    assert_eq!(Vector3::zero().norm(), 0.0);
}

#[test]
fn a_cell_has_an_origin_its_center_and_equality_include() {
    let cell = PeriodicCell::orthorhombic(
        Quantity::new(Vector3::new(1.0, 2.0, 3.0), NANOMETER),
        [true; 3],
    )
    .unwrap();
    assert!(cell.is_at_coordinate_origin());
    assert_eq!(cell.center().into_value(), Point3::new(0.5, 1.0, 1.5));
    let placed = cell
        .with_origin(Quantity::new(Point3::new(1.0, 0.0, -2.0), NANOMETER))
        .unwrap();
    assert!(!placed.is_at_coordinate_origin());
    assert_eq!(placed.origin().into_value(), Point3::new(1.0, 0.0, -2.0));
    assert_eq!(placed.center().into_value(), Point3::new(1.5, 1.0, -0.5));
    assert_ne!(placed, cell);
    assert_eq!(placed.vectors(), cell.vectors());
    assert!(matches!(
        cell.with_origin(Quantity::new(Point3::new(f64::NAN, 0.0, 0.0), NANOMETER)),
        Err(PeriodicCellError::NonFiniteOrigin)
    ));
    assert!(matches!(
        cell.with_origin(Quantity::new(Point3::origin(), KELVIN)),
        Err(PeriodicCellError::Unit(_))
    ));
    let lattice = Lattice::new(placed).unwrap();
    let fractional = lattice
        .fractional_point(Quantity::new(Point3::new(1.5, 1.0, -0.5), NANOMETER))
        .unwrap();
    assert!(fractional.iter().all(|value| (value - 0.5).abs() < 1e-15));
}

/// Deterministic numbers in [-1, 1), by SplitMix64.
struct Numbers(u64);

impl Numbers {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^= z >> 31;
        (z >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    }

    fn vector(&mut self, scale: f64) -> Vector3 {
        Vector3::new(self.next(), self.next(), self.next()) * scale
    }

    /// A rotation of any axis and angle, from a random unit quaternion, and a
    /// translation of up to 10 nm along each axis.
    fn transform(&mut self) -> RigidTransform {
        let [w, x, y, z] = loop {
            let q = [self.next(), self.next(), self.next(), self.next()];
            let norm = q.iter().map(|value| value * value).sum::<f64>().sqrt();
            if (0.1..=1.0).contains(&norm) {
                break q.map(|value| value / norm);
            }
        };
        let rotation = Matrix3::from_columns(
            Vector3::new(
                1.0 - 2.0 * (y * y + z * z),
                2.0 * (x * y + w * z),
                2.0 * (x * z - w * y),
            ),
            Vector3::new(
                2.0 * (x * y - w * z),
                1.0 - 2.0 * (x * x + z * z),
                2.0 * (y * z + w * x),
            ),
            Vector3::new(
                2.0 * (x * z + w * y),
                2.0 * (y * z - w * x),
                1.0 - 2.0 * (x * x + y * y),
            ),
        );
        RigidTransform::new(rotation, Quantity::new(self.vector(10.0), NANOMETER)).unwrap()
    }
}

fn assert_same_motion(left: RigidTransform, right: RigidTransform, tolerance: f64) {
    let probes = [
        Point3::origin(),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
    ];
    for probe in probes {
        let distance = (left.transform_point(probe) - right.transform_point(probe)).norm();
        assert!(distance <= tolerance, "{probe:?} differs by {distance}");
    }
}

#[test]
fn composition_applies_its_argument_first() {
    let mut numbers = Numbers(1);
    for _ in 0..200 {
        let (outer, inner) = (numbers.transform(), numbers.transform());
        let both = outer.compose(inner).unwrap();
        let point = Point3::origin() + numbers.vector(10.0);
        let vector = numbers.vector(10.0);
        let stepwise = outer.transform_point(inner.transform_point(point));
        assert!((both.transform_point(point) - stepwise).norm() < 1e-13);
        let turned = outer.transform_vector(inner.transform_vector(vector));
        assert!((both.transform_vector(vector) - turned).norm() < 1e-13);
        // Two random motions do not commute.
        let swapped = inner.compose(outer).unwrap();
        assert!((swapped.transform_point(point) - stepwise).norm() > 1e-6);
    }
}

#[test]
fn rigid_transforms_form_a_group() {
    let mut numbers = Numbers(2);
    let identity = RigidTransform::identity();
    assert_eq!(identity.inverse(), Ok(identity));
    assert_eq!(identity.compose(identity), Ok(identity));
    for _ in 0..200 {
        let [a, b, c] = [(); 3].map(|()| numbers.transform());
        assert_same_motion(a.compose(identity).unwrap(), a, 1e-14);
        assert_same_motion(identity.compose(a).unwrap(), a, 1e-14);
        assert_same_motion(
            a.compose(b).unwrap().compose(c).unwrap(),
            a.compose(b.compose(c).unwrap()).unwrap(),
            1e-13,
        );
        let inverse = a.inverse().unwrap();
        assert_same_motion(a.compose(inverse).unwrap(), identity, 1e-13);
        assert_same_motion(inverse.compose(a).unwrap(), identity, 1e-13);
        assert_same_motion(inverse.inverse().unwrap(), a, 1e-13);
        // The inverse of a composition undoes the last motion first.
        assert_same_motion(
            a.compose(b).unwrap().inverse().unwrap(),
            b.inverse().unwrap().compose(inverse).unwrap(),
            1e-13,
        );
    }
}

#[test]
fn long_compositions_stay_rigid() {
    // As far from orthonormal as a rotation may be stated: the error of each
    // step would add up without correction.
    let stretch = 1.0 + 4.0e-11;
    let (sin, cos) = 0.1_f64.sin_cos();
    let rough = RigidTransform::new(
        Matrix3::from_columns(
            Vector3::new(cos, sin, 0.0) * stretch,
            Vector3::new(-sin, cos, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
        ),
        Quantity::new(Vector3::zero(), NANOMETER),
    )
    .unwrap();
    let mut chain = RigidTransform::identity();
    for _ in 0..10_000 {
        chain = rough.compose(chain).unwrap();
    }
    for column in chain.rotation().columns() {
        assert!((column.norm() - 1.0).abs() < 1e-15);
    }
    assert!((chain.rotation().determinant() - 1.0).abs() < 1e-15);
    let angle = Point3::new((1000.0_f64).cos(), (1000.0_f64).sin(), 0.0);
    let turned = chain.transform_point(Point3::new(1.0, 0.0, 0.0));
    assert!((turned - angle).norm() < 1e-6);
}

#[test]
fn an_overflowing_translation_is_refused() {
    let far = |x: f64, y: f64| {
        let translation = Quantity::new(Vector3::new(x, y, 0.0), NANOMETER);
        RigidTransform::new(Matrix3::identity(), translation).unwrap()
    };
    assert_eq!(
        far(f64::MAX, 0.0).compose(far(f64::MAX, 0.0)),
        Err(RigidTransformError::NonFinite)
    );
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let turned = RigidTransform::new(
        Matrix3::from_columns(
            Vector3::new(half, -half, 0.0),
            Vector3::new(half, half, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
        ),
        Quantity::new(Vector3::new(f64::MAX, -f64::MAX, 0.0), NANOMETER),
    )
    .unwrap();
    assert_eq!(turned.inverse(), Err(RigidTransformError::NonFinite));
}

fn radians(value: Option<Quantity<f64>>) -> f64 {
    let value = value.expect("the angle is defined");
    assert_eq!(value.unit(), CANONICAL_ANGLE_UNIT);
    value.into_value()
}

#[test]
fn angles_are_atan2_values_missing_only_without_a_direction() {
    let vertex = Point3::new(1.0, 1.0, 1.0);
    let x = vertex + Vector3::new(2.0, 0.0, 0.0);
    let y = vertex + Vector3::new(0.0, 3.0, 0.0);
    assert_eq!(radians(angle(x, vertex, y)), FRAC_PI_2);
    assert_eq!(radians(angle(x, vertex, x)), 0.0);
    assert_eq!(
        radians(angle(x, vertex, vertex - Vector3::new(1.0, 0.0, 0.0))),
        PI
    );
    // atan2 keeps a tiny angle that acos of a rounded cosine loses.
    let tiny = 1e-9;
    let near = vertex + Vector3::new(1.0, tiny, 0.0);
    assert!((radians(angle(x, vertex, near)) / tiny - 1.0).abs() < 1e-6);
    assert_eq!(angle(vertex, vertex, x), None);
    assert_eq!(angle(x, vertex, Point3::new(f64::NAN, 0.0, 0.0)), None);
}

#[test]
fn dihedrals_follow_the_iupac_sign_and_need_noncollinear_triples() {
    let [a, b, c] = [
        Point3::new(0.0, 1.0, 0.0),
        Point3::origin(),
        Point3::new(1.0, 0.0, 0.0),
    ];
    assert_eq!(radians(dihedral(a, b, c, Point3::new(1.0, 1.0, 0.0))), 0.0);
    assert_eq!(radians(dihedral(a, b, c, Point3::new(1.0, -1.0, 0.0))), PI);
    // Looking along b->c, d a quarter turn clockwise of a is positive.
    assert_eq!(
        radians(dihedral(a, b, c, Point3::new(1.0, 0.0, 1.0))),
        FRAC_PI_2
    );
    assert_eq!(
        radians(dihedral(a, b, c, Point3::new(1.0, 0.0, -1.0))),
        -FRAC_PI_2
    );
    assert_eq!(dihedral(a, b, b, c), None);
    assert_eq!(dihedral(Point3::new(-1.0, 0.0, 0.0), b, c, a), None);
    assert_eq!(dihedral(a, b, c, Point3::new(2.0, 0.0, 0.0)), None);
    // Nearly collinear points still have a dihedral.
    let bent = Point3::new(-1.0, 1e-9, 0.0);
    assert!(radians(dihedral(bent, b, c, Point3::new(1.0, 0.0, 1.0))).is_finite());
}

#[test]
fn normalized_vectors_have_unit_length_or_none() {
    let unit = Vector3::new(3.0, 4.0, 0.0).normalized().unwrap();
    assert_eq!(unit, Vector3::new(0.6, 0.8, 0.0));
    let subnormal = Vector3::new(f64::from_bits(1), 0.0, 0.0);
    assert_eq!(subnormal.normalized(), Some(Vector3::new(1.0, 0.0, 0.0)));
    assert_eq!(Vector3::zero().normalized(), None);
    assert_eq!(Vector3::new(f64::INFINITY, 0.0, 0.0).normalized(), None);
}

#[test]
fn centroids_average_points_and_weights() {
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(1.0, 3.0, -3.0),
    ];
    assert_eq!(centroid(points), Some(Point3::new(1.0, 1.0, -1.0)));
    assert_eq!(centroid([]), None);
    let weighted = points.into_iter().zip([1.0, 1.0, 0.0]);
    assert_eq!(
        weighted_centroid(weighted),
        Some(Point3::new(1.0, 0.0, 0.0))
    );
    assert_eq!(weighted_centroid([(points[0], 0.0)]), None);
    assert_eq!(weighted_centroid([(points[0], f64::INFINITY)]), None);
}

#[test]
fn symmetric_eigen_orders_values_and_returns_orthonormal_vectors() {
    let matrix = Matrix3::from_columns(
        Vector3::new(4.0, 1.0, 0.5),
        Vector3::new(1.0, 3.0, 0.25),
        Vector3::new(0.5, 0.25, 1.0),
    );
    let eigen = matrix.symmetric_eigen().unwrap();
    let values = eigen.values();
    assert!(values[0] >= values[1] && values[1] >= values[2]);
    assert!((values.iter().sum::<f64>() - 8.0).abs() < 1e-12);
    let vectors = eigen.vectors();
    for (value, vector) in values.into_iter().zip(vectors) {
        assert!((vector.norm() - 1.0).abs() < 1e-12);
        let residual = matrix.transform_vector(vector) - vector * value;
        assert!(residual.norm() < 1e-12, "{residual:?}");
    }
    assert!(vectors[0].dot(vectors[1]).abs() < 1e-12);
    assert_eq!(
        Matrix3::identity().symmetric_eigen().unwrap().values(),
        [1.0; 3]
    );
    let infinite = Matrix3::from_columns(
        Vector3::new(f64::INFINITY, 0.0, 0.0),
        Vector3::zero(),
        Vector3::zero(),
    );
    assert_eq!(infinite.symmetric_eigen(), None);
}

#[test]
fn principal_axes_follow_the_spread_and_planes_need_two_directions() {
    // A line in the xy plane, spread a little in z by an even function of
    // the position along it, so the spread does not tilt the line.
    let points = (-4..=4)
        .map(|i: i32| {
            let t = f64::from(i);
            let z = if i % 2 == 0 { 0.1 } else { -0.1 };
            Point3::new(t, 2.0 * t, z)
        })
        .collect::<Vec<_>>();
    let axes = principal_axes(&points).unwrap();
    let [major, second, normal] = axes.axes();
    let along = Vector3::new(1.0, 2.0, 0.0).normalized().unwrap();
    assert!((major.dot(along).abs() - 1.0).abs() < 1e-12);
    assert!((second.z.abs() - 1.0).abs() < 1e-12);
    assert!((major.cross(second).dot(normal) - 1.0).abs() < 1e-12);
    let variances = axes.variances();
    assert!(variances[0] > variances[1] && variances[1] > variances[2]);
    assert!(variances[2] < 1e-12);
    assert_eq!(axes.centroid(), centroid(points.iter().copied()).unwrap());

    let plane = fit_plane(&points).unwrap();
    let across = Vector3::new(-2.0, 1.0, 0.0).normalized().unwrap();
    assert!((plane.normal().dot(across).abs() - 1.0).abs() < 1e-12);
    assert!(plane.signed_distance(points[3]).abs() < 1e-12);

    let line = (0..4)
        .map(|i| Point3::new(f64::from(i), 0.5 * f64::from(i), 0.0))
        .collect::<Vec<_>>();
    assert!(principal_axes(&line).is_some());
    assert_eq!(fit_plane(&line), None);
    assert_eq!(fit_plane(&points[..2]), None);
    assert_eq!(principal_axes(&[]), None);
}

#[test]
fn point_and_vector_arithmetic_preserves_meaning() {
    let a = Point3::new(1.0, 2.0, 3.0);
    let b = Point3::new(4.0, 6.0, 8.0);
    let displacement = b - a;
    assert_eq!(displacement, Vector3::new(3.0, 4.0, 5.0));
    assert_eq!(a + displacement, b);
    assert_eq!(b - displacement, a);
}

#[test]
fn periodic_cells_validate_units_axes_and_volume() {
    let cell = PeriodicCell::orthorhombic(
        Quantity::new(Vector3::new(1.0, 2.0, 3.0), NANOMETER),
        [true; 3],
    )
    .unwrap();
    assert!(cell.is_orthorhombic());
    assert_eq!(
        cell.vectors().value(),
        &[
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 2.0, 0.0),
            Vector3::new(0.0, 0.0, 3.0)
        ]
    );
    assert_eq!(cell.vectors().unit(), NANOMETER);
    assert_eq!(
        PeriodicCell::new(
            Quantity::new(
                [
                    Vector3::new(1.0, 0.0, 0.0),
                    Vector3::new(2.0, 0.0, 0.0),
                    Vector3::new(0.0, 0.0, 1.0)
                ],
                ANGSTROM
            ),
            [true; 3]
        ),
        Err(PeriodicCellError::DegenerateVectors)
    );
}

#[test]
fn cell_parameters_round_trip_through_the_standard_orientation() {
    let parameters = |values: [f64; 6]| CellParameters {
        lengths: Quantity::new([values[0], values[1], values[2]], ANGSTROM),
        angles: Quantity::new([values[3], values[4], values[5]], DEGREE),
    };
    for expected in [
        [20.0, 30.0, 40.0, 90.0, 90.0, 90.0],
        [30.0, 30.0, 30.0, 60.0, 60.0, 90.0],
    ] {
        let cell = PeriodicCell::from_parameters(parameters(expected)).unwrap();
        assert_eq!(cell.is_orthorhombic(), expected[3..] == [90.0; 3]);
        let actual = cell.to_parameters().unwrap();
        assert_eq!(actual.angles.unit(), DEGREE);
        let lengths = actual.lengths.into_value();
        let angles = actual.angles.into_value();
        // Lengths pass through the canonical nanometre unit.
        for (actual, expected) in lengths.into_iter().chain(angles).zip(expected) {
            assert!((actual - expected).abs() < 1e-12, "{actual} != {expected}");
        }
    }
    let box_ =
        PeriodicCell::from_parameters(parameters([20.0, 30.0, 40.0, 90.0, 90.0, 90.0])).unwrap();
    let partial = PeriodicCell::new(box_.vectors(), [true, true, false]).unwrap();
    assert_eq!(
        partial.to_parameters(),
        Err(PeriodicCellError::PartiallyPeriodic)
    );
    let rotated = PeriodicCell::new(
        Quantity::new(
            [
                Vector3::new(0.0, 2.0, 0.0),
                Vector3::new(-2.0, 0.0, 0.0),
                Vector3::new(0.0, 0.0, 2.0),
            ],
            ANGSTROM,
        ),
        [true; 3],
    )
    .unwrap();
    assert_eq!(
        rotated.to_parameters(),
        Err(PeriodicCellError::NonstandardOrientation)
    );
    for invalid in [
        [-20.0, 30.0, 40.0, 90.0, 90.0, 90.0],
        [20.0, 0.0, 40.0, 90.0, 90.0, 90.0],
        [20.0, 30.0, f64::NAN, 90.0, 90.0, 90.0],
        [20.0, 30.0, 40.0, 0.0, 90.0, 90.0],
        [20.0, 30.0, 40.0, 90.0, 180.0, 90.0],
        [20.0, 30.0, 40.0, 90.0, 90.0, 270.0],
    ] {
        assert_eq!(
            PeriodicCell::from_parameters(parameters(invalid)),
            Err(PeriodicCellError::InvalidParameters),
            "{invalid:?}"
        );
    }
}

#[test]
fn rigid_transform_rejects_scaling() {
    let scaled = Matrix3::from_columns(
        Vector3::new(2.0, 0.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
    );
    assert_eq!(
        RigidTransform::new(scaled, Quantity::new(Vector3::zero(), NANOMETER)),
        Err(RigidTransformError::NonRigidRotation)
    );
}
