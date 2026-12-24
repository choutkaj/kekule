use kekule::math::{
    Lattice, Matrix3, PeriodicCell, PeriodicCellError, Point3, RigidTransform, RigidTransformError,
    Vector3,
};
use kekule::units::{Quantity, KELVIN, NANOMETER};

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

#[test]
fn core_periodic_kernel_checks_limits_and_shortest_skew_translation() {
    let cell = PeriodicCell::new(
        Quantity::new(
            [
                Vector3::new(2.0, 0.0, 0.0),
                Vector3::new(1.9, 0.3, 0.0),
                Vector3::new(0.0, 0.0, 2.0),
            ],
            NANOMETER,
        ),
        [true; 3],
    )
    .unwrap();
    let geometry = Lattice::new(cell).unwrap();
    assert!(
        (geometry.shortest_translation().unwrap().into_value().norm() - 0.1_f64.hypot(0.3)).abs()
            < 1e-12
    );
    assert!(matches!(
        geometry.minimum_image(Quantity::new(Vector3::new(f64::NAN, 0.0, 0.0), NANOMETER)),
        Err(PeriodicCellError::NumericalFailure)
    ));
    let bad = PeriodicCell::new(
        Quantity::new(
            [
                Vector3::new(1.0, 0.0, 0.0),
                Vector3::new(1.0, 1e-10, 0.0),
                Vector3::new(0.0, 0.0, 1.0),
            ],
            NANOMETER,
        ),
        [true; 3],
    )
    .unwrap();
    assert!(matches!(
        Lattice::new(bad).unwrap().shortest_translation(),
        Err(PeriodicCellError::LimitExceeded(limit))
            if limit.resource() == kekule::diagnostics::Resource::LatticeImages
                && limit.limit() == kekule::math::MAX_LATTICE_IMAGES
                && limit.observed() > limit.limit()
    ));
}
