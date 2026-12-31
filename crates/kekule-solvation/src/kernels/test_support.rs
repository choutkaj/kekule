//! Coordinates and finite differences for the kernel tests.

use kekule_core::math::{Point3, Vector3};

/// `n` deterministic pseudo-random points in a cube of edge `edge`, no two
/// closer than 0.05 nm.
pub(crate) fn cluster(n: usize, edge: f64) -> Vec<Point3> {
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut uniform = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let mut points: Vec<Point3> = Vec::new();
    while points.len() < n {
        let p = Point3::new(edge * uniform(), edge * uniform(), edge * uniform());
        if points.iter().all(|&other| (p - other).norm() > 0.05) {
            points.push(p);
        }
    }
    points
}

/// The gradient of `energy` at `x` by central differences.
pub(crate) fn numerical_gradient(
    x: &[Point3],
    mut energy: impl FnMut(&[Point3]) -> f64,
) -> Vec<Vector3> {
    const STEP: f64 = 1e-6;
    let mut moved = x.to_vec();
    let mut gradient = vec![Vector3::zero(); x.len()];
    for (i, gradient) in gradient.iter_mut().enumerate() {
        let mut slope = |direction: Vector3| {
            moved[i] = x[i] + direction * STEP;
            let above = energy(&moved);
            moved[i] = x[i] + direction * -STEP;
            let below = energy(&moved);
            moved[i] = x[i];
            (above - below) / (2.0 * STEP)
        };
        *gradient = Vector3::new(
            slope(Vector3::new(1.0, 0.0, 0.0)),
            slope(Vector3::new(0.0, 1.0, 0.0)),
            slope(Vector3::new(0.0, 0.0, 1.0)),
        );
    }
    gradient
}

/// Asserts that two gradients differ by at most `tolerance` of the norm of
/// the second.
#[track_caller]
pub(crate) fn assert_gradients_close(found: &[Vector3], expected: &[Vector3], tolerance: f64) {
    assert_eq!(found.len(), expected.len());
    let norm = |v: &[Vector3]| v.iter().map(|g| g.norm_squared()).sum::<f64>().sqrt();
    let difference: Vec<Vector3> = found.iter().zip(expected).map(|(&a, &b)| a - b).collect();
    let (difference, size) = (norm(&difference), norm(expected));
    assert!(size > 0.0, "the expected gradient is zero");
    assert!(
        difference <= tolerance * size,
        "gradients differ by {difference}, {} of the norm",
        difference / size
    );
}

/// Asserts a relative difference of at most `tolerance`.
#[track_caller]
pub(crate) fn assert_relative(found: f64, expected: f64, tolerance: f64) {
    assert!(
        (found - expected).abs() <= tolerance * expected.abs(),
        "{found} instead of {expected}"
    );
}
