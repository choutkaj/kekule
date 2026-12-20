use kekule::math::Vector3;

use super::{grid, SIZES};

#[test]
fn grids_have_their_size_unit_vectors_and_normalized_weights() {
    for size in SIZES {
        let grid = grid(size).unwrap();
        assert_eq!((grid.points.len(), grid.weights.len()), (size, size));
        assert!(grid.points.iter().all(|p| (p.norm() - 1.0).abs() < 1e-12));
        assert!((grid.weights.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    }
    assert!(grid(100).is_none());
}

/// The integrals over the sphere of polynomials up to degree 6, which every
/// grid integrates exactly.
#[test]
fn grids_integrate_low_polynomials() {
    for size in SIZES {
        let grid = grid(size).unwrap();
        let mean = |f: fn(Vector3) -> f64| -> f64 {
            let values = grid.points.iter().zip(&grid.weights);
            values.map(|(&p, w)| w * f(p)).sum()
        };
        for (found, expected) in [
            (mean(|p| p.x), 0.0),
            (mean(|p| p.x * p.y), 0.0),
            (mean(|p| p.z * p.z), 1.0 / 3.0),
            (mean(|p| p.y.powi(4)), 1.0 / 5.0),
            (mean(|p| (p.x * p.y).powi(2)), 1.0 / 15.0),
            (mean(|p| p.x.powi(6)), 1.0 / 7.0),
            (mean(|p| (p.x * p.y * p.z).powi(2)), 1.0 / 105.0),
        ] {
            assert!((found - expected).abs() < 1e-12, "{size}: {found}");
        }
    }
}
