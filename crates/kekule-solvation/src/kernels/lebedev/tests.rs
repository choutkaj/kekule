use kekule_core::math::Vector3;

use super::grid;

#[test]
fn the_grid_has_unit_vectors_and_positive_normalized_weights() {
    let grid = grid();
    assert_eq!((grid.points.len(), grid.weights.len()), (194, 194));
    assert!(grid.points.iter().all(|p| (p.norm() - 1.0).abs() < 1e-12));
    assert!(grid.weights.iter().all(|&w| w > 0.0));
    assert!((grid.weights.iter().sum::<f64>() - 1.0).abs() < 1e-12);
}

/// Averages of polynomials over the sphere, up to the grid's degree.
#[test]
fn the_grid_integrates_polynomials() {
    let grid = grid();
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
        (mean(|p| (p.x * p.y * p.z).powi(2)), 1.0 / 105.0),
        (mean(|p| p.x.powi(22)), 1.0 / 23.0),
    ] {
        assert!((found - expected).abs() < 1e-12, "{found} {expected}");
    }
}
