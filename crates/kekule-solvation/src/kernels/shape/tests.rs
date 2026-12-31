use kekule_core::math::{Point3, Vector3};

use super::shape;
use crate::kernels::test_support::{
    assert_gradients_close, assert_relative, cluster, numerical_gradient,
};

#[test]
fn a_sphere_has_its_radius_as_size() {
    let x = [Point3::new(3.0, -2.0, 1.0)];
    assert_relative(shape(&x, &[0.2], 1.0, None), 5.0, 1e-14);
    assert_eq!(shape(&[], &[], 1.0, None), 0.0);
}

/// Two spheres of 0.2 nm at 1 nm: `I = diag(2.56e-4, 4.256e-3, 4.256e-3)`.
#[test]
fn two_spheres_match_the_worked_example() {
    let x = [Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)];
    let size = 1.0 / shape(&x, &[0.2; 2], 1.0, None);
    assert_relative(size, 0.510_446_872_200, 1e-11);
}

#[test]
fn gradient_matches_finite_differences_far_from_the_origin() {
    let x: Vec<Point3> = cluster(9, 0.6)
        .into_iter()
        .map(|p| p + Vector3::new(5.0, -3.0, 8.0))
        .collect();
    let radius: Vec<f64> = (0..9).map(|i| 0.12 + 0.01 * f64::from(i)).collect();
    let mut gradient = vec![Vector3::zero(); 9];
    let energy = shape(&x, &radius, -70.0, Some(&mut gradient));
    assert_eq!(energy, shape(&x, &radius, -70.0, None));
    let expected = numerical_gradient(&x, |x| shape(x, &radius, -70.0, None));
    assert_gradients_close(&gradient, &expected, 1e-7);
}
