use std::f64::consts::PI;

use kekule::math::{Point3, Vector3};

use super::{areas, Spheres, SurfaceScratch};
use crate::kernels::lebedev::grid;
use crate::kernels::test_support::{
    assert_gradients_close, assert_relative, cluster, numerical_gradient,
};

const W: f64 = 0.03;

fn spheres(radius: &[f64]) -> Spheres<'_> {
    Spheres {
        radius,
        smoothing: W,
        grid: grid(194).unwrap(),
    }
}

fn area_of(x: &[Point3], radius: &[f64]) -> Vec<f64> {
    let mut found = Vec::new();
    areas::<false>(
        x,
        spheres(radius),
        &mut SurfaceScratch::default(),
        |i, area, gradients| {
            assert_eq!(i, found.len());
            assert!(gradients.is_empty());
            found.push(area);
        },
    );
    found
}

#[test]
fn an_isolated_sphere_has_the_area_of_the_worked_example() {
    let x = [Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.65, 0.0)];
    for area in area_of(&x, &[0.31, 0.31]) {
        assert_relative(area, 1.209_890_162_75, 1e-11);
    }
}

#[test]
fn a_sphere_inside_another_is_buried() {
    let x = [Point3::new(0.0, 0.0, 0.0), Point3::new(0.05, 0.0, 0.0)];
    let found = area_of(&x, &[0.2, 0.4]);
    assert_eq!(found[0], 0.0);
    assert_relative(found[1], 4.0 * PI * (0.16 + W * W / 5.0), 1e-11);
}

/// The area of two overlapping spheres follows from the cap each loses.
#[test]
fn overlapping_spheres_lose_about_their_caps() {
    let (radius, distance) = (0.3, 0.35);
    let x = [Point3::new(0.0, 0.0, 0.0), Point3::new(0.2, 0.2, 0.207)];
    assert_relative((x[1] - x[0]).norm(), distance, 2e-3);
    let sharp = 2.0 * PI * radius * (radius + 0.5 * distance);
    for area in area_of(&x, &[radius; 2]) {
        assert_relative(area, sharp, 0.02);
    }
}

#[test]
fn gradients_match_finite_differences_and_leave_areas_unchanged() {
    let x = cluster(14, 0.7);
    let radius: Vec<f64> = (0..14).map(|i| 0.25 + 0.008 * f64::from(i)).collect();
    let weight = |i: usize| 1.0 + (i % 4) as f64;
    let mut gradient = vec![Vector3::zero(); 14];
    let mut found = Vec::new();
    areas::<true>(
        &x,
        spheres(&radius),
        &mut SurfaceScratch::default(),
        |i, area, slopes| {
            found.push(area);
            for &(j, slope) in slopes {
                gradient[j] += slope * weight(i);
                gradient[i] -= slope * weight(i);
            }
        },
    );
    assert_eq!(found, area_of(&x, &radius));
    let expected = numerical_gradient(&x, |x| {
        let areas = area_of(x, &radius).into_iter().enumerate();
        areas.map(|(i, area)| weight(i) * area).sum()
    });
    assert_gradients_close(&gradient, &expected, 1e-6);
}
