use kekule_core::math::{Point3, Vector3};

use super::Cells;
use crate::kernels::test_support::cluster;

const MARGIN: f64 = 0.03;

fn sorted_partners(grid_atoms: usize, x: &[Point3], radius: &[f64]) -> Vec<Vec<usize>> {
    let mut cells = Cells::default();
    cells.bin_above(grid_atoms, x, radius, MARGIN);
    assert_eq!(cells.counts.is_some(), x.len() > grid_atoms);
    (0..x.len())
        .map(|i| {
            let mut partners = Vec::new();
            cells.partners(i, x, radius, MARGIN, |j| partners.push(j));
            partners.sort_unstable();
            partners
        })
        .collect()
}

#[test]
fn the_grid_finds_the_partners_of_the_full_scan() {
    let radius: Vec<f64> = (0..200).map(|i| 0.2 + 0.001 * f64::from(i % 40)).collect();
    for edge in [1.2, 4.0, 60.0] {
        let x = cluster(200, edge);
        assert_eq!(
            sorted_partners(0, &x, &radius),
            sorted_partners(usize::MAX, &x, &radius),
            "{edge}"
        );
    }
}

#[test]
fn atoms_on_a_line_and_far_apart_are_found() {
    // A row of touching atoms and one 1 km away, which must not need a cell
    // for every half nanometer in between.
    let mut x: Vec<Point3> = (0..50)
        .map(|i| Point3::new(0.3 * f64::from(i), 0.0, 0.0))
        .collect();
    x.push(Point3::new(0.0, 1e12, 0.0) + Vector3::new(0.0, 0.0, 1.0));
    let radius = vec![0.3; 51];
    let partners = sorted_partners(0, &x, &radius);
    assert_eq!(partners, sorted_partners(usize::MAX, &x, &radius));
    assert_eq!(partners[10], [8, 9, 11, 12]);
    assert!(partners[50].is_empty());
}
