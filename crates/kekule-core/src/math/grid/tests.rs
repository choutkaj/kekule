use super::*;
use crate::math::{PeriodicCell, Vector3};

/// A deterministic linear congruential generator.
struct Lcg(u64);

impl Lcg {
    /// A value in `[0, 1)`.
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn within(cutoff: f64) -> impl Fn(&Point3, &Point3) -> bool {
    move |a, b| (*a - *b).norm() <= cutoff
}

/// The indexes `for_each_near` passes for `candidate`, in its order, of
/// the points `within` accepts.
fn near(
    grid: &PointGrid<usize>,
    candidate: &Point3,
    within: &impl Fn(&Point3, &Point3) -> bool,
) -> Vec<usize> {
    let mut found = Vec::new();
    grid.for_each_near(candidate, |point, index| {
        if within(candidate, point) {
            found.push(index);
        }
    });
    found
}

/// Dense and sparse grids find the same points in the same order: cells
/// x-major, then each cell's points in input order. Points sit on cell
/// boundaries and exactly at the cutoff.
#[test]
fn dense_and_sparse_grids_agree_with_brute_force_in_grid_order() {
    let mut random = Lcg(7);
    for (round, cutoff) in [0.0_f64, 0.25, 0.5, 1.0, 3.0].into_iter().enumerate() {
        let mut points = (0..300)
            .map(|_| {
                Point3::new(
                    random.unit() * 4.0,
                    random.unit() * 4.0,
                    random.unit() * 2.0,
                )
            })
            .collect::<Vec<_>>();
        // Grid-aligned points, their copies, and partners at the cutoff.
        for step in 0..20 {
            let at = f64::from(step) * cutoff.max(0.125);
            points.push(Point3::new(at, at * 0.5, 0.0));
            points.push(Point3::new(at, at * 0.5, 0.0));
            points.push(Point3::new(at + cutoff, at * 0.5, 0.0));
        }
        let bounds = bounding_box(points.iter().copied());
        let within = within(cutoff);
        let mut dense = PointGrid::default();
        dense.build(points.iter().copied().zip(0..), bounds, cutoff, 1 << 24);
        // A zero cutoff bins by a 2^50th of the box, too fine to index
        // densely.
        assert_eq!(dense.is_dense(), cutoff > 0.0, "{round}");
        assert_eq!(dense.is_direct(), cutoff > 0.0, "{round}");
        // A far point makes the box too large to index densely.
        let mut sparse_points = points.clone();
        sparse_points.push(Point3::new(1.0e7, -1.0e7, 1.0e7));
        let mut sparse = PointGrid::default();
        sparse.build(
            sparse_points.iter().copied().zip(0..),
            bounding_box(sparse_points.iter().copied()),
            cutoff,
            0,
        );
        assert!(!sparse.is_dense(), "{round}");
        for candidate in points.iter().chain(&[Point3::new(-0.5, 5.0, 1.0)]) {
            let found = near(&dense, candidate, &within);
            let mut expected = (0..points.len())
                .filter(|&index| within(candidate, &points[index]))
                .collect::<Vec<_>>();
            let cell = |index: usize| dense.cell(&points[index]).unwrap();
            expected.sort_by_key(|&index| (cell(index), index));
            assert_eq!(found, expected, "{round} {candidate:?}");
            // The far point never lies within the cutoff, so the sparse
            // grid's cells order the same points alike.
            let mut found = near(&sparse, candidate, &within);
            let cell = |index: usize| sparse.cell(&sparse_points[index]).unwrap();
            assert!(found
                .windows(2)
                .all(|pair| (cell(pair[0]), pair[0]) < (cell(pair[1]), pair[1])));
            found.sort_unstable();
            expected.sort_unstable();
            assert_eq!(found, expected, "{round} {candidate:?}");
        }
    }
}

/// A box with too many cells per point to keep each cell's first entry,
/// but few enough to index every cell, finds what brute force finds, in
/// grid order.
#[test]
fn scattered_points_index_every_cell_by_occupancy_in_grid_order() {
    let mut random = Lcg(13);
    let mut points = (0..60)
        .map(|_| {
            Point3::new(
                random.unit() * 30.0,
                random.unit() * 30.0,
                random.unit() * 30.0,
            )
        })
        .collect::<Vec<_>>();
    // Copies and partners at the cutoff, across cell boundaries.
    for index in 0..20 {
        let point = points[index];
        points.push(point);
        points.push(Point3::new(point.x + 1.0, point.y, point.z));
    }
    let within = within(1.0);
    let mut grid = PointGrid::default();
    grid.build(
        points.iter().copied().zip(0..),
        bounding_box(points.iter().copied()),
        1.0,
        1 << 24,
    );
    assert!(grid.is_dense());
    assert!(!grid.is_direct());
    for candidate in points.iter().chain(&[Point3::new(-0.5, 31.0, 15.0)]) {
        let mut expected = (0..points.len())
            .filter(|&index| within(candidate, &points[index]))
            .collect::<Vec<_>>();
        let cell = |index: usize| grid.cell(&points[index]).unwrap();
        expected.sort_by_key(|&index| (cell(index), index));
        assert_eq!(near(&grid, candidate, &within), expected, "{candidate:?}");
    }
}

fn lattices() -> Vec<Lattice> {
    [
        [
            Vector3::new(2.0, 0.0, 0.0),
            Vector3::new(0.0, 3.0, 0.0),
            Vector3::new(0.0, 0.0, 4.0),
        ],
        [
            Vector3::new(2.0, 0.2, 0.1),
            Vector3::new(1.7, 0.8, 0.2),
            Vector3::new(0.2, 0.3, 2.0),
        ],
        [
            Vector3::new(0.0, 2.0, 0.0),
            Vector3::new(3.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 4.0),
        ],
    ]
    .into_iter()
    .map(|basis| Lattice::new(PeriodicCell::new(basis, [true; 3]).unwrap()).unwrap())
    .collect()
}

/// Periodic searches find every minimum-image neighbor, in the order of
/// the wrapped cells around the candidate's, each visited once, then of
/// insertion. Points sit on bin boundaries and outside the home cell.
#[test]
fn periodic_grids_agree_with_brute_force() {
    let mut random = Lcg(3);
    for lattice in lattices() {
        // Cutoffs from many bins down to a single bin per axis.
        for cutoff in [0.05, 0.4, 0.9, 2.5] {
            let mut grid = PointGrid::periodic(&lattice, cutoff).unwrap();
            let Space::Periodic { bins, .. } = grid.space.clone() else {
                unreachable!()
            };
            let mut points = Vec::new();
            for index in 0..120 {
                let fractional = if index % 4 == 0 {
                    // On a bin boundary, in another image of the cell.
                    std::array::from_fn(|axis| {
                        (index as f64 % bins[axis] as f64) / bins[axis] as f64 + (index % 3) as f64
                            - 1.0
                    })
                } else {
                    [
                        random.unit() * 3.0 - 1.0,
                        random.unit(),
                        random.unit() * 2.0 - 1.0,
                    ]
                };
                let point = Point3::origin() + lattice.cartesian(fractional);
                grid.insert(point, points.len()).unwrap();
                points.push(point);
            }
            assert_eq!(grid.len(), points.len());
            let distance = |a: Point3, b: Point3| lattice.minimum_image(a - b).unwrap().norm();
            for (index, &candidate) in points.iter().enumerate() {
                let query = if index % 2 == 0 {
                    candidate
                } else {
                    Point3::origin() + lattice.cartesian([random.unit() * 4.0 - 2.0, 0.5, 1.0])
                };
                let mut visited = Vec::new();
                let found = grid
                    .try_any_near(&query, |point, index| {
                        assert_eq!(*point, points[index]);
                        visited.push(index);
                        Ok::<_, GeometryError>(false)
                    })
                    .unwrap();
                assert!(!found);
                // Each point is visited at most once, cells in order.
                let mut unique = visited.clone();
                unique.sort_unstable();
                unique.dedup();
                assert_eq!(unique.len(), visited.len());
                let mut near = visited
                    .iter()
                    .copied()
                    .filter(|&other| distance(query, points[other]) < cutoff)
                    .collect::<Vec<_>>();
                near.sort_unstable();
                let expected = (0..points.len())
                    .filter(|&other| distance(query, points[other]) < cutoff)
                    .collect::<Vec<_>>();
                assert_eq!(near, expected, "{cutoff} {query:?}");
                // An early exit stops at the first match in that order.
                let first = visited
                    .iter()
                    .copied()
                    .find(|&other| distance(query, points[other]) < cutoff);
                let mut stopped = None;
                let any = grid
                    .try_any_near(&query, |point, index| {
                        let hit = distance(query, *point) < cutoff;
                        if hit {
                            stopped = Some(index);
                        }
                        Ok::<_, GeometryError>(hit)
                    })
                    .unwrap();
                assert_eq!(any, first.is_some());
                assert_eq!(stopped, first);
            }
        }
    }
}
