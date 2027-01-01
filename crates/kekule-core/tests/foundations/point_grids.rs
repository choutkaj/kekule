//! Point grids: cutoff searches over open boxes and periodic cells, and how
//! they reuse, bound, and reject what they bin.

use kekule_core::diagnostics::GeometryError;
use kekule_core::math::{bounding_box, Lattice, PeriodicCell, Point3, PointGrid, Vector3};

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

#[test]
fn finds_exactly_the_points_within_the_cutoff() {
    let points = (0..200)
        .map(|i| {
            let i = f64::from(i);
            Point3::new((i * 0.37).sin() * 2.0, (i * 0.11).cos() * 2.0, i * 0.01)
        })
        .collect::<Vec<_>>();
    let low = Point3::new(-2.0, -2.0, 0.0);
    let high = Point3::new(2.0, 2.0, 2.0);
    let mut grid = PointGrid::default();
    grid.build(points.iter().copied().zip(0usize..), (low, high), 0.3, 0);
    let within = within(0.3);
    for candidate in &points {
        let mut found = near(&grid, candidate, &within);
        found.sort_unstable();
        let expected = (0..points.len())
            .filter(|&index| within(candidate, &points[index]))
            .collect::<Vec<_>>();
        assert_eq!(found, expected);
        assert!(grid.any_near(candidate, |point, _| within(candidate, point)));
    }
    let far = Point3::new(9.0, 9.0, 9.0);
    assert!(!grid.any_near(&far, |point, _| within(&far, point)));
}

/// A distant point keeps cells cutoff-sized: a candidate meets only its
/// neighbours, not every point the outlier's box would share a cell
/// with.
#[test]
fn a_distant_point_keeps_the_search_local() {
    let mut points = (0..10_000)
        .map(|i| Point3::new(f64::from(i) * 10.0, 0.0, 0.0))
        .collect::<Vec<_>>();
    points.push(Point3::new(1.0e15, 0.0, 0.0));
    let mut grid = PointGrid::default();
    grid.build(
        points.iter().copied().zip(0usize..),
        bounding_box(points.iter().copied()),
        5.0,
        points.len(),
    );
    for candidate in &points[..100] {
        let mut visited = 0;
        grid.for_each_near(candidate, |_, _| visited += 1);
        assert!(visited <= 5, "{visited}");
    }
}

/// Far from the box's corner, rounding of cell coordinates can carry a
/// contact past an adjacent cell; searches reach far enough to find it.
#[test]
fn far_contacts_are_found_despite_rounding() {
    let mut random = Lcg(11);
    for offset in [1.0e9, 1.0e12, 1.0e14] {
        let mut points = vec![Point3::origin()];
        for _ in 0..200 {
            let x = offset + (random.unit() * 64.0).floor() * 1.000_001;
            points.push(Point3::new(x, random.unit(), 0.0));
            points.push(Point3::new(x + 1.0, random.unit(), 0.0));
        }
        let within = within(1.0);
        let mut grid = PointGrid::default();
        grid.build(
            points.iter().copied().zip(0usize..),
            bounding_box(points.iter().copied()),
            1.0,
            0,
        );
        for candidate in &points {
            let mut found = near(&grid, candidate, &within);
            found.sort_unstable();
            let expected = (0..points.len())
                .filter(|&index| within(candidate, &points[index]))
                .collect::<Vec<_>>();
            assert_eq!(found, expected, "{offset} {candidate:?}");
        }
    }
}

/// A subnormal cutoff still bins every point at a finite cell.
#[test]
fn subnormal_cutoffs_find_their_contacts() {
    let points = [Point3::origin(), Point3::new(5.0e-321, 0.0, 0.0)];
    let mut grid = PointGrid::default();
    grid.build(
        points.iter().copied().zip(0usize..),
        bounding_box(points.iter().copied()),
        1.0e-320,
        0,
    );
    let within = within(1.0e-320);
    assert_eq!(near(&grid, &points[0], &within), [0, 1]);
    assert_eq!(near(&grid, &points[1], &within), [0, 1]);
}

#[test]
fn rebuilding_reuses_the_grid() {
    let mut grid = PointGrid::default();
    for (round, count) in [50usize, 0, 400, 3].into_iter().enumerate() {
        let points = (0..count)
            .map(|index| {
                let index = index as f64;
                Point3::new(index.sin(), index.cos() * 3.0, index * 1e-3)
            })
            .collect::<Vec<_>>();
        grid.build(
            points.iter().copied().zip(0..),
            bounding_box(points.iter().copied()),
            0.4,
            0,
        );
        assert_eq!(grid.len(), count);
        let within = within(0.4);
        for candidate in &points {
            let mut found = near(&grid, candidate, &within);
            found.sort_unstable();
            let expected = (0..count)
                .filter(|&index| within(candidate, &points[index]))
                .collect::<Vec<_>>();
            assert_eq!(found, expected, "{round}");
        }
    }
}

#[test]
fn near_cells_hold_every_point_within_the_cutoff_of_the_cell() {
    let mut random = Lcg(11);
    let points = (0..500)
        .map(|_| Point3::new(random.unit() * 6.0, random.unit() * 6.0, random.unit()))
        .collect::<Vec<_>>();
    for cutoff in [0.1, 0.7, 2.0] {
        let mut grid = PointGrid::default();
        grid.build(
            points.iter().map(|&point| (point, ())),
            bounding_box(points.iter().copied()),
            cutoff,
            0,
        );
        for candidate in &points {
            let mut near = Vec::new();
            grid.near_cell(grid.cell(candidate).unwrap(), |point| {
                near.push(*point);
                false
            });
            for point in &points {
                if (*candidate - *point).norm() <= cutoff {
                    assert!(near.contains(point), "{cutoff}");
                }
            }
        }
    }
}

#[test]
fn periodic_grids_reject_points_they_cannot_wrap() {
    let lattice = lattices().remove(0);
    assert_eq!(
        PointGrid::<()>::periodic(&lattice, 0.0).unwrap_err(),
        GeometryError::cell_numerical_failure()
    );
    let mut grid = PointGrid::periodic(&lattice, 0.5).unwrap();
    let far = Point3::new(1.0e20, 0.0, 0.0);
    assert_eq!(
        grid.insert(far, ()).unwrap_err(),
        GeometryError::cell_numerical_failure()
    );
    assert!(grid.is_empty());
    grid.insert(Point3::origin(), ()).unwrap();
    assert_eq!(
        grid.try_any_near(&far, |_, ()| Ok::<_, GeometryError>(true)),
        Err(GeometryError::cell_numerical_failure())
    );
    assert!(!grid.any_near(&far, |_, ()| true));
    assert!(grid.any_near(&Point3::new(0.1, 0.0, 0.0), |_, ()| true));
}
