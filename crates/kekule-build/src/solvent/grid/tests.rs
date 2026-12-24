use super::*;
use kekule::math::PeriodicCell;
use kekule::units::NANOMETER;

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

/// The canonical-unit forms of the lattice's public operations.
fn cartesian(lattice: &Lattice, fractional: [f64; 3]) -> Vector3 {
    lattice.cartesian(fractional).into_value()
}

fn minimum_image(lattice: &Lattice, delta: Vector3) -> Vector3 {
    lattice
        .minimum_image(Quantity::new(delta, CANONICAL_LENGTH_UNIT))
        .unwrap()
        .into_value()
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
    .map(|basis| {
        Lattice::new(PeriodicCell::new(Quantity::new(basis, NANOMETER), [true; 3]).unwrap())
            .unwrap()
    })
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
            let mut grid = PeriodicGrid::new(&lattice, cutoff).unwrap();
            let bins = grid.bins;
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
                let point = Point3::origin() + cartesian(&lattice, fractional);
                grid.insert(point, points.len()).unwrap();
                points.push(point);
            }
            assert_eq!(grid.len(), points.len());
            let distance = |a: Point3, b: Point3| minimum_image(&lattice, a - b).norm();
            for (index, &candidate) in points.iter().enumerate() {
                let query = if index % 2 == 0 {
                    candidate
                } else {
                    Point3::origin() + cartesian(&lattice, [random.unit() * 4.0 - 2.0, 0.5, 1.0])
                };
                let mut visited = Vec::new();
                let found = grid
                    .try_any_near(&query, |point, index| {
                        assert_eq!(*point, points[index]);
                        visited.push(index);
                        Ok::<_, PeriodicCellError>(false)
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
                        Ok::<_, PeriodicCellError>(hit)
                    })
                    .unwrap();
                assert_eq!(any, first.is_some());
                assert_eq!(stopped, first);
            }
        }
    }
}

#[test]
fn periodic_grids_reject_points_they_cannot_wrap() {
    let lattice = lattices().remove(0);
    assert_eq!(
        PeriodicGrid::<()>::new(&lattice, 0.0).unwrap_err(),
        PeriodicCellError::NumericalFailure
    );
    let mut grid = PeriodicGrid::new(&lattice, 0.5).unwrap();
    let far = Point3::new(1.0e20, 0.0, 0.0);
    assert_eq!(
        grid.insert(far, ()).unwrap_err(),
        PeriodicCellError::NumericalFailure
    );
    assert_eq!(grid.len(), 0);
    grid.insert(Point3::origin(), ()).unwrap();
    assert_eq!(
        grid.try_any_near(&far, |_, ()| Ok::<_, PeriodicCellError>(true)),
        Err(PeriodicCellError::NumericalFailure)
    );
    assert_eq!(
        grid.try_any_near(&Point3::new(0.1, 0.0, 0.0), |_, ()| {
            Ok::<_, PeriodicCellError>(true)
        }),
        Ok(true)
    );
}
