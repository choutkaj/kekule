use super::*;
use kekule::math::{PeriodicCell, Vector3};
use kekule::units::NANOMETER;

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

#[test]
fn periodic_bins_match_exhaustive_search() {
    for basis in [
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
    ] {
        let geometry =
            Lattice::new(PeriodicCell::new(Quantity::new(basis, NANOMETER), [true; 3]).unwrap())
                .unwrap();
        for cutoff in [0.05, 0.4, 2.5] {
            let mut search = Neighbors::new(&geometry, cutoff).unwrap();
            let points: Vec<_> = (0..80)
                .map(|i| {
                    Point3::origin()
                        + cartesian(
                            &geometry,
                            [
                                (i * 7 % 79) as f64 / 79.0,
                                (i * 31 % 79) as f64 / 79.0,
                                (i * 13 % 79) as f64 / 79.0,
                            ],
                        )
                })
                .collect();
            for &point in &points {
                search.insert(point).unwrap();
            }
            for i in 0..95 {
                let query = Point3::origin()
                    + cartesian(
                        &geometry,
                        [i as f64 / 95.0 - 1.0, (i * 17 % 95) as f64 / 95.0, 1.999999],
                    );
                let mut observed = vec![];
                search
                    .any(query, |j, d| {
                        if d < cutoff {
                            observed.push(j);
                        }
                        false
                    })
                    .unwrap();
                observed.sort_unstable();
                let expected: Vec<_> = points
                    .iter()
                    .enumerate()
                    .filter_map(|(j, p)| {
                        (minimum_image(&geometry, query - *p).norm() < cutoff).then_some(j)
                    })
                    .collect();
                assert_eq!(observed, expected, "cutoff={cutoff}, query={query:?}");
            }
        }
    }
}

/// Packing's per-point cutoffs and incremental insertion, against an
/// exhaustive search over seeded points in several cell images.
#[test]
fn incremental_packing_matches_exhaustive_search() {
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut unit = move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let geometry = Lattice::new(
        PeriodicCell::new(
            Quantity::new(
                [
                    Vector3::new(2.2, 0.0, 0.0),
                    Vector3::new(0.9, 2.0, 0.0),
                    Vector3::new(0.3, -0.4, 1.8),
                ],
                NANOMETER,
            ),
            [true; 3],
        )
        .unwrap(),
    )
    .unwrap();
    let cutoffs: Vec<f64> = (0..150).map(|_| 0.1 + unit() * 0.3).collect();
    let max_cutoff = cutoffs.iter().copied().fold(0.0, f64::max);
    let mut search = Neighbors::new(&geometry, max_cutoff).unwrap();
    let mut accepted: Vec<Point3> = Vec::new();
    for _ in 0..600 {
        let point = Point3::origin()
            + cartesian(
                &geometry,
                [unit() * 3.0 - 1.0, unit() * 2.0 - 0.5, unit() * 3.0 - 2.0],
            );
        let observed = search
            .any(point, |index, distance| distance < cutoffs[index])
            .unwrap();
        let expected = accepted
            .iter()
            .enumerate()
            .any(|(index, other)| minimum_image(&geometry, point - *other).norm() < cutoffs[index]);
        assert_eq!(observed, expected, "{point:?}");
        if !observed && accepted.len() < cutoffs.len() {
            search.insert(point).unwrap();
            accepted.push(point);
        }
    }
    assert!(accepted.len() > 20);
}
