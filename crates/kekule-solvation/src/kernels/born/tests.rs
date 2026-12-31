use kekule_core::math::{Point3, Vector3};

use super::{chain, descreening, radii, BornParameters, BornState, KEPT_PAIR_ATOMS};
use crate::kernels::test_support::{
    assert_gradients_close, assert_relative, cluster, numerical_gradient,
};

fn parameters(radius: Vec<f64>, factor: f64) -> BornParameters {
    let reduced: Vec<f64> = radius.iter().map(|r| r - 0.009).collect();
    BornParameters {
        screening: reduced.iter().map(|a| factor * a).collect(),
        radius,
        reduced,
        obc: [1.0, 0.8, 4.85],
        scale: 1.0,
    }
}

/// The integral as the module documentation defines it.
fn definition(r: f64, a: f64, s: f64) -> f64 {
    if a >= r + s {
        return 0.0;
    }
    let l = a.max((r - s).abs());
    let u = r + s;
    let g = 1.0 / l - 1.0 / u
        + 0.25 * r * (1.0 / (u * u) - 1.0 / (l * l))
        + (l / u).ln() / (2.0 * r)
        + s * s / (4.0 * r) * (1.0 / (l * l) - 1.0 / (u * u));
    if a < s - r {
        g + 2.0 * (1.0 / a - 1.0 / l)
    } else {
        g
    }
}

/// Distances and radii on every branch: outside, overlap, engulfed with and
/// without its series, and an atom that holds the whole sphere.
const CASES: [(f64, f64, f64); 8] = [
    (1.0, 0.191, 0.1528),
    (0.4, 0.11, 0.13),
    (0.2, 0.15, 0.12),
    (0.1, 0.14, 0.2),
    (0.15, 0.1, 0.4),
    (0.05, 0.1, 0.3),
    (0.02, 0.1, 0.3),
    (0.05, 0.3, 0.1),
];

#[test]
fn pair_integrals_follow_their_definition_on_every_branch() {
    for (r, a, s) in CASES {
        let (g, slope) = descreening::<true>(r, a, s);
        assert!((g - definition(r, a, s)).abs() < 1e-11, "{r} {a} {s}");
        let h = 1e-6 * r;
        let numerical = (definition(r + h, a, s) - definition(r - h, a, s)) / (2.0 * h);
        assert!(
            (slope * r - numerical).abs() <= 1e-4 * numerical.abs().max(1.0),
            "{r} {a} {s}: {} {numerical}",
            slope * r
        );
        assert_eq!(descreening::<false>(r, a, s), (g, 0.0));
    }
}

#[test]
fn pair_integrals_are_smooth_across_the_branches() {
    // Overlap to outside, overlap to engulfed, and engulfed to its series.
    for (r, a, s) in [(0.3, 0.1, 0.2), (0.1, 0.2, 0.3), (0.03, 0.1, 0.3)] {
        let (below, slope_below) = descreening::<true>(r * (1.0 - 1e-12), a, s);
        let (above, slope_above) = descreening::<true>(r * (1.0 + 1e-12), a, s);
        assert_relative(below, above, 1e-10);
        assert_relative(slope_below, slope_above, 1e-8);
    }
}

/// Two ions of 0.2 nm at 1 nm; by hand, see `MODEL.md`.
#[test]
fn two_ions_match_the_worked_example() {
    let x = [Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)];
    let mut state = BornState::default();
    radii(&x, &parameters(vec![0.2; 2], 0.8), true, &mut state).unwrap();
    for (&b, &slope) in state.radii.iter().zip(&state.slope) {
        assert_relative(b, 0.191_042_622_462, 1e-11);
        assert_relative(slope, 0.182_418_329_102, 1e-11);
    }
}

#[test]
fn a_lone_atom_keeps_its_reduced_radius_and_a_buried_one_is_bounded() {
    let mut state = BornState::default();
    radii(
        &[Point3::new(0.0, 0.0, 0.0)],
        &parameters(vec![0.2], 0.8),
        false,
        &mut state,
    )
    .unwrap();
    assert_relative(state.radii[0], 0.191, 1e-14);
    // Far more descreening than a molecule has: tanh saturates.
    let x = cluster(60, 0.3);
    radii(&x, &parameters(vec![0.2; 60], 3.0), true, &mut state).unwrap();
    let bound = 0.2 * 0.191 / 0.009;
    for (&b, &slope) in state.radii.iter().zip(&state.slope) {
        assert!(b <= bound * (1.0 + 1e-14) && slope.is_finite());
    }
}

/// `sum_i w_i B_i` for uneven weights, and its gradient by the chain rule.
fn weighted(x: &[Point3], parameters: &BornParameters, keep: bool) -> (f64, Vec<Vector3>) {
    let weights: Vec<f64> = (0..x.len()).map(|i| 1.0 + (i % 5) as f64).collect();
    let mut state = BornState::default();
    radii(x, parameters, keep, &mut state).unwrap();
    let sum = state.radii.iter().zip(&weights).map(|(b, w)| b * w).sum();
    let mut gradient = vec![Vector3::zero(); x.len()];
    chain(x, parameters, &weights, &mut state, &mut gradient);
    (sum, gradient)
}

#[test]
fn chain_rule_matches_finite_differences() {
    let x = cluster(12, 0.6);
    let parameters = parameters((0..12).map(|i| 0.12 + 0.007 * f64::from(i)).collect(), 0.9);
    let (_, gradient) = weighted(&x, &parameters, true);
    let expected = numerical_gradient(&x, |x| weighted(x, &parameters, false).0);
    assert_gradients_close(&gradient, &expected, 1e-7);
}

#[test]
fn recomputed_pair_slopes_give_the_same_result() {
    let x = cluster(30, 1.0);
    let parameters_30 = parameters(vec![0.15; 30], 0.8);
    assert_eq!(
        weighted(&x, &parameters_30, true),
        weighted(&x, &parameters_30, false)
    );
    // Above the limit, they are never kept.
    let n = KEPT_PAIR_ATOMS + 1;
    let mut state = BornState::default();
    let x = cluster(n, 3.0);
    radii(&x, &parameters(vec![0.15; n], 0.8), true, &mut state).unwrap();
    assert!(state.pairs.is_empty());
}

#[test]
fn coincident_atoms_are_named() {
    let mut x = cluster(5, 0.6);
    x[4] = x[2];
    let parameters = parameters(vec![0.15; 5], 0.8);
    let found = radii(&x, &parameters, true, &mut BornState::default());
    assert_eq!(found, Err([2, 4]));
}
