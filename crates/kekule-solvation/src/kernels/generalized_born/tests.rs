use kekule_core::math::{Point3, Vector3};

use super::{energy, Adjoints};
use crate::kernels::test_support::{
    assert_gradients_close, assert_relative, cluster, numerical_gradient,
};

const ZETA: f64 = 1.028;

/// An uncharged atom among charged ones.
const CHARGES: [f64; 7] = [0.4, -0.7, 0.0, 0.9, -0.3, 0.2, -0.6];
const BORN: [f64; 7] = [0.13, 0.17, 0.2, 0.15, 0.31, 0.12, 0.25];

#[test]
fn sums_every_ordered_pair_and_self_term() {
    let x = cluster(7, 0.7);
    let mut expected = 0.0;
    for i in 0..7 {
        for j in 0..7 {
            let r = (x[i] - x[j]).norm();
            let a = (BORN[i] * BORN[j]).sqrt();
            let f = r + a * (1.0 + ZETA * r / (16.0 * a)).powi(-16);
            expected += -69.0 * CHARGES[i] * CHARGES[j] / f;
        }
    }
    let found = energy(&x, &CHARGES, &BORN, ZETA, -69.0, None);
    assert_relative(found, expected, 1e-12);
}

#[test]
fn derivatives_match_finite_differences() {
    let x = cluster(7, 0.7);
    let value = |x: &[Point3], born: &[f64]| energy(x, &CHARGES, born, ZETA, -69.0, None);
    let mut gradient = vec![Vector3::zero(); 7];
    let mut born_adjoint = vec![0.0; 7];
    let with_gradient = energy(
        &x,
        &CHARGES,
        &BORN,
        ZETA,
        -69.0,
        Some(Adjoints {
            gradient: &mut gradient,
            born: &mut born_adjoint,
        }),
    );
    assert_eq!(with_gradient, value(&x, &BORN));
    let expected = numerical_gradient(&x, |x| value(x, &BORN));
    assert_gradients_close(&gradient, &expected, 1e-7);
    for (i, found) in born_adjoint.into_iter().enumerate() {
        let moved = |step: f64| {
            let mut born = BORN;
            born[i] += step;
            value(&x, &born)
        };
        let expected = (moved(1e-6) - moved(-1e-6)) / 2e-6;
        assert!((found - expected).abs() < 1e-4, "{i}: {found} {expected}");
    }
}
