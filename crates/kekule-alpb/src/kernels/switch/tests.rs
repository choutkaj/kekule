use super::switch;

const W: f64 = 0.03;

#[test]
fn values_and_slopes_join_at_the_ends_and_the_middle() {
    assert_eq!(switch(-W, W), (0.0, 0.0));
    assert_eq!(switch(-1.0, W), (0.0, 0.0));
    assert_eq!(switch(W, W), (1.0, 0.0));
    assert_eq!(switch(1.0, W), (1.0, 0.0));
    let (value, slope) = switch(0.0, W);
    assert!((value - 0.5).abs() < 1e-15);
    assert!((slope - 0.75 / W).abs() < 1e-12);
}

#[test]
fn follows_the_cubic_and_its_derivative() {
    for i in -99..100 {
        let u = W * f64::from(i) / 100.0;
        let (value, slope) = switch(u, W);
        let cubic = 0.5 + 0.75 * u / W - 0.25 * (u / W).powi(3);
        assert!((value - cubic).abs() < 1e-15, "{u}");
        let derivative = 0.75 / W - 0.75 * u * u / W.powi(3);
        assert!((slope - derivative).abs() < 1e-12, "{u}");
    }
}

#[test]
fn positive_values_never_round_to_zero() {
    let (value, _) = switch(-W * (1.0 - 1e-15), W);
    assert!(value > 0.0);
}
