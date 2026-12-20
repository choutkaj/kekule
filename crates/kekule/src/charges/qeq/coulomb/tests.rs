use super::SlaterDensity;

/// The repulsion by quadrature of its definition: the first density's charge
/// in the second's potential, averaged over spheres about the first nucleus.
fn quadrature(first: SlaterDensity, second: SlaterDensity, distance: f64) -> f64 {
    let simpson = |from: f64, to: f64, intervals: usize, f: &dyn Fn(f64) -> f64| {
        let h = (to - from) / intervals as f64;
        (0..=intervals)
            .map(|k| {
                let weight = match k {
                    0 => 1.0,
                    k if k == intervals => 1.0,
                    k if k % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                weight * f(from + h * k as f64)
            })
            .sum::<f64>()
            * h
            / 3.0
    };
    let shell = |r: f64| {
        if r == 0.0 {
            return 0.0;
        }
        let x = first.decay * r;
        let factorial: f64 = (1..=first.order).map(|k| k as f64).product();
        let charge = first.decay * x.powi(first.order as i32) * (-x).exp() / factorial;
        let potential = simpson((distance - r).abs(), distance + r, 60, &|s| {
            if s == 0.0 {
                0.0
            } else {
                s * second.potential(s)
            }
        });
        charge * potential / (2.0 * r * distance)
    };
    let end = distance + (40.0 + 3.0 * first.order as f64) / first.decay;
    simpson(0.0, distance, 400, &shell) + simpson(distance, end, 1600, &shell)
}

#[test]
fn the_closed_form_is_the_integral_for_every_kind_of_pair() {
    for (n, a, m, b, distance) in [
        (1, 1.0698, 2, 0.87, 1.8),
        (2, 0.8715, 2, 0.8716, 2.6),
        (7, 0.7, 1, 1.07, 3.0),
        (6, 0.57, 5, 1.09, 6.0),
        (3, 0.4, 3, 2.0, 0.5),
        (7, 1.2, 7, 1.2, 4.0),
    ] {
        let (first, second) = (SlaterDensity::new(n, a), SlaterDensity::new(m, b));
        let closed = first.repulsion(second, distance);
        let numeric = quadrature(first, second, distance);
        assert!(
            (closed - numeric).abs() < 1e-8,
            "{n}s {a} with {m}s {b} at {distance}: {closed} and {numeric}"
        );
    }
}

#[test]
fn two_1s_densities_repel_as_the_textbook_formula_says() {
    let density = SlaterDensity::new(1, 1.3);
    for distance in [0.01, 0.5, 1.4, 5.0, 20.0] {
        let x: f64 = 1.3 * distance;
        let expected = 1.3 / x
            * (1.0 - (1.0 + 11.0 / 8.0 * x + 0.75 * x * x + x * x * x / 6.0) * (-2.0 * x).exp());
        let value = density.repulsion(density, distance);
        assert!((value - expected).abs() < 1e-12, "{value} and {expected}");
    }
}

/// The formula treats its two densities differently, so agreement under
/// exchange checks it over the whole range of shells and distances.
#[test]
fn the_repulsion_is_symmetric_and_falls_to_one_over_r() {
    for n in 1..=7 {
        for m in 1..=7 {
            for (a, b) in [(0.42, 1.42), (0.9, 0.9), (0.9, 0.900_000_1), (1.1, 0.6)] {
                let (first, second) = (SlaterDensity::new(n, a), SlaterDensity::new(m, b));
                let mut closer = f64::INFINITY;
                for distance in [1e-3, 0.1, 1.0, 2.5, 6.0, 15.0, 40.0, 70.0, 200.0] {
                    let value = first.repulsion(second, distance);
                    let exchanged = second.repulsion(first, distance);
                    assert!(
                        (value - exchanged).abs() < 1e-11,
                        "{n}s {a} with {m}s {b} at {distance}: {value} and {exchanged}"
                    );
                    assert!(value < closer && value <= 1.0 / distance * (1.0 + 1e-12));
                    closer = value;
                }
                assert_eq!(closer, 1.0 / 200.0);
            }
        }
    }
}

/// The repulsion of an ns density with itself at one centre, per unit of
/// orbital exponent, from exact rational integrals.
#[test]
fn coincident_densities_have_their_one_centre_repulsion() {
    for (shell, expected) in [
        (1, 5.0 / 8.0),
        (2, 93.0 / 256.0),
        (3, 793.0 / 3_072.0),
        (4, 26_333.0 / 131_072.0),
        (5, 43_191.0 / 262_144.0),
        (6, 1_172_755.0 / 8_388_608.0),
        (7, 28_539_857.0 / 234_881_024.0),
    ] {
        let density = SlaterDensity::new(shell, 1.0);
        assert!((density.repulsion(density, 0.0) - expected).abs() < 1e-8);
    }
}
