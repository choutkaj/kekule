use super::*;

fn energy_of(f: impl Fn(&[Point3], &mut Gradients) -> Result<f64, Singular>, x: &[Point3]) -> f64 {
    f(x, &mut Gradients::None).unwrap()
}

fn check_gradient(
    f: impl Fn(&[Point3], &mut Gradients) -> Result<f64, Singular>,
    x: &[Point3],
    tolerance: f64,
) {
    let mut buffer = vec![Vector3::zero(); x.len()];
    let mut gradients = Gradients::Total(&mut buffer);
    let energy = f(x, &mut gradients).unwrap();
    assert_eq!(energy, energy_of(&f, x));
    let numerical = numerical_gradient(x, 1e-5, |moved| energy_of(&f, moved));
    assert_gradient(&buffer, &numerical, tolerance);
}

fn bent(theta: f64) -> [Point3; 3] {
    [
        p(0.13, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        p(0.11 * theta.cos(), 0.11 * theta.sin(), 0.02),
    ]
}

fn general(theta0: f64) -> CosineAngleForm {
    let (sin, cos) = theta0.sin_cos();
    let c2 = 1.0 / (4.0 * (sin * sin).max(1e-8));
    let c1 = -4.0 * c2 * cos;
    CosineAngleForm::General([c2 * (2.0 * cos * cos + 1.0), c1, c2])
}

#[test]
fn cosine_angle_forms_have_their_minima_and_exact_gradients() {
    use std::f64::consts::PI;
    let tetrahedral = 109.47_f64.to_radians();
    let forms = [
        (general(tetrahedral), tetrahedral),
        (CosineAngleForm::Periodic { n: 1, theta0: PI }, PI),
        (CosineAngleForm::Periodic { n: 2, theta0: PI }, PI),
        (
            CosineAngleForm::Periodic {
                n: 3,
                theta0: 2.0 * PI / 3.0,
            },
            2.0 * PI / 3.0,
        ),
        (
            CosineAngleForm::Periodic {
                n: 4,
                theta0: PI / 2.0,
            },
            PI / 2.0,
        ),
    ];
    for (form, minimum) in forms {
        let term = [CosineAngle {
            atoms: [0, 1, 2],
            k: 300.0,
            form: form.clone(),
        }];
        let f = |x: &[Point3], g: &mut Gradients| cosine_angles(&term, x, g);
        let flat = |theta: f64| {
            [
                p(0.1, 0.0, 0.0),
                p(0.0, 0.0, 0.0),
                p(0.1 * theta.cos(), 0.1 * theta.sin(), 0.0),
            ]
        };
        assert!(energy_of(f, &flat(minimum)).abs() < 1e-9, "{form:?}");
        assert!(energy_of(f, &flat(minimum + 0.1)) > 1e-3, "{form:?}");
        for theta in [0.7, 1.3, 2.0, 2.9] {
            check_gradient(f, &bent(theta), 1e-6);
        }
        // Collinear arms are a minimum or maximum of every form; the
        // gradient is zero there, not undefined.
        let mut buffer = vec![Vector3::zero(); 3];
        let mut gradients = Gradients::Total(&mut buffer);
        cosine_angles(&term, &flat(PI), &mut gradients).unwrap();
        assert!(buffer.iter().all(|g| g.norm() < 1e-9), "{form:?}");
    }
}

#[test]
fn periodic_angles_penalize_collapse_below_thirty_degrees() {
    let theta0 = 2.0 * std::f64::consts::PI / 3.0;
    let term = [CosineAngle {
        atoms: [0, 1, 2],
        k: 300.0,
        form: CosineAngleForm::Periodic { n: 3, theta0 },
    }];
    let f = |x: &[Point3], g: &mut Gradients| cosine_angles(&term, x, g);
    let without = |theta: f64| 300.0 * (1.0 - (3.0 * theta).cos()) / 9.0;
    // Above the threshold only the periodic form contributes.
    let wide = 0.6;
    assert!((energy_of(f, &bent_flat(wide)) - without(wide)).abs() < 1e-9);
    // Below it RDKit's exponential wall adds 4.184 kJ/mol times its factor.
    let narrow = 0.4;
    let penalty = 4.184 * (-20.0 * (narrow - theta0 + 0.25_f64)).exp();
    let energy = energy_of(f, &bent_flat(narrow));
    assert!((energy - without(narrow) - penalty).abs() < 1e-6 * penalty);
    check_gradient(f, &bent(0.4), 1e-6);
    // Exactly folded arms leave the penalty's gradient undefined.
    let folded = [p(0.1, 0.0, 0.0), p(0.0, 0.0, 0.0), p(0.2, 0.0, 0.0)];
    assert!(f(&folded, &mut Gradients::None).is_ok());
    let error = f(&folded, &mut Gradients::Total(&mut [Vector3::zero(); 3])).unwrap_err();
    assert_eq!(
        (error.interaction, error.kind),
        (TermKey::COSINE_ANGLE, SingularGeometry::LinearAngle)
    );
}

fn bent_flat(theta: f64) -> [Point3; 3] {
    [
        p(0.1, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        p(0.1 * theta.cos(), 0.1 * theta.sin(), 0.0),
    ]
}

#[test]
fn cosine_angles_reject_zero_arms() {
    let term = [CosineAngle {
        atoms: [0, 1, 2],
        k: 1.0,
        form: CosineAngleForm::Periodic { n: 1, theta0: 3.0 },
    }];
    let x = [p(0.0, 0.0, 0.0), p(0.0, 0.0, 0.0), p(0.1, 0.0, 0.0)];
    let error = cosine_angles(&term, &x, &mut Gradients::None).unwrap_err();
    assert_eq!(error.kind, SingularGeometry::DegenerateAngle);
}

/// A trigonal center at the origin with its fourth atom raised by `height`.
fn pyramid(height: f64) -> [Point3; 4] {
    [
        p(0.1, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        p(-0.05, 0.087, 0.0),
        p(-0.05, -0.087, height),
    ]
}

#[test]
fn inversions_vanish_in_plane_and_differentiate_exactly() {
    let carbon = [Inversion {
        atoms: [0, 1, 2, 3],
        k: 25.0,
        coefficients: [1.0, -1.0, 0.0],
    }];
    let w0 = 84.4339_f64.to_radians();
    let c1 = -4.0 * w0.cos();
    let c0 = -(c1 * w0.cos() + (2.0 * w0).cos());
    let phosphorus = [Inversion {
        atoms: [0, 1, 2, 3],
        k: 25.0,
        coefficients: [c0, c1, 1.0],
    }];
    let f = |x: &[Point3], g: &mut Gradients| inversions(&carbon, x, g);
    assert!(energy_of(f, &pyramid(0.0)).abs() < 1e-12);
    for height in [0.03, -0.05, 0.08] {
        check_gradient(f, &pyramid(height), 1e-6);
        check_gradient(|x, g| inversions(&phosphorus, x, g), &pyramid(height), 1e-6);
    }
    // The out-of-plane angle: E = k (1 - cos(omega)).
    let x = pyramid(0.05);
    let d = x[3] - x[1];
    let omega = (0.05 / d.norm()).asin();
    assert!((energy_of(f, &x) - 25.0 * (1.0 - omega.cos())).abs() < 1e-12);
    // In the plane the gradient vanishes; the planar group-15 form is a maximum.
    let mut buffer = vec![Vector3::zero(); 4];
    let mut gradients = Gradients::Total(&mut buffer);
    inversions(&carbon, &pyramid(0.0), &mut gradients).unwrap();
    assert!(buffer.iter().all(|g| g.norm() < 1e-12));
}

#[test]
fn inversions_reject_undefined_planes() {
    let term = [Inversion {
        atoms: [0, 1, 2, 3],
        k: 1.0,
        coefficients: [1.0, -1.0, 0.0],
    }];
    let collinear = [
        p(0.1, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        p(-0.1, 0.0, 0.0),
        p(0.0, 0.1, 0.0),
    ];
    let error = inversions(&term, &collinear, &mut Gradients::None).unwrap_err();
    assert_eq!(
        (error.interaction, error.kind),
        (TermKey::INVERSION, SingularGeometry::DegenerateOutOfPlane)
    );
    // A bond perpendicular to the plane has an energy but no gradient.
    let upright = [
        p(0.1, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        p(0.0, 0.1, 0.0),
        p(0.0, 0.0, 0.1),
    ];
    assert!((inversions(&term, &upright, &mut Gradients::None).unwrap() - 1.0).abs() < 1e-12);
    let error = inversions(
        &term,
        &upright,
        &mut Gradients::Total(&mut [Vector3::zero(); 4]),
    )
    .unwrap_err();
    assert_eq!(error.kind, SingularGeometry::DegenerateOutOfPlane);
}

#[test]
fn geometric_mixing_reproduces_uffs_lennard_jones_form() {
    let (x1, x2, d1, d2) = (0.3851, 0.35, 0.4393, 0.251);
    let nonbonded = Nonbonded {
        mixing: SigmaMixing::Geometric,
        cutoff: None,
        sigma: vec![x1 * 2_f64.powf(-1.0 / 6.0), x2 * 2_f64.powf(-1.0 / 6.0)],
        epsilon: vec![d1, d2],
        charge: vec![0.0, 0.0],
        exceptions: vec![vec![], vec![]],
    };
    let x = [p(0.0, 0.0, 0.0), p(0.31, 0.12, -0.05)];
    let r = (x[1] - x[0]).norm();
    let (xij, dij) = ((x1 * x2).sqrt(), (d1 * d2).sqrt());
    let expected = dij * ((xij / r).powi(12) - 2.0 * (xij / r).powi(6));
    let (vdw, coulomb) = nonbonded.evaluate(&x, &mut Gradients::None).unwrap();
    assert!((vdw - expected).abs() < 1e-12 * expected.abs());
    assert_eq!(coulomb, 0.0);
    // The minimum sits at the geometric mean of the distances.
    let at_minimum = [p(0.0, 0.0, 0.0), p(xij, 0.0, 0.0)];
    let (vdw, _) = nonbonded
        .evaluate(&at_minimum, &mut Gradients::None)
        .unwrap();
    assert!((vdw + dij).abs() < 1e-12);
}
