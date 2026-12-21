use kekule::math::{Point3, Vector3};

use super::{
    Gradients, Model, Scratch, GENERALIZED_BORN, HYDROGEN_BOND, SHAPE, SHIFT, SURFACE_TENSION,
    TERMS,
};
use crate::kernels::lebedev;
use crate::kernels::test_support::{
    assert_gradients_close, assert_relative, cluster, numerical_gradient,
};
use crate::parameters::{AtomValues, Globals};

/// The constants of the examples in `MODEL.md`.
fn globals() -> Globals {
    Globals {
        dielectric: 78.5,
        alpha: 0.571_412,
        zeta: 1.028,
        obc: [1.0, 0.8, 4.85],
        born_scale: 1.0,
        born_offset: 0.009,
        probe_radius: 0.14,
        smoothing: 0.03,
        grid: lebedev::grid(194).unwrap(),
        shift: -2.5,
    }
}

const ATOM: AtomValues = AtomValues {
    born_radius: 0.2,
    descreening: 0.8,
    surface_radius: 0.17,
    surface_tension: 2.259_36,
    hydrogen_bond: -30.0,
};

fn energies(model: &Model, x: &[Point3]) -> [f64; TERMS] {
    model
        .evaluate(x, &mut Scratch::default(), &mut Gradients::None)
        .unwrap()
}

#[test]
fn a_single_ion_matches_the_worked_example() {
    let model = Model::new(vec![-1.0], &[ATOM], &globals());
    let found = energies(&model, &[Point3::new(0.1, 0.2, 0.3)]);
    assert_relative(found[GENERALIZED_BORN], -356.477_350_550, 1e-11);
    assert_relative(found[SHAPE], -2.478_078_232_10, 1e-11);
    assert_relative(found[SURFACE_TENSION], 2.733_577_438_11, 1e-11);
    // The strength times q^2, times A / (4 pi P^2).
    let exposed = 1.0 + 0.03 * 0.03 / (5.0 * 0.31 * 0.31);
    assert_relative(found[HYDROGEN_BOND], -30.0 * exposed, 1e-11);
    assert_eq!(found[SHIFT], -2.5);
}

#[test]
fn two_ions_match_the_worked_example() {
    let x = [Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)];
    for (charge, born, shape, slope) in [
        (1.0, -576.872_418_328, 0.0, -135.307_293_109),
        (-1.0, -848.718_857_120, -3.883_778_496_16, 136.450_244_248),
    ] {
        let model = Model::new(vec![charge, -1.0], &[ATOM; 2], &globals());
        let mut gradient = vec![Vector3::zero(); 2];
        let found = model
            .evaluate(
                &x,
                &mut Scratch::default(),
                &mut Gradients::Total(&mut gradient),
            )
            .unwrap();
        assert_relative(found[GENERALIZED_BORN], born, 1e-11);
        assert!((found[SHAPE] - shape).abs() < 1e-10);
        // The spheres do not touch, so only electrostatics has a slope.
        assert_relative(gradient[1].x, slope, 1e-11);
        assert_relative(gradient[0].x, -slope, 1e-11);
    }
}

#[test]
fn every_terms_gradient_matches_finite_differences() {
    let n = 13;
    let x = cluster(n, 0.7);
    let charge: Vec<f64> = (0..n).map(|i| 0.2 * ((i % 5) as f64) - 0.3).collect();
    let atoms: Vec<AtomValues> = (0..n)
        .map(|i| AtomValues {
            born_radius: 0.12 + 0.006 * i as f64,
            surface_tension: 3.0 - 0.4 * i as f64,
            hydrogen_bond: -20.0 - i as f64,
            ..ATOM
        })
        .collect();
    let model = Model::new(charge, &atoms, &globals());
    let mut scratch = Scratch::default();
    let mut terms: [Vec<Vector3>; TERMS] = std::array::from_fn(|_| vec![Vector3::zero(); n]);
    let by_term = model
        .evaluate(&x, &mut scratch, &mut Gradients::Terms(&mut terms))
        .unwrap();
    let mut total = vec![Vector3::zero(); n];
    // With the scratch of another evaluation.
    let summed = model
        .evaluate(&x, &mut scratch, &mut Gradients::Total(&mut total))
        .unwrap();
    assert_eq!(by_term, energies(&model, &x));
    assert_eq!(by_term, summed);
    for term in [GENERALIZED_BORN, SHAPE, SURFACE_TENSION, HYDROGEN_BOND] {
        let expected = numerical_gradient(&x, |x| energies(&model, x)[term]);
        assert_gradients_close(&terms[term], &expected, 1e-6);
    }
    assert!(terms[SHIFT].iter().all(|&g| g == Vector3::zero()));
    let sum: Vec<Vector3> = (0..n)
        .map(|i| terms.iter().fold(Vector3::zero(), |sum, g| sum + g[i]))
        .collect();
    assert_gradients_close(&total, &sum, 1e-12);
}

#[test]
fn no_atoms_have_only_the_shift() {
    let model = Model::new(Vec::new(), &[], &globals());
    assert_eq!(energies(&model, &[]), [0.0, 0.0, 0.0, 0.0, -2.5]);
}

/// The Born radii and areas of alpb-ff's parity fixtures, which the public
/// API does not show; `tests/alpb_ff_fixtures.rs` compares the energies and
/// gradients. Tolerances of alpb-ff's `MODEL.md` §10.3.
#[test]
fn born_radii_and_areas_match_the_alpb_ff_fixtures() {
    use serde_json::Value;

    let directory = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/alpb-ff");
    let floats = |value: &Value| -> Vec<f64> {
        let values = value.as_array().unwrap().iter();
        values.map(|v| v.as_f64().unwrap()).collect()
    };
    let mut count = 0;
    for entry in std::fs::read_dir(directory).unwrap() {
        let path = entry.unwrap().path();
        if path.extension().is_none_or(|e| e != "json") {
            continue;
        }
        let text = std::fs::read_to_string(&path).unwrap();
        let fixture: Value = serde_json::from_str(&text).unwrap();
        let (g, atoms) = (&fixture["globals"], &fixture["atoms"]);
        let number = |key: &str| g[key].as_f64().unwrap();
        let globals = Globals {
            dielectric: number("solvent_dielectric"),
            alpha: number("alpb_alpha"),
            zeta: number("p16_zeta"),
            obc: [number("obc_alpha"), number("obc_beta"), number("obc_gamma")],
            born_scale: number("born_scale"),
            born_offset: number("born_offset"),
            probe_radius: number("probe_radius"),
            smoothing: number("sasa_smoothing"),
            grid: lebedev::grid(g["lebedev_points"].as_u64().unwrap() as usize).unwrap(),
            shift: number("energy_shift"),
        };
        let column = |key: &str| floats(&atoms[key]);
        let [born, descreening, surface, tension, hydrogen_bond] = [
            "born_radius",
            "descreening",
            "sasa_radius",
            "surface_tension",
            "hbond_strength",
        ]
        .map(column);
        let values: Vec<AtomValues> = (0..born.len())
            .map(|i| AtomValues {
                born_radius: born[i],
                descreening: descreening[i],
                surface_radius: surface[i],
                surface_tension: tension[i],
                hydrogen_bond: hydrogen_bond[i],
            })
            .collect();
        let model = Model::new(column("charge"), &values, &globals);
        for conformer in fixture["conformers"].as_array().unwrap() {
            let x: Vec<Point3> = conformer["coordinates"]
                .as_array()
                .unwrap()
                .iter()
                .map(|p| {
                    let p = floats(p);
                    Point3::new(p[0], p[1], p[2])
                })
                .collect();
            let expected = &conformer["expected"];
            let mut state = crate::kernels::born::BornState::default();
            crate::kernels::born::radii(&x, &model.born, false, &mut state).unwrap();
            for (&found, b) in state.radii.iter().zip(floats(&expected["born_radii"])) {
                assert!(
                    (found - b).abs() <= 1e-12 * b.abs().max(0.1),
                    "{path:?}: {found} {b}"
                );
            }
            let spheres = crate::kernels::surface::Spheres {
                radius: &model.sphere,
                smoothing: model.smoothing,
                grid: model.grid,
            };
            let sasa = floats(&expected["sasa"]);
            let mut scratch = crate::kernels::surface::SurfaceScratch::default();
            crate::kernels::surface::areas::<false>(&x, spheres, &mut scratch, |i, area, _| {
                let b = sasa[i];
                assert!(
                    (area - b).abs() <= 1e-10 * b.abs().max(0.01),
                    "{path:?}: {area} {b}"
                );
            });
            count += 1;
        }
    }
    assert_eq!(count, 20);
}
