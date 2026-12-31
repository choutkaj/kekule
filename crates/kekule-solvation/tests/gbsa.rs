//! The unfitted GBSA model: agreement with OpenMM, radii, and its contract.

mod common;

use std::sync::Arc;

use common::{assert_close, charges, floats, golden, norm, structure, Golden};
use kekule::charges::{assign, EeqGraph, FormalCharges, Gasteiger};
use kekule::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::structure::Structure;
use kekule::topology::AtomIndex;
use kekule_nagl::NaglModel;
use kekule_potentials::names::terms;
use kekule_potentials::{EvaluationErrorKind, Potential, SingularGeometry, Workspace};
use kekule_solvation::{GbsaPotential, SolvationError, SolvationErrorKind};
use serde_json::Value;

/// Relative to the value, or absolute below 1: OpenMM's Coulomb constant and
/// surface tension have eight and seven digits.
const TOLERANCE: f64 = 1e-7;

fn prepare(golden: &Golden) -> (GbsaPotential, Structure) {
    let topology = golden.topology();
    let charges = charges(&topology, golden.charges.clone(), "test.stored");
    let potential = GbsaPotential::new(&charges).unwrap();
    (potential, structure(&topology, golden.points.clone()))
}

/// The largest molecule of the reference set.
fn largest() -> &'static Golden {
    let atoms = |golden: &&Golden| golden.charges.len();
    golden().iter().max_by_key(atoms).unwrap()
}

/// The potential of a SMILES string's molecules, with their formal charges.
fn formal(smiles: &str) -> Result<GbsaPotential, SolvationError> {
    let topology = kekule::smiles::read(smiles, &Default::default())
        .unwrap()
        .topology;
    GbsaPotential::new(&assign(&FormalCharges, topology).unwrap())
}

fn at(index: u32) -> AtomIndex {
    AtomIndex::new(index)
}

/// `golden-gbsa.json` comes from `tools/gbsa-reference/generate.py`.
#[test]
fn energies_and_gradients_match_openmm() {
    let file: Value = serde_json::from_str(include_str!("fixtures/golden-gbsa.json")).unwrap();
    let references = file.as_array().unwrap();
    assert_eq!(references.len(), golden().len());
    for (golden, reference) in golden().iter().zip(references) {
        let id = &golden.id;
        assert_eq!(reference["id"], **id);
        let (potential, structure) = prepare(golden);
        let evaluation = potential.evaluate(structure.as_structure_view()).unwrap();
        for (component, name) in [
            (GbsaPotential::GENERALIZED_BORN, "generalized_born"),
            (GbsaPotential::SURFACE, "surface"),
        ] {
            let found = evaluation
                .energy()
                .component(component)
                .unwrap()
                .as_kj_per_mol();
            let expected = reference["energies_kj_per_mol"][name].as_f64().unwrap();
            assert_close(found, expected, TOLERANCE, &format!("{id} {name}"));
        }
        let expected = reference["gradient_kj_per_mol_nm"].as_array().unwrap();
        let expected: Vec<Vector3> = expected
            .iter()
            .map(floats)
            .map(|g| Vector3::new(g[0], g[1], g[2]))
            .collect();
        let gradient = evaluation.gradient();
        assert_eq!(gradient.len(), expected.len());
        let difference: Vec<Vector3> = gradient
            .iter()
            .zip(&expected)
            .map(|(&a, &b)| a - b)
            .collect();
        assert!(
            norm(&difference) <= TOLERANCE * norm(&expected).max(1.0),
            "{id} gradient: {} of {}",
            norm(&difference),
            norm(&expected)
        );
    }
}

#[test]
fn charges_of_every_model_are_accepted() {
    let golden = &golden()[5];
    let topology = golden.topology();
    let structure = structure(&topology, golden.points.clone());
    let energies = [
        assign(&NaglModel::ash().unwrap(), Arc::clone(&topology)).unwrap(),
        assign(&EeqGraph, Arc::clone(&topology)).unwrap(),
        assign(&Gasteiger::default(), Arc::clone(&topology)).unwrap(),
        assign(&FormalCharges, topology).unwrap(),
    ]
    .map(|charges| {
        let potential = GbsaPotential::new(&charges).unwrap();
        potential.energy(structure.as_structure_view()).unwrap()
    });
    let part = |i: usize, name: &str| energies[i].component(name).unwrap().as_kj_per_mol();
    for i in 0..3 {
        assert!(part(i, GbsaPotential::GENERALIZED_BORN) < 0.0);
    }
    // A neutral molecule without partial charges is only a surface.
    assert_eq!(part(3, GbsaPotential::GENERALIZED_BORN), 0.0);
    assert_eq!(
        part(3, GbsaPotential::SURFACE),
        part(0, GbsaPotential::SURFACE)
    );
}

/// The model's own radii first, then Bondi's, then Alvarez's.
#[test]
fn radii_and_the_atoms_that_only_have_tabulated_ones() {
    for (smiles, radii, approximated) in [
        ("[H]N([H])[H]", &[1.3, 1.55, 1.3, 1.3][..], &[][..]),
        ("[H]O[H]", &[1.2, 1.5, 1.2], &[]),
        ("F[Si](Cl)(F)F", &[1.5, 2.1, 1.7, 1.5, 1.5], &[]),
        ("S=C=S", &[1.8, 1.7, 1.8], &[]),
        ("FP(F)F", &[1.5, 1.85, 1.5, 1.5], &[]),
        ("BrI", &[1.85, 1.98], &[at(0), at(1)]),
        ("FB(F)F", &[1.5, 1.92, 1.5, 1.5], &[at(1)]),
        (
            "[Na+].[Cl-].[Zn+2].[Fe+2]",
            &[2.27, 1.7, 1.39, 2.44],
            &[at(0), at(2), at(3)],
        ),
    ] {
        let potential = formal(smiles).unwrap();
        let radius = |i| potential.radius_at(AtomIndex::new(i));
        let found: Vec<f64> = (0..)
            .map_while(radius)
            .map(|radius| radius.as_angstrom())
            .collect();
        assert_eq!(found.len(), radii.len(), "{smiles}");
        for (found, expected) in found.iter().zip(radii) {
            assert!((found - expected).abs() < 1e-12, "{smiles}: {found}");
        }
        assert_eq!(potential.approximated_atoms(), approximated, "{smiles}");
    }
}

/// A lone ion has Born's energy in its reduced radius.
#[test]
fn a_lone_ion_has_the_born_energy() {
    let potential = formal("[Zn+2]").unwrap();
    let structure = structure(
        &potential.shared_topology(),
        vec![Point3::new(0.1, 0.2, 0.3)],
    );
    let evaluation = potential.evaluate(structure.as_structure_view()).unwrap();
    let polar = evaluation
        .energy()
        .component(GbsaPotential::GENERALIZED_BORN);
    let expected = -0.5 * 138.935_457_644 * (1.0 - 1.0 / 78.5) * 4.0 / (0.139 - 0.009);
    assert_close(polar.unwrap().as_kj_per_mol(), expected, 1e-9, "Zn+2");
    assert_eq!(evaluation.gradient(), [Vector3::zero()]);
}

#[test]
fn molecules_the_model_cannot_take_are_named() {
    // Cl0, then C1 and O2 with implicit hydrogens.
    let error = formal("[Cl-].CO").unwrap_err();
    assert_eq!(
        error.kind(),
        &SolvationErrorKind::Preparation { molecule: 1 }
    );
    assert_eq!(
        error.preparation_error().map(ChemistryError::kind),
        Some(&ChemistryErrorKind::ImplicitHydrogens(
            [AtomIndex::new(1), AtomIndex::new(2)].into()
        ))
    );
    let promethium = kekule::molecule::Element::from_symbol("Pm").unwrap();
    assert_eq!(
        formal("[Cl-].[Pm+3]").unwrap_err().kind(),
        &SolvationErrorKind::MissingRadius {
            atom: at(1),
            element: promethium,
        }
    );
}

/// Every element from hydrogen to einsteinium but promethium has a radius.
#[test]
fn elements_without_a_radius() {
    let missing: Vec<u8> = (1..=118)
        .filter(|&z| {
            let element = kekule::molecule::Element::from_atomic_number(z).unwrap();
            formal(&format!("[{}]", element.symbol())).is_err()
        })
        .collect();
    let expected: Vec<u8> = [61].into_iter().chain(100..=118).collect();
    assert_eq!(missing, expected);
}

#[test]
fn components_sum_to_the_total_on_every_route() {
    let (potential, structure) = prepare(largest());
    let view = structure.as_structure_view();
    let evaluation = potential.evaluate(view).unwrap();
    assert_eq!(&potential.energy(view).unwrap(), evaluation.energy());
    let mut workspace = Workspace::new();
    for _ in 0..2 {
        let energy = potential.evaluate_into(view, &mut workspace).unwrap();
        assert_eq!(&energy, evaluation.energy());
        assert_eq!(workspace.gradient(), evaluation.gradient());
    }
    let components = potential.evaluate_components(view).unwrap();
    let names: Vec<_> = components.iter().map(|c| c.name()).collect();
    assert_eq!(names, ["gbsa.generalized_born", "gbsa.surface"]);
    let mut sum = vec![Vector3::zero(); structure.atom_count()];
    for (component, expected) in components.iter().zip(evaluation.energy().components()) {
        assert_eq!(component.energy(), expected.energy);
        for (sum, &g) in sum.iter_mut().zip(component.gradient()) {
            *sum += g;
        }
    }
    let gradient = evaluation.gradient();
    let difference: Vec<Vector3> = sum.iter().zip(gradient).map(|(&a, &b)| a - b).collect();
    assert!(norm(&difference) < 1e-12 * norm(gradient));
}

/// Tetrachloridozincate: a small and three larger tabulated radii, overlapping.
#[test]
fn gradients_match_finite_differences_with_a_metal() {
    const STEP: f64 = 1e-6;
    let topology = Arc::new(
        kekule::smiles::read("Cl[Zn-2](Cl)(Cl)Br", &Default::default())
            .unwrap()
            .topology,
    );
    let charges = assign(&EeqGraph, Arc::clone(&topology)).unwrap();
    let potential = GbsaPotential::new(&charges).unwrap();
    let points = [
        [0.13, 0.13, 0.13],
        [0.0, 0.0, 0.0],
        [-0.13, -0.13, 0.13],
        [-0.13, 0.13, -0.13],
        [0.14, -0.14, -0.14],
    ]
    .map(|[x, y, z]| Point3::new(x, y, z));
    let start = structure(&topology, points.to_vec());
    let evaluation = potential.evaluate(start.as_structure_view()).unwrap();
    for (i, gradient) in evaluation.gradient().iter().enumerate() {
        let direction = Vector3::new(0.6, -0.64, 0.48);
        let moved = |step: f64| {
            let mut points = points.to_vec();
            points[i] = points[i] + direction * step;
            let moved = structure(&topology, points);
            let energy = potential.energy(moved.as_structure_view()).unwrap();
            energy.total().as_kj_per_mol()
        };
        let numerical = (moved(STEP) - moved(-STEP)) / (2.0 * STEP);
        assert_close(gradient.dot(direction), numerical, 1e-5, "gradient");
    }
}

#[test]
fn unsupported_structures_are_rejected() {
    let golden = &golden()[0];
    let (potential, mut periodic) = prepare(golden);
    let mut points = golden.points.clone();
    points[3] = points[1];
    let coincident = structure(&potential.shared_topology(), points);
    match potential
        .evaluate(coincident.as_structure_view())
        .map_err(|error| error.kind().clone())
    {
        Err(EvaluationErrorKind::InvalidGeometry { term, atoms, kind }) => {
            assert_eq!(term, terms::SOLVATION);
            assert_eq!(atoms, [at(1), at(3)]);
            assert!(matches!(kind, SingularGeometry::CoincidentAtoms));
        }
        other => panic!("{other:?}"),
    }
    let (_, other) = prepare(largest());
    assert!(matches!(
        potential
            .energy(other.as_structure_view())
            .map_err(|error| error.kind().clone()),
        Err(EvaluationErrorKind::TopologyMismatch(_))
    ));
    let edges = Vector3::new(5.0, 5.0, 5.0);
    let cell = PeriodicCell::orthorhombic(edges, [true; 3]).unwrap();
    periodic.geometry_mut().set_cell(Some(cell));
    assert!(matches!(
        potential
            .energy(periodic.as_structure_view())
            .map_err(|error| error.kind().clone()),
        Err(EvaluationErrorKind::UnsupportedPeriodicCell)
    ));
}
