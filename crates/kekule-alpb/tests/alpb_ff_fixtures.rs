//! Agreement with the parity fixtures of alpb-ff (fixture format 3, spec
//! version 3), which its Rust implementation wrote and its PyTorch
//! implementation reproduces: energies of every component and gradients of
//! every component and of the total, for ten molecules in two conformers.
//!
//! Each fixture holds per-atom values; they are the same for every atom of
//! an element, so they form a parameter set of the crate's file format. The
//! model reads no bonds, which a topology needs only to join the atoms of a
//! molecule: the tree of shortest distances in the first conformer stands in
//! for them.

mod common;

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

use common::{assert_close, charges, floats, norm, structure};
use kekule::math::{Point3, Vector3};
use kekule::molecule::{Atom, BondOrder, Element, ImplicitHydrogens, MoleculeEditor};
use kekule::topology::Topology;
use kekule_alpb::{AlpbOptions, AlpbParameters, AlpbPotential};
use kekule_potentials::Potential;
use serde_json::{json, Value};

/// Energies: relative to the value, or absolute below 1 kJ/mol, as the
/// crate's other parity tests and alpb-ff's `MODEL.md` §10.3.
const ENERGY: f64 = 1e-10;
/// Gradients: the largest difference of a component, relative to the
/// largest component or 1 kJ/(mol nm), as alpb-ff's `MODEL.md` §10.3.
const GRADIENT: f64 = 1e-8;
/// The norm of the total gradient, as the crate's other parity tests.
const GRADIENT_NORM: f64 = 1e-10;

/// alpb-ff's term keys, in the order of the potential's components.
const TERMS: [&str; 5] = [
    "generalized_born",
    "alpb_shape",
    "surface_tension",
    "hydrogen_bond",
    "shift",
];

const CHARGE_MODEL: &str = "test.fixture";

fn fixtures() -> Vec<(String, Value)> {
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/alpb-ff");
    let mut files: Vec<_> = std::fs::read_dir(directory)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().is_some_and(|e| e == "json"))
        .collect();
    files.sort();
    files
        .into_iter()
        .map(|path| {
            let name = path.file_stem().unwrap().to_string_lossy().into_owned();
            let value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
            (name, value)
        })
        .collect()
}

fn integers(value: &Value) -> Vec<i64> {
    let values = value.as_array().unwrap().iter();
    values.map(|v| v.as_i64().unwrap()).collect()
}

fn points(value: &Value) -> Vec<Point3> {
    let rows = value.as_array().unwrap().iter().map(floats);
    rows.map(|p| Point3::new(p[0], p[1], p[2])).collect()
}

fn vectors(value: &Value) -> Vec<Vector3> {
    let rows = value.as_array().unwrap().iter().map(floats);
    rows.map(|p| Vector3::new(p[0], p[1], p[2])).collect()
}

/// The parameter file of a fixture's lowered model.
fn parameter_file(fixture: &Value) -> String {
    let globals = &fixture["globals"];
    let atoms = &fixture["atoms"];
    let mut elements = BTreeMap::new();
    for (i, &z) in integers(&atoms["element"]).iter().enumerate() {
        let symbol = Element::from_atomic_number(u8::try_from(z).unwrap())
            .unwrap()
            .symbol();
        let value = |key: &str| atoms[key][i].as_f64().unwrap();
        let entry = json!({
            "born_radius_nm": value("born_radius"),
            "descreening": value("descreening"),
            "sasa_radius_nm": value("sasa_radius"),
            "surface_tension_kj_per_mol_nm2": value("surface_tension"),
            "hbond_strength_kj_per_mol_e2": value("hbond_strength"),
        });
        let first = elements.entry(symbol).or_insert_with(|| entry.clone());
        assert_eq!(*first, entry, "atom {i}: values differ within {symbol}");
    }
    let number = |key: &str| globals[key].as_f64().unwrap();
    json!({
        "format": "alpb-ff/parameters",
        "version": 4,
        "name": fixture["name"],
        "solvent": "water",
        "charge_model": CHARGE_MODEL,
        "provenance": {
            "created": "2026-12-21",
            "method": "test",
            "sources": ["alpb-ff parity fixture"]
        },
        "globals": {
            "solvent_dielectric": number("solvent_dielectric"),
            "alpb_alpha": number("alpb_alpha"),
            "p16_zeta": number("p16_zeta"),
            "obc": [number("obc_alpha"), number("obc_beta"), number("obc_gamma")],
            "born_scale": number("born_scale"),
            "born_offset_nm": number("born_offset"),
            "probe_radius_nm": number("probe_radius"),
            "sasa_smoothing_nm": number("sasa_smoothing"),
            "lebedev_points": globals["lebedev_points"],
            "energy_shift_kj_per_mol": number("energy_shift"),
        },
        "elements": elements,
    })
    .to_string()
}

/// The pairs of the tree of shortest distances (Prim's algorithm).
fn spanning_tree(x: &[Point3]) -> Vec<(usize, usize)> {
    let mut joined = vec![false; x.len()];
    joined[0] = true;
    let mut edges = Vec::new();
    for _ in 1..x.len() {
        let (i, j) = (0..x.len())
            .filter(|&i| joined[i])
            .flat_map(|i| (0..x.len()).filter(|&j| !joined[j]).map(move |j| (i, j)))
            .min_by(|&(a, b), &(c, d)| {
                let ab = (x[a] - x[b]).norm_squared();
                ab.total_cmp(&(x[c] - x[d]).norm_squared())
            })
            .unwrap();
        joined[j] = true;
        edges.push((i, j));
    }
    edges
}

/// The solute: one molecule without implicit hydrogens, with the fixture's
/// charges.
fn potential(fixture: &Value) -> AlpbPotential {
    let atoms = &fixture["atoms"];
    let formal = integers(&atoms["formal_charge"]);
    let mut editor = MoleculeEditor::new();
    let mut ids = Vec::new();
    for (&z, &formal) in integers(&atoms["element"]).iter().zip(&formal) {
        let element = Element::from_atomic_number(u8::try_from(z).unwrap()).unwrap();
        let atom = Atom::new(element)
            .with_formal_charge(i8::try_from(formal).unwrap())
            .with_hydrogens(ImplicitHydrogens::Fixed(0));
        ids.push(editor.add_atom(atom).unwrap());
    }
    let first = points(&fixture["conformers"][0]["coordinates"]);
    for (i, j) in spanning_tree(&first) {
        editor.add_bond(ids[i], ids[j], BondOrder::Single).unwrap();
    }
    let topology = Arc::new(Topology::from_molecule(editor.finish().unwrap()).unwrap());
    let charges = charges(&topology, floats(&atoms["charge"]), CHARGE_MODEL);
    let parameters = AlpbParameters::from_json(&parameter_file(fixture)).unwrap();
    AlpbPotential::new(&charges, &parameters, AlpbOptions::default()).unwrap()
}

#[track_caller]
fn assert_gradient(found: &[Vector3], expected: &[Vector3], what: &str) {
    assert_eq!(found.len(), expected.len(), "{what}");
    let largest = expected
        .iter()
        .flat_map(|v| [v.x, v.y, v.z])
        .fold(1.0_f64, |max, c| max.max(c.abs()));
    let difference = found
        .iter()
        .zip(expected)
        .flat_map(|(a, b)| [a.x - b.x, a.y - b.y, a.z - b.z])
        .fold(0.0_f64, |max, d| max.max(d.abs()));
    assert!(
        difference <= GRADIENT * largest,
        "{what}: gradients differ by {difference} kJ/(mol nm), largest component {largest}"
    );
}

#[test]
fn energies_and_gradients_match_the_alpb_ff_fixtures() {
    let fixtures = fixtures();
    assert_eq!(fixtures.len(), 10);
    for (name, fixture) in &fixtures {
        assert_eq!(fixture["format"], "alpb-ff/fixture", "{name}");
        assert_eq!(fixture["version"], 3, "{name}");
        let potential = potential(fixture);
        let topology = potential.shared_topology();
        let conformers = fixture["conformers"].as_array().unwrap();
        assert_eq!(conformers.len(), 2, "{name}");
        for (index, conformer) in conformers.iter().enumerate() {
            let id = format!("{name} conformer {index}");
            let expected = &conformer["expected"];
            let structure = structure(&topology, points(&conformer["coordinates"]));
            let view = structure.as_structure_view();
            let evaluation = potential.evaluate(view).unwrap();
            let components = potential.evaluate_components(view).unwrap();
            assert_eq!(components.len(), TERMS.len());
            for (component, term) in components.iter().zip(TERMS) {
                let what = format!("{id} {term}");
                let energy = expected["energies"][term].as_f64().unwrap();
                assert_close(component.energy().into_value(), energy, ENERGY, &what);
                let gradient = vectors(&expected["term_gradients"][term]);
                assert_gradient(component.gradient().value(), &gradient, &what);
            }
            let total = expected["energies"]["total"].as_f64().unwrap();
            let found = evaluation.energy().total().into_value();
            assert_close(found, total, ENERGY, &format!("{id} total"));
            let gradient = vectors(&expected["gradient"]);
            let found = evaluation.gradient().into_value();
            assert_gradient(found, &gradient, &format!("{id} gradient"));
            assert_close(
                norm(found),
                norm(&gradient),
                GRADIENT_NORM,
                &format!("{id} gradient norm"),
            );
        }
    }
}
