//! Molecules, charges and structures shared by the tests.
#![allow(dead_code, unreachable_pub)] // Each test binary uses a part.

use std::sync::{Arc, OnceLock};

use kekule::charges::{ChargeModelName, ChargeOrigin, PartialCharges};
use kekule::math::{Point3, Vector3};
use kekule::molecule::{Atom, BondOrder, Element};
use kekule::structure::{Positions, Structure};
use kekule::topology::{Topology, TopologyEditor};
use kekule_solvation::{AlpbOptions, AlpbParameters, AlpbPotential};
use serde_json::Value;

/// A molecule of `fixtures/golden.json`, as the reference implementation
/// evaluated it with one parameter set.
pub struct Golden {
    pub id: String,
    pub molecule: Topology,
    pub charges: Vec<f64>,
    pub points: Vec<Point3>,
    pub atom_types: Vec<String>,
    /// Energies of the components in the potential's order, kJ/mol.
    pub energies: Vec<f64>,
    /// The total gradient, kJ/(mol nm).
    pub gradient: Vec<Vector3>,
}

/// The components' names in the file, in the potential's order.
const TERMS: [&str; 5] = [
    "generalized_born",
    "alpb_shape",
    "surface_tension",
    "charge_surface",
    "shift",
];

pub fn floats(value: &Value) -> Vec<f64> {
    let values = value.as_array().unwrap().iter();
    values.map(|v| v.as_f64().unwrap()).collect()
}

pub fn golden() -> &'static [Golden] {
    static GOLDEN: OnceLock<Vec<Golden>> = OnceLock::new();
    GOLDEN.get_or_init(|| {
        let file: Value = serde_json::from_str(include_str!("../fixtures/golden.json")).unwrap();
        file.as_array().unwrap().iter().map(read).collect()
    })
}

/// The molecules of [`golden`] with EEQ-graph charges and the results of the
/// EEQ-graph set, from `fixtures/golden-eeq-graph.json`.
pub fn golden_eeq_graph() -> &'static [Golden] {
    static GOLDEN: OnceLock<Vec<Golden>> = OnceLock::new();
    GOLDEN.get_or_init(|| {
        let molecules: Value =
            serde_json::from_str(include_str!("../fixtures/golden.json")).unwrap();
        let mut molecules = molecules.as_array().unwrap().clone();
        let results: Value =
            serde_json::from_str(include_str!("../fixtures/golden-eeq-graph.json")).unwrap();
        let results = results.as_array().unwrap();
        assert_eq!(molecules.len(), results.len());
        for (molecule, result) in molecules.iter_mut().zip(results) {
            assert_eq!(molecule["id"], result["id"]);
            for (key, value) in result.as_object().unwrap() {
                molecule[key] = value.clone();
            }
        }
        molecules.iter().map(read).collect()
    })
}

fn read(value: &Value) -> Golden {
    let mut editor = TopologyEditor::new();
    let formal = value["formal_charges"].as_array().unwrap();
    let mut atoms = Vec::new();
    for (element, formal) in value["elements"].as_array().unwrap().iter().zip(formal) {
        let element = u8::try_from(element.as_u64().unwrap()).unwrap();
        let formal = i8::try_from(formal.as_i64().unwrap()).unwrap();
        let atom = Atom::new(Element::from_atomic_number(element).unwrap());
        atoms.push(editor.add_atom(atom.with_formal_charge(formal)).unwrap());
    }
    for bond in value["bonds"].as_array().unwrap() {
        let end = |i: usize| atoms[usize::try_from(bond[i].as_u64().unwrap()).unwrap()];
        let order = match bond[2].as_u64().unwrap() {
            1 => BondOrder::Single,
            2 => BondOrder::Double,
            3 => BondOrder::Triple,
            other => panic!("bond order {other}"),
        };
        editor.add_bond(end(0), end(1), order).unwrap();
    }
    let rows = |key: &str| -> Vec<Vec<f64>> {
        let rows = value[key].as_array().unwrap();
        rows.iter().map(floats).collect()
    };
    let energies = value["energies_kj_per_mol"].as_object().unwrap();
    assert_eq!(energies.len(), TERMS.len());
    let strings = value["atom_types"].as_array().unwrap().iter();
    Golden {
        id: value["id"].as_str().unwrap().to_owned(),
        molecule: editor.finish().unwrap().0,
        charges: floats(&value["charges"]),
        points: rows("positions_nm")
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        atom_types: strings.map(|s| s.as_str().unwrap().to_owned()).collect(),
        energies: TERMS.map(|term| energies[term].as_f64().unwrap()).into(),
        gradient: rows("gradient_kj_per_mol_nm")
            .iter()
            .map(|g| Vector3::new(g[0], g[1], g[2]))
            .collect(),
    }
}

impl Golden {
    pub fn topology(&self) -> Arc<Topology> {
        Arc::new(self.molecule.clone())
    }

    /// The Ash potential of this molecule and its structure.
    pub fn prepare(&self) -> (AlpbPotential, Structure) {
        self.prepare_with(&AlpbParameters::ash())
    }

    /// The potential of this molecule with `parameters`, and its structure.
    pub fn prepare_with(&self, parameters: &AlpbParameters) -> (AlpbPotential, Structure) {
        let topology = self.topology();
        // The stored charges are the set's own, but only an origin says so.
        let charges = charges(&topology, self.charges.clone(), "test.stored");
        let options = AlpbOptions {
            any_charge_model: true,
        };
        let potential = AlpbPotential::new_with(&charges, parameters, &options).unwrap();
        (potential, structure(&topology, self.points.clone()))
    }
}

/// The molecules of `parts`, one after another, in one topology.
pub fn combined<'a>(parts: impl IntoIterator<Item = &'a Topology>) -> Topology {
    let mut editor = TopologyEditor::new();
    for part in parts {
        editor.append(part).unwrap();
    }
    editor.finish().unwrap().0
}

/// Charges in e said to come from the model `name`.
pub fn charges(topology: &Arc<Topology>, values: Vec<f64>, name: &str) -> PartialCharges {
    let origin = ChargeOrigin::new(ChargeModelName::new(name.to_owned()).unwrap());
    let origins = vec![origin; topology.molecule_count()];
    PartialCharges::from_molecules(Arc::clone(topology), values, origins).unwrap()
}

pub fn structure(topology: &Arc<Topology>, points: Vec<Point3>) -> Structure {
    let positions = Positions::from_nm(points).unwrap();
    Structure::new(Arc::clone(topology), positions).unwrap()
}

pub fn norm(vectors: &[Vector3]) -> f64 {
    vectors.iter().map(|v| v.norm_squared()).sum::<f64>().sqrt()
}

/// Asserts a relative difference of at most `tolerance`, absolute below 1.
#[track_caller]
pub fn assert_close(found: f64, expected: f64, tolerance: f64, what: &str) {
    let allowed = tolerance * expected.abs().max(1.0);
    assert!(
        (found - expected).abs() <= allowed,
        "{what}: {found} instead of {expected}"
    );
}
