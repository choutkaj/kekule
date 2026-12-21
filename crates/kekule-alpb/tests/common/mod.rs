//! Molecules, charges and structures shared by the tests.
#![allow(dead_code, unreachable_pub)] // Each test binary uses a part.

use std::sync::{Arc, OnceLock};

use kekule::charges::{ChargeModelName, ChargeOrigin, PartialCharges};
use kekule::math::{Point3, Vector3};
use kekule::molecule::{Atom, BondOrder, Element, Molecule, MoleculeEditor};
use kekule::structure::{Positions, Structure};
use kekule::topology::Topology;
use kekule::units::{Quantity, ELEMENTARY_CHARGE, NANOMETER};
use kekule_alpb::{AlpbChargeModel, AlpbOptions, AlpbParameters, AlpbPotential};
use serde_json::Value;

/// A molecule of `fixtures/molecules.json`: a structure with NAGL Ash
/// charges.
pub struct Sample {
    pub id: String,
    pub molecule: Molecule,
    /// Ash charges, e.
    pub charges: Vec<f64>,
    pub points: Vec<Point3>,
    /// The net formal charge.
    pub net_charge: i64,
}

pub fn floats(value: &Value) -> Vec<f64> {
    let values = value.as_array().unwrap().iter();
    values.map(|v| v.as_f64().unwrap()).collect()
}

pub fn samples() -> &'static [Sample] {
    static SAMPLES: OnceLock<Vec<Sample>> = OnceLock::new();
    SAMPLES.get_or_init(|| {
        let file: Value = serde_json::from_str(include_str!("../fixtures/molecules.json")).unwrap();
        file.as_array().unwrap().iter().map(read).collect()
    })
}

fn read(value: &Value) -> Sample {
    let mut editor = MoleculeEditor::new();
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
    let positions = value["positions_nm"].as_array().unwrap();
    Sample {
        id: value["id"].as_str().unwrap().to_owned(),
        molecule: editor.finish().unwrap(),
        charges: floats(&value["charges"]),
        points: positions
            .iter()
            .map(floats)
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        net_charge: formal.iter().map(|f| f.as_i64().unwrap()).sum(),
    }
}

impl Sample {
    pub fn topology(&self) -> Arc<Topology> {
        Arc::new(Topology::from_molecule(self.molecule.clone()).unwrap())
    }

    /// The potential of this molecule with [`parameters`], and its structure.
    pub fn prepare(&self) -> (AlpbPotential, Structure) {
        let topology = self.topology();
        // The stored charges are Ash's, but only its own origin says so.
        let charges = charges(&topology, self.charges.clone(), "test.stored");
        let options = AlpbOptions::default().with_any_charge_model(true);
        let potential = AlpbPotential::new(&charges, &parameters(), options).unwrap();
        (potential, structure(&topology, self.points.clone()))
    }
}

/// The set of the tests of the potential's contract: Ash charges in DMSO, a
/// fitted set whose every component is nonzero.
pub fn parameters() -> AlpbParameters {
    AlpbParameters::bundled(AlpbChargeModel::Ash, "dmso").unwrap()
}

/// Charges in e said to come from the model `name`.
pub fn charges(topology: &Arc<Topology>, values: Vec<f64>, name: &str) -> PartialCharges {
    let origin = ChargeOrigin::new(ChargeModelName::new(name.to_owned()).unwrap());
    let origins = vec![origin; topology.instance_count()];
    let values = Quantity::new(values, ELEMENTARY_CHARGE);
    PartialCharges::from_instances(Arc::clone(topology), values, origins).unwrap()
}

pub fn structure(topology: &Arc<Topology>, points: Vec<Point3>) -> Structure {
    let positions = Positions::new(Quantity::new(points, NANOMETER)).unwrap();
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
