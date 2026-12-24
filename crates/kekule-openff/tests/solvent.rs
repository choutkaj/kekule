//! Rosemary's OPC3 water, monatomic ions and xenon against the OpenFF Toolkit
//! and Interchange: rule labels, library charges and every parameter.

use kekule::{molecule::Molecule, smiles, topology::InstanceAtomId};
use kekule_openff::{ChargeMethod, ChargeSource, ForceField};
use serde_json::Value;
use std::collections::BTreeMap;

fn records() -> Vec<Value> {
    let report: Value = serde_json::from_str(include_str!("fixtures/solvent.json")).unwrap();
    report["records"].as_array().unwrap().clone()
}

fn molecule(record: &Value) -> Molecule {
    smiles::to_molecules(record["mapped_smiles"].as_str().unwrap())
        .unwrap()
        .remove(0)
}

fn map(molecule: &Molecule, atom: kekule::molecule::AtomId) -> u64 {
    molecule
        .atom(atom)
        .unwrap()
        .atom_map()
        .unwrap()
        .get()
        .into()
}

/// `atoms` or their reverse, whichever comes first.
fn canonical(atoms: Vec<u64>) -> Vec<u64> {
    let reverse = atoms.iter().rev().copied().collect();
    atoms.min(reverse)
}

fn integers(value: &Value, add: u64) -> Vec<u64> {
    let values = value.as_array().unwrap().iter();
    canonical(values.map(|v| v.as_u64().unwrap() + add).collect())
}

#[test]
fn rule_labels_match_the_toolkit() {
    let ff = ForceField::rosemary().unwrap();
    for record in records() {
        let m = molecule(&record);
        let labels = ff.label_molecule(&m).unwrap();
        macro_rules! check {
            ($handler:literal, $field:ident) => {
                let observed: BTreeMap<_, _> = labels
                    .$field()
                    .iter()
                    .map(|(atoms, p)| {
                        let atoms = canonical(atoms.iter().map(|&a| map(&m, a)).collect());
                        (atoms, (p.id().to_owned(), p.smirks().to_owned()))
                    })
                    .collect();
                let expected: BTreeMap<_, _> = record["labels"][$handler]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|p| {
                        let text = |key: &str| p[key].as_str().unwrap().to_owned();
                        (integers(&p["atoms"], 1), (text("id"), text("smirks")))
                    })
                    .collect();
                assert_eq!(observed, expected, "{} {}", record["id"], $handler);
            };
        }
        check!("Bonds", bonds);
        check!("Angles", angles);
        check!("Constraints", constraints);
        check!("vdW", vdw);
        assert!(labels.proper_torsions().is_empty() && labels.improper_torsions().is_empty());
    }
}

#[test]
fn library_charges_and_parameters_match_interchange() {
    type Terms = BTreeMap<Vec<u64>, BTreeMap<String, f64>>;
    let ff = ForceField::rosemary().unwrap();
    for record in records() {
        let m = molecule(&record);
        let p = ff
            .parameterize_molecule(m.clone(), ChargeMethod::LibraryOnly)
            .unwrap();
        for (i, (_, atom)) in m.atoms().enumerate() {
            let expected = &record["charges"][atom.atom_map().unwrap().get() as usize - 1];
            assert_eq!(
                p.charges().value()[i],
                expected.as_f64().unwrap(),
                "{}",
                record["id"]
            );
        }
        // Library charges keep their rules as the origin's detail.
        let source = &p.charge_sources()[0];
        assert!(matches!(source, ChargeSource::Library { .. }));
        let charges = p.to_partial_charges().unwrap();
        let origin = &charges.origins()[0];
        assert_eq!(origin.model().as_str(), "openff.library");
        assert_eq!(origin.model_id(), None);
        assert_eq!(origin.detail::<ChargeSource>(), Some(source));

        let maps =
            |atoms: &[InstanceAtomId]| canonical(atoms.iter().map(|a| map(&m, a.atom())).collect());
        let row = |values: &[(&str, f64)]| {
            values
                .iter()
                .map(|(name, value)| ((*name).to_owned(), *value))
                .collect::<BTreeMap<_, _>>()
        };
        let observed: [(&str, Terms); 4] = [
            (
                "Bonds",
                p.bonds()
                    .iter()
                    .map(|t| {
                        let v = t.parameter();
                        let values = [("k", *v.k().value()), ("length", *v.length().value())];
                        (maps(&t.atoms()), row(&values))
                    })
                    .collect(),
            ),
            (
                "Angles",
                p.angles()
                    .iter()
                    .map(|t| {
                        let v = t.parameter();
                        let values = [("k", *v.k().value()), ("angle", *v.angle().value())];
                        (maps(&t.atoms()), row(&values))
                    })
                    .collect(),
            ),
            (
                "Constraints",
                p.constraints()
                    .iter()
                    .map(|t| {
                        let distance = *t.parameter().distance().value();
                        (maps(&t.atoms()), row(&[("distance", distance)]))
                    })
                    .collect(),
            ),
            (
                "vdW",
                m.atoms()
                    .zip(p.vdw())
                    .map(|((id, _), v)| {
                        let values = [
                            ("sigma", *v.sigma().value()),
                            ("epsilon", *v.epsilon().value()),
                        ];
                        (vec![map(&m, id)], row(&values))
                    })
                    .collect(),
            ),
        ];
        for (handler, terms) in observed {
            let expected: Terms = record["parameters"][handler]
                .as_array()
                .unwrap_or(&Vec::new())
                .iter()
                .map(|t| {
                    let values = serde_json::from_value(t["parameters"].clone()).unwrap();
                    (integers(&t["maps"], 0), values)
                })
                .collect();
            let context = format!("{} {handler}", record["id"]);
            assert_eq!(
                terms.keys().collect::<Vec<_>>(),
                expected.keys().collect::<Vec<_>>(),
                "{context}"
            );
            for (atoms, values) in &terms {
                for (name, value) in values {
                    let other = expected[atoms][name];
                    assert!(
                        (value - other).abs() <= 1e-10 + 1e-12 * other.abs(),
                        "{context} {atoms:?} {name}: {value} != {other}"
                    );
                }
            }
        }
    }
}
