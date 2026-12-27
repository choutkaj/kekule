//! Tests against independently generated OpenFF observations of complete
//! parameterizations; `kekule-nagl` compares the model internals.
use kekule::{molecule::Molecule, smiles};
use kekule_mm::openff::{ForceField, ParameterizedTopology};
use kekule_nagl::{NaglModel, NaglOrigin, NaglSource};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, path::PathBuf};

const ROSEMARY: &str = include_str!("../../data/rosemary.offxml");
fn reference() -> Value {
    serde_json::from_reader(flate2::read::GzDecoder::new(
        &include_bytes!("../../../kekule-nagl/tests/fixtures/models.json.gz")[..],
    ))
    .unwrap()
}
fn xml(model: &Value) -> String {
    let preset = ForceField::rosemary().unwrap();
    ROSEMARY
        .replace(
            preset.charge_model().unwrap().model_file(),
            model["name"].as_str().unwrap(),
        )
        .replace(
            preset.charge_model().unwrap().checkpoint_sha256(),
            model["checkpoint_sha256"].as_str().unwrap(),
        )
}
fn bundles() -> PathBuf {
    std::env::var_os("KEKULE_OPENFF_MODELS")
        .expect("set KEKULE_OPENFF_MODELS to the two-model export directory")
        .into()
}
fn close(actual: f64, expected: f64, atol: f64) {
    assert!(
        actual.is_finite() && (actual - expected).abs() <= atol + 1e-12 * expected.abs(),
        "{actual} != {expected}"
    );
}
fn charges(actual: &[f64], expected: &Value, molecule: &Molecule, atol: f64) {
    assert_eq!(actual.len(), expected.as_array().unwrap().len());
    for (i, (_, atom)) in molecule.atoms().enumerate() {
        close(
            actual[i],
            expected[atom.atom_map().unwrap().get() as usize - 1]
                .as_f64()
                .unwrap(),
            atol,
        );
    }
    close(actual.iter().sum(), molecule.formal_charge() as f64, 1e-10);
}

// Compare every numeric term and its atom-map association, preserving multiplicity.
fn parameters(actual: &ParameterizedTopology, expected: &Value, molecule: &Molecule) {
    type Rows = BTreeMap<Vec<u32>, Vec<BTreeMap<String, f64>>>;
    let maps = |atoms: &[kekule::topology::InstanceAtomId]| {
        atoms
            .iter()
            .map(|a| molecule.atom(a.atom()).unwrap().atom_map().unwrap().get())
            .collect::<Vec<_>>()
    };
    let mut observed: BTreeMap<&str, Vec<(Vec<u32>, Value)>> = BTreeMap::new();
    observed.insert(
        "Bonds",
        actual
            .bonds()
            .iter()
            .map(|t| {
                (
                    maps(&t.atoms()),
                    json!({"k":t.parameter().k().value(), "length":t.parameter().length().value()}),
                )
            })
            .collect(),
    );
    observed.insert(
        "Angles",
        actual
            .angles()
            .iter()
            .map(|t| {
                (
                    maps(&t.atoms()),
                    json!({"k":t.parameter().k().value(), "angle":t.parameter().angle().value()}),
                )
            })
            .collect(),
    );
    observed.insert(
        "Constraints",
        actual
            .constraints()
            .iter()
            .map(|t| {
                (
                    maps(&t.atoms()),
                    json!({"distance":t.parameter().distance().value()}),
                )
            })
            .collect(),
    );
    observed.insert(
        "vdW",
        molecule
            .atoms()
            .zip(actual.vdw())
            .map(|((_, a), p)| {
                (
                    vec![a.atom_map().unwrap().get()],
                    json!({"sigma":p.sigma().value(), "epsilon":p.epsilon().value()}),
                )
            })
            .collect(),
    );
    for (name, terms) in [
        ("ProperTorsions", actual.proper_torsions()),
        ("ImproperTorsions", actual.improper_torsions()),
    ] {
        observed.insert(name, terms.iter().flat_map(|t| t.parameter().terms().iter().map(|p| (maps(&t.atoms()), json!({"k":p.k().value(),"phase":p.phase().value(),"periodicity":p.periodicity(),"idivf":p.idivf()})))).collect());
    }
    for (handler, rows) in observed {
        let canonical = |mut atoms: Vec<u32>| {
            if handler == "ImproperTorsions" {
                atoms[1..].sort();
                atoms
            } else {
                let reverse = atoms.iter().rev().copied().collect();
                atoms.min(reverse)
            }
        };
        let collect = |rows: Vec<(Vec<u32>, Value)>| {
            let mut result = Rows::new();
            for (atoms, p) in rows {
                result
                    .entry(canonical(atoms))
                    .or_default()
                    .push(serde_json::from_value(p).unwrap());
            }
            for terms in result.values_mut() {
                terms.sort_by(|a, b| {
                    a.values()
                        .zip(b.values())
                        .map(|(a, b)| a.total_cmp(b))
                        .find(|o| !o.is_eq())
                        .unwrap_or(std::cmp::Ordering::Equal)
                });
            }
            result
        };
        let actual = collect(rows);
        let expected = collect(
            expected[handler]
                .as_array()
                .unwrap()
                .iter()
                .map(|r| {
                    (
                        serde_json::from_value(r["maps"].clone()).unwrap(),
                        r["parameters"].clone(),
                    )
                })
                .collect(),
        );
        assert_eq!(
            actual.keys().collect::<Vec<_>>(),
            expected.keys().collect::<Vec<_>>(),
            "{handler}"
        );
        for (key, terms) in actual {
            assert_eq!(terms.len(), expected[&key].len(), "{handler}: {key:?}");
            for (a, b) in terms.iter().zip(&expected[&key]) {
                assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>());
                for (name, &value) in a {
                    close(value, b[name], 1e-10);
                }
            }
        }
    }
}

#[test]
fn model_declarations_survive_offxml_loading() {
    let report = reference();
    let models = report["models"].as_array().unwrap();
    assert_eq!(models.len(), 2);
    for model in models {
        let ff = ForceField::from_offxml(&xml(model)).unwrap();
        assert_eq!(
            ff.charge_model().unwrap().model_file(),
            model["name"].as_str().unwrap()
        );
        assert_eq!(
            ff.charge_model().unwrap().checkpoint_sha256(),
            model["checkpoint_sha256"].as_str().unwrap()
        );
    }
    assert_eq!(models[0]["lookup_entries"], 13944);
    assert_eq!(models[1]["lookup_entries"], 0);
}

#[test]
#[ignore = "requires externally exported models; set KEKULE_OPENFF_MODELS (see tools/openff/README.md)"]
fn both_models_reproduce_complete_openff_parameterization() {
    let report = reference();
    let mut counts = [0usize; 3];
    for reference in report["models"].as_array().unwrap() {
        let name = reference["name"].as_str().unwrap();
        let directory = bundles().join(name.trim_end_matches(".pt"));
        for file in ["model.json", "weights.bin"] {
            assert_eq!(
                format!(
                    "{:x}",
                    Sha256::digest(std::fs::read(directory.join(file)).unwrap())
                ),
                reference["bundle_sha256"][file].as_str().unwrap()
            );
        }
        assert_eq!(
            std::fs::read_to_string(directory.join("force-field.offxml")).unwrap(),
            xml(reference)
        );
        let model = NaglModel::load(&directory).unwrap();
        let ff = ForceField::from_file(directory.join("force-field.offxml")).unwrap();
        let declared = ff.charge_model().unwrap();
        assert_eq!(declared.model_file(), model.identity().model_file());
        assert_eq!(
            declared.checkpoint_sha256(),
            model.identity().checkpoint_sha256()
        );
        for r in reference["records"].as_array().unwrap() {
            let molecule = smiles::to_molecules(r["smiles"].as_str().unwrap())
                .unwrap()
                .remove(0);
            let before = molecule.clone();
            let p = ff
                .parameterize_molecule(molecule.clone(), &model)
                .unwrap_or_else(|e| panic!("{name} {}: {e}", r["id"]));
            // The observations used 3.0.0-alpha2b, which gave chloride, sodium
            // and water other parameters; `tests/solvent.rs` checks theirs.
            if !["cid_312", "cid_923", "cid_962"].contains(&r["id"].as_str().unwrap()) {
                charges(
                    p.charges().value(),
                    &r["system"]["charges"],
                    &molecule,
                    5e-5,
                );
                parameters(&p, &r["system"]["parameters"], &molecule);
            }
            let origin = &p.charge_origins()[0];
            if origin.model().as_str() == "openff.library" {
                counts[0] += 1;
            } else {
                let detail = origin.detail::<NaglOrigin>().unwrap();
                assert_eq!(detail.model(), model.identity());
                match detail.source() {
                    NaglSource::Lookup { .. } => counts[1] += 1,
                    _ => counts[2] += 1,
                }
            }
            assert_eq!(molecule, before);
        }
        assert_eq!(reference["records"].as_array().unwrap().len(), 66);
        if name != "openff-gnn-am1bcc-1.0.0.pt" {
            let molecule =
                smiles::to_molecules(reference["records"][0]["smiles"].as_str().unwrap())
                    .unwrap()
                    .remove(0);
            assert!(
                ForceField::rosemary()
                    .unwrap()
                    .parameterize_molecule(molecule.clone(), &model)
                    .unwrap_err()
                    .kind()
                    == kekule_mm::openff::OpenffErrorKind::ModelMismatch
            );
        }
    }
    assert!(
        counts.iter().all(|&n| n > 0),
        "library, lookup and inference paths must all be exercised"
    );
}

#[test]
#[ignore = "requires externally exported models; set KEKULE_OPENFF_MODELS (see tools/openff/README.md)"]
fn model_binding_rejects_another_model() {
    let directory = bundles().join("openff-gnn-am1bcc-0.1.0-rc.2");
    let model = NaglModel::load(&directory).unwrap();
    let ff = ForceField::from_file(directory.join("force-field.offxml")).unwrap();
    let molecule = smiles::to_molecules(
        reference()["models"][1]["records"][0]["smiles"]
            .as_str()
            .unwrap(),
    )
    .unwrap()
    .remove(0);
    let expected = ff.parameterize_molecule(molecule.clone(), &model).unwrap();
    // NAGL charges carry the model's file name as their ID, not its digest.
    let changed =
        xml(&reference()["models"][1]).replace(model.identity().model_file(), "different.pt");
    assert!(
        ForceField::from_offxml(&changed)
            .unwrap()
            .parameterize_molecule(molecule.clone(), &model)
            .unwrap_err()
            .kind()
            == kekule_mm::openff::OpenffErrorKind::ModelMismatch
    );
    assert_eq!(
        ff.parameterize_molecule(molecule.clone(), &model)
            .unwrap()
            .charges(),
        expected.charges()
    );
}
