//! Tests against independently generated OpenFF observations of the model
//! internals: lookup keys, features, network charges, and bundle validation.
use crate::{ErrorKind, NaglModel};
use kekule_chem::smiles;
use kekule_core::topology::Topology;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::path::PathBuf;

fn reference() -> Value {
    serde_json::from_reader(flate2::read::GzDecoder::new(
        &include_bytes!("../../tests/fixtures/models.json.gz")[..],
    ))
    .unwrap()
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
fn charges(actual: &[f64], expected: &Value, molecule: &Topology, atol: f64) {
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

#[test]
fn the_reference_covers_both_models() {
    let report = reference();
    let models = report["models"].as_array().unwrap();
    assert_eq!(models.len(), 2);
    assert_eq!(models[0]["lookup_entries"], 13944);
    assert_eq!(models[1]["lookup_entries"], 0);
    for model in models {
        assert_eq!(model["records"].as_array().unwrap().len(), 66);
    }
}

#[test]
#[ignore = "requires externally exported models; set KEKULE_OPENFF_MODELS (see tools/openff/README.md)"]
fn both_models_reproduce_openff_nagl_charges_and_features() {
    let report = reference();
    for reference in report["models"].as_array().unwrap() {
        let name = reference["name"].as_str().unwrap();
        let directory = bundles().join(name.trim_end_matches(".pt"));
        for (file, expected) in reference["bundle_sha256"].as_object().unwrap() {
            assert_eq!(
                format!(
                    "{:x}",
                    Sha256::digest(std::fs::read(directory.join(file)).unwrap())
                ),
                expected.as_str().unwrap()
            );
        }
        let model = NaglModel::load(&directory).unwrap();
        assert_eq!(model.identity().model_file(), name);
        assert_eq!(
            model.identity().checkpoint_sha256(),
            reference["checkpoint_sha256"].as_str().unwrap()
        );
        assert_eq!(
            model.lookup_entry_count(),
            reference["lookup_entries"].as_u64().unwrap() as usize
        );
        for r in reference["records"].as_array().unwrap() {
            let molecule = smiles::read(r["smiles"].as_str().unwrap(), &Default::default())
                .unwrap()
                .topology;
            let before = molecule.clone();
            if r["inference"]["status"] == "ok" {
                charges(
                    &model
                        .infer_charges(molecule.molecule(0).unwrap())
                        .unwrap()
                        .charges,
                    &r["inference"]["charges"],
                    &molecule,
                    1e-6,
                );
                let f = model.atom_features(molecule.molecule(0).unwrap()).unwrap();
                for (i, (_, atom)) in molecule.atoms().enumerate() {
                    let expected = r["inference"]["features"]
                        [atom.atom_map().unwrap().get() as usize - 1]
                        .as_array()
                        .unwrap();
                    assert_eq!(f[i].len(), expected.len());
                    for (&a, b) in f[i].iter().zip(expected) {
                        close(f64::from(a), b.as_f64().unwrap(), 1e-6);
                    }
                }
            } else {
                assert!(model.infer_charges(molecule.molecule(0).unwrap()).is_err());
                assert!(model.atom_features(molecule.molecule(0).unwrap()).is_err());
            }
            if r["assignment"]["status"] == "ok" {
                charges(
                    &model
                        .assign_charges(molecule.molecule(0).unwrap())
                        .unwrap()
                        .charges,
                    &r["assignment"]["charges"],
                    &molecule,
                    5e-5,
                );
            } else {
                assert!(model.assign_charges(molecule.molecule(0).unwrap()).is_err());
            }
            assert_eq!(molecule, before);
        }
    }
}

struct Scratch(PathBuf);
impl Scratch {
    fn new() -> Self {
        let path =
            std::env::temp_dir().join(format!("kekule-nagl-contract-{}", std::process::id()));
        std::fs::create_dir(&path).unwrap();
        Self(path)
    }
}
impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
#[ignore = "requires externally exported models; set KEKULE_OPENFF_MODELS (see tools/openff/README.md)"]
fn bundle_validation_fails_before_charging() {
    let directory = bundles().join("openff-gnn-am1bcc-0.1.0-rc.2");
    let scratch = Scratch::new();
    let manifest: Value =
        serde_json::from_slice(&std::fs::read(directory.join("model.json")).unwrap()).unwrap();
    std::fs::copy(directory.join("weights.bin"), scratch.0.join("weights.bin")).unwrap();
    let cases = [
        ("/schema", json!(99)),
        ("/preparation", json!("unknown")),
        ("/checkpoint_sha256", json!("bad")),
        ("/weights_sha256", json!("0".repeat(64))),
        ("/config/convolution/architecture", json!("GATConv")),
        (
            "/config/convolution/layers/0/aggregator_type",
            json!("pool"),
        ),
        (
            "/config/convolution/layers/0/hidden_feature_size",
            json!(4096),
        ),
        ("/config/atom_features/0/name", json!("unknown_feature")),
        ("/config/atom_features/0/categories", json!(["C", "C"])),
        (
            "/config/readouts/am1bcc_charges/postprocess",
            json!("compute_partial_charges"),
        ),
        (
            "/tensors/convolution_module.gcn_layers.0.fc_self.weight/shape",
            json!([512, 22]),
        ),
        (
            "/tensors/convolution_module.gcn_layers.0.fc_self.weight/offset",
            json!(usize::MAX),
        ),
        ("/lookup_tables", json!({"wrong_readout":[]})),
    ];
    for (pointer, value) in cases {
        let mut changed = manifest.clone();
        *changed.pointer_mut(pointer).unwrap() = value;
        std::fs::write(
            scratch.0.join("model.json"),
            serde_json::to_vec(&changed).unwrap(),
        )
        .unwrap();
        assert!(NaglModel::load(&scratch.0).is_err(), "{pointer}");
    }
    let model = NaglModel::load(&directory).unwrap();
    let molecule = smiles::read(
        reference()["models"][1]["records"][0]["smiles"]
            .as_str()
            .unwrap(),
        &Default::default(),
    )
    .unwrap()
    .topology;
    let expected = model.assign_charges(molecule.molecule(0).unwrap()).unwrap();
    // Reorder an external model's element vocabulary and matching tensor columns.
    // This represents the same learned function and catches implicit feature ordering.
    let mut permuted = manifest.clone();
    permuted["config"]["atom_features"][0]["categories"]
        .as_array_mut()
        .unwrap()
        .reverse();
    let mut bytes = std::fs::read(directory.join("weights.bin")).unwrap();
    for suffix in ["fc_self.weight", "fc_neigh.weight"] {
        let tensor = &manifest["tensors"][format!("convolution_module.gcn_layers.0.{suffix}")];
        let offset = tensor["offset"].as_u64().unwrap() as usize * 4;
        let rows = tensor["shape"][0].as_u64().unwrap() as usize;
        let columns = tensor["shape"][1].as_u64().unwrap() as usize;
        for row in 0..rows {
            let start = offset + row * columns * 4;
            let original = bytes[start..start + 40].to_vec();
            for column in 0..10 {
                bytes[start + 4 * column..start + 4 * column + 4]
                    .copy_from_slice(&original[4 * (9 - column)..4 * (9 - column) + 4]);
            }
        }
    }
    permuted["weights_sha256"] = json!(format!("{:x}", Sha256::digest(&bytes)));
    std::fs::write(scratch.0.join("weights.bin"), bytes).unwrap();
    std::fs::write(
        scratch.0.join("model.json"),
        serde_json::to_vec(&permuted).unwrap(),
    )
    .unwrap();
    let permuted = NaglModel::load(&scratch.0).unwrap();
    let p = permuted
        .assign_charges(molecule.molecule(0).unwrap())
        .unwrap();
    for (&a, &b) in p.charges.iter().zip(&expected.charges) {
        close(a, b, 1e-6);
    }
    // A malformed lookup must fail, rather than silently discard surplus charges.
    std::fs::copy(directory.join("weights.bin"), scratch.0.join("weights.bin")).unwrap();
    let ash: Value = serde_json::from_slice(
        &std::fs::read(bundles().join("openff-gnn-am1bcc-1.0.0/model.json")).unwrap(),
    )
    .unwrap();
    let report = reference();
    let case = report["models"][0]["records"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["id"] == "methane")
        .unwrap();
    let methane = smiles::read(case["smiles"].as_str().unwrap(), &Default::default())
        .unwrap()
        .topology;
    let ash_model = NaglModel::load(bundles().join("openff-gnn-am1bcc-1.0.0")).unwrap();
    let key = ash_model
        .lookup_key(methane.molecule(0).unwrap())
        .unwrap()
        .unwrap();
    let mut entry = ash["lookup_tables"]["am1bcc_charges"]
        .as_array()
        .unwrap()
        .iter()
        .find(|e| e["inchi"] == key)
        .unwrap()
        .clone();
    entry["charges"].as_array_mut().unwrap().push(json!(0.0));
    let mut changed = manifest.clone();
    changed["lookup_tables"] = json!({"am1bcc_charges": [entry]});
    std::fs::write(
        scratch.0.join("model.json"),
        serde_json::to_vec(&changed).unwrap(),
    )
    .unwrap();
    let broken_lookup = NaglModel::load(&scratch.0).unwrap();
    assert_eq!(
        broken_lookup
            .assign_charges(methane.molecule(0).unwrap())
            .unwrap_err()
            .kind(),
        &ErrorKind::Model
    );
    // Match the checksum so truncated float32 storage reaches the decoder.
    let truncated = [0u8; 3];
    changed["weights_sha256"] = json!(format!("{:x}", Sha256::digest(truncated)));
    std::fs::write(
        scratch.0.join("model.json"),
        serde_json::to_vec(&changed).unwrap(),
    )
    .unwrap();
    std::fs::write(scratch.0.join("weights.bin"), truncated).unwrap();
    let error = NaglModel::load(&scratch.0).unwrap_err();
    assert_eq!(*error.kind(), ErrorKind::Model);
    assert!(error
        .to_string()
        .contains("not a whole number of float32 values"));
    assert_eq!(error.path(), Some(scratch.0.as_path()));
    std::fs::remove_file(scratch.0.join("weights.bin")).unwrap();
    let missing = NaglModel::load(&scratch.0).unwrap_err();
    assert_eq!(*missing.kind(), ErrorKind::Io);
    assert_eq!(
        missing.path(),
        Some(scratch.0.join("weights.bin").as_path())
    );
    assert_eq!(
        missing.to_string(),
        format!(
            "Cannot read \"{}\".",
            scratch.0.join("weights.bin").display()
        )
    );
    assert!(std::error::Error::source(&missing)
        .unwrap()
        .downcast_ref::<std::io::Error>()
        .is_some());
    std::fs::File::create(scratch.0.join("model.json"))
        .unwrap()
        .set_len(64 * 1024 * 1024 + 1)
        .unwrap();
    let error = NaglModel::load(&scratch.0).unwrap_err();
    assert_eq!(*error.kind(), ErrorKind::Model);
    assert!(error
        .to_string()
        .contains("not a regular file of at most 64 MiB"));
}
