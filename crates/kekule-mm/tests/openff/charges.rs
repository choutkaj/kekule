//! Rosemary parameterizations with native NAGL charges against the external
//! reference audit, and their charge origins.

use kekule::{molecule::Molecule, smiles};
use kekule_mm::openff::{ForceField, LibraryCharges};

fn molecule(s: &str) -> Molecule {
    smiles::to_molecules(s).unwrap().remove(0)
}

#[test]
fn native_charges_match_external_reference() {
    let model = kekule_nagl::NaglModel::ash().unwrap();
    let report: serde_json::Value = serde_json::from_reader(flate2::read::GzDecoder::new(
        &include_bytes!("../../../kekule-nagl/tests/fixtures/audit.json.gz")[..],
    ))
    .unwrap();
    let ff = ForceField::rosemary().unwrap();
    for r in report["records"].as_array().unwrap() {
        // Chloride, sodium and water have library charges, which `solvent.rs`
        // checks.
        if ["cid_312", "cid_923", "cid_962"].contains(&r["input"]["id"].as_str().unwrap()) {
            continue;
        }
        let m = molecule(r["mapped_smiles"].as_str().unwrap());
        let p = ff.parameterize_molecule(m.clone(), &model).unwrap();
        let expected = &r["system"]["charges"];
        for (i, (_, a)) in m.atoms().enumerate() {
            let q = expected[a.atom_map().unwrap().get() as usize - 1]["charge"]
                .as_f64()
                .unwrap();
            assert!(
                (p.charges().value()[i] - q).abs() <= 5e-5,
                "{}",
                r["input"]["id"]
            );
        }
        assert!((p.charges().value().iter().sum::<f64>() - m.formal_charge() as f64).abs() < 1e-10);
        // The same charges pass Kekule's charge contract unchanged.
        let checked = p.to_partial_charges().unwrap();
        assert_eq!(*checked.charges().value(), p.charges().value().as_slice());
        let origin = &checked.origins()[0];
        // NAGL charges carry the same ID and detail as `kekule-nagl` gives.
        assert_eq!(origin.model().as_str(), "openff.nagl");
        assert_eq!(origin.model_id(), Some("openff-gnn-am1bcc-1.0.0"));
        assert!(origin.detail::<LibraryCharges>().is_none());
        let detail = origin.detail::<kekule_nagl::NaglOrigin>().unwrap();
        assert_eq!(detail.model(), model.identity());
        let own = &p.charge_origins()[0];
        assert_eq!(own.model_id(), origin.model_id());
        assert_eq!(own.detail::<kekule_nagl::NaglOrigin>(), Some(detail));
    }
    // Sharing the immutable engine/model must produce the same lookup and
    // inference results as serial execution, without mutating the inputs.
    let cases: Vec<_> = report["records"]
        .as_array()
        .unwrap()
        .iter()
        .take(6)
        .map(|r| molecule(r["mapped_smiles"].as_str().unwrap()))
        .collect();
    let expected: Vec<_> = cases
        .iter()
        .map(|m| {
            ff.parameterize_molecule(m.clone(), &model)
                .unwrap()
                .charges()
                .clone()
        })
        .collect();
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| {
                for (m, q) in cases.iter().zip(&expected) {
                    let before = m.clone();
                    assert_eq!(
                        ff.parameterize_molecule(m.clone(), &model)
                            .unwrap()
                            .charges(),
                        q
                    );
                    assert_eq!(*m, before);
                }
            });
        }
    });
}
