//! Rosemary parameterizations with native NAGL charges against the external
//! reference audit, and their charge origins.
#![cfg(feature = "ash")]

use kekule::{molecule::Molecule, smiles};
use kekule_openff::{ChargeSource, ForceField};

fn molecule(s: &str) -> Molecule {
    smiles::to_molecules(s).unwrap().remove(0)
}

#[test]
fn native_charges_match_external_reference() {
    let model = kekule_nagl::NaglModel::ash().unwrap();
    let report: serde_json::Value = serde_json::from_reader(flate2::read::GzDecoder::new(
        &include_bytes!("fixtures/audit.json.gz")[..],
    ))
    .unwrap();
    let ff = ForceField::rosemary().unwrap();
    for r in report["records"].as_array().unwrap() {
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
        match &p.charge_sources()[0] {
            source @ ChargeSource::Library { .. } => {
                assert_eq!(origin.model().as_str(), "openff.library");
                assert_eq!(origin.detail::<ChargeSource>(), Some(source));
            }
            source => {
                // NAGL charges carry the same detail as `kekule-nagl` gives.
                assert_eq!(origin.model().as_str(), "openff.nagl");
                assert!(origin.detail::<ChargeSource>().is_none());
                let detail = origin.detail::<kekule_nagl::NaglOrigin>().unwrap();
                match (source, detail.source()) {
                    (
                        ChargeSource::Lookup { inchi, model },
                        kekule_nagl::NaglSource::Lookup { inchi: nagl },
                    ) => assert_eq!((inchi, model), (nagl, detail.model())),
                    (ChargeSource::Inference { model }, kekule_nagl::NaglSource::Inference) => {
                        assert_eq!(model, detail.model())
                    }
                    pair => panic!("{pair:?}"),
                }
            }
        }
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
