use kekule::molecule::Element;
use serde_json::{json, Value};

use super::bundled::{self, SETS};
use super::{AlpbChargeModel, AlpbParameters, AlpbSetStatus};
use crate::{AlpbError, AlpbParametersError, AlpbSolvent};

/// A small valid file.
fn file() -> Value {
    json!({
        "format": "alpb-ff/parameters",
        "version": 4,
        "name": "test",
        "solvent": "octanol",
        "charge_model": "example.charges",
        "provenance": {
            "created": "2026-12-20",
            "method": "literature",
            "sources": ["nothing"]
        },
        "globals": {
            "solvent_dielectric": 9.8629,
            "alpb_alpha": 0.571412,
            "p16_zeta": 1.028,
            "obc": [1.0, 0.8, 4.85],
            "born_scale": 1.0,
            "born_offset_nm": 0.009,
            "probe_radius_nm": 0.14,
            "sasa_smoothing_nm": 0.03,
            "lebedev_points": 194
        },
        "elements": {
            "N": {
                "born_radius_nm": 0.131125,
                "descreening": 0.79,
                "sasa_radius_nm": 0.131125,
                "surface_tension_kj_per_mol_nm2": 2.0,
                "hbond_strength_kj_per_mol_e2": -5.0,
                "source": "a guess"
            },
            "H": {
                "born_radius_nm": 0.109115,
                "descreening": 0.85,
                "sasa_radius_nm": 0.109115,
                "surface_tension_kj_per_mol_nm2": 2.0,
                "hbond_strength_kj_per_mol_e2": 0.0
            }
        }
    })
}

fn read(file: &Value) -> Result<AlpbParameters, AlpbParametersError> {
    AlpbParameters::from_json(&file.to_string())
}

/// The failure of the test file with `value` at a JSON pointer.
#[track_caller]
fn failure(pointer: &str, value: Value) -> AlpbParametersError {
    let mut file = file();
    let (parent, key) = pointer.rsplit_once('/').unwrap();
    let parent = file.pointer_mut(parent).unwrap();
    match parent {
        Value::Array(items) => items[key.parse::<usize>().unwrap()] = value,
        parent => parent[key] = value,
    }
    read(&file).unwrap_err()
}

const ELEMENTS: [&str; 10] = ["H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I"];

#[test]
fn every_solvent_has_a_valid_licensed_set_per_charge_model() {
    assert_eq!(SETS.len(), 2 * AlpbSolvent::all().len());
    let mut expected: Vec<Element> = ELEMENTS
        .iter()
        .map(|s| Element::from_symbol(s).unwrap())
        .collect();
    expected.sort_unstable();
    for &model in AlpbChargeModel::all() {
        for solvent in AlpbSolvent::all() {
            let set = AlpbParameters::bundled(model, solvent.id()).unwrap();
            let what = format!("{model} {}", solvent.id());
            assert_eq!(set.solvent(), solvent.id(), "{what}");
            assert_eq!(set.charge_model(), model.name(), "{what}");
            assert_eq!(set.dielectric(), solvent.dielectric(), "{what}");
            assert!(set.description().is_some() && !set.sources().is_empty());
            assert_eq!(set.elements().collect::<Vec<_>>(), expected, "{what}");
            assert!(set.values(Element::from_symbol("Si").unwrap()).is_none());
            let license = set.license().unwrap();
            // Fits under CC BY 4.0 or CC BY-SA 4.0; placeholders from the
            // literature under the license of the code.
            let spdx = match set.status() {
                AlpbSetStatus::Fitted if license.contains("CC-BY-SA-4.0") => "CC-BY-SA-4.0",
                AlpbSetStatus::Fitted => "CC-BY-4.0",
                _ => "MIT OR Apache-2.0",
            };
            let header = format!("SPDX-License-Identifier: {spdx}");
            assert!(license.lines().any(|line| line == header), "{what}");
            // Margins of at least 10 times the least gaps, as alpb-ff checks
            // for its committed sets.
            let globals = set.globals();
            for element in set.elements() {
                let values = set.values(element).unwrap();
                assert!(values.born_radius - globals.born_offset >= 0.01, "{what}");
                let sphere = values.surface_radius + globals.probe_radius;
                assert!(sphere - globals.smoothing >= 0.01, "{what} {element}");
            }
        }
    }
}

#[test]
fn bundled_sets_are_found_by_any_name_of_their_solvent() {
    let wet = AlpbParameters::bundled(AlpbChargeModel::Gasteiger, "octanol(wet)").unwrap();
    assert_eq!(wet.solvent(), "octanol_wet");
    assert_eq!(wet.charge_model(), "kekule.gasteiger");
    let water = AlpbParameters::bundled(AlpbChargeModel::Ash, "H2O").unwrap();
    assert_eq!(water.name(), AlpbParameters::ash().name());
    assert_eq!(
        AlpbParameters::gasteiger().name(),
        bundled::find(AlpbChargeModel::Gasteiger, "water")
            .unwrap()
            .get()
            .name()
    );
    assert_eq!(
        AlpbParameters::bundled(AlpbChargeModel::Ash, "ammonia").unwrap_err(),
        AlpbError::NoBundledSet {
            charge_model: AlpbChargeModel::Ash,
            solvent: "ammonia".into(),
        }
    );
}

#[test]
fn charge_models_are_named_as_in_the_sets() {
    for &model in AlpbChargeModel::all() {
        assert_eq!(AlpbChargeModel::from_name(model.name()), Some(model));
        assert_eq!(model.to_string(), model.name());
    }
    assert_eq!(AlpbChargeModel::from_name("kekule.qeq"), None);
}

#[test]
fn every_bundled_set_is_fitted_and_water_is_share_alike() {
    for &model in AlpbChargeModel::all() {
        for solvent in AlpbSolvent::all() {
            let set = AlpbParameters::bundled(model, solvent.id()).unwrap();
            let what = format!("{model} {}", solvent.id());
            assert_eq!(set.status(), AlpbSetStatus::Fitted, "{what}");
            let spdx = if solvent.id() == "water" {
                "SPDX-License-Identifier: CC-BY-SA-4.0"
            } else {
                "SPDX-License-Identifier: CC-BY-4.0"
            };
            assert!(
                set.license().unwrap().lines().any(|line| line == spdx),
                "{what}"
            );
        }
    }
    for set in [AlpbParameters::ash(), AlpbParameters::gasteiger()] {
        assert_eq!(set.solvent(), "water");
        assert_eq!(set.status(), AlpbSetStatus::Fitted);
    }
}

#[test]
fn a_file_gives_its_texts_and_no_license() {
    let set = read(&file()).unwrap();
    assert_eq!(set.name(), "test");
    assert_eq!(set.description(), None);
    assert_eq!(set.solvent(), "octanol");
    assert_eq!(set.charge_model(), "example.charges");
    assert_eq!(set.sources(), ["nothing"]);
    assert_eq!(set.status(), AlpbSetStatus::Unfitted);
    assert_eq!(set.license(), None);
    assert_eq!(set.dielectric(), 9.8629);
    assert_eq!(set.globals().shift, 0.0);
    let nitrogen = set.values(Element::from_symbol("N").unwrap()).unwrap();
    assert_eq!(nitrogen.hydrogen_bond, -5.0);
    assert_eq!(nitrogen.born_radius, 0.131125);
    assert_eq!(
        format!("{set:?}"),
        "AlpbParameters { name: \"test\", solvent: \"octanol\", charge_model: \
         \"example.charges\", .. }"
    );
    let mut fitted = file();
    fitted["provenance"]["method"] = json!("fit");
    assert_eq!(read(&fitted).unwrap().status(), AlpbSetStatus::Fitted);
}

#[test]
fn another_format_or_version_is_named_before_its_content() {
    let other = AlpbParameters::from_json(r#"{"format": "other", "version": 9}"#).unwrap_err();
    assert!(
        matches!(&other, AlpbParametersError::UnsupportedFormat { found } if &**found == "other")
    );
    for version in [3, 5] {
        let text = format!(r#"{{"format": "alpb-ff/parameters", "version": {version}, "x": 1}}"#);
        assert!(matches!(
            AlpbParameters::from_json(&text),
            Err(AlpbParametersError::UnsupportedVersion { found, supported: 4 }) if found == version
        ));
    }
    // A complete set of version 3, keyed by atom type.
    let mut typed = file();
    typed["version"] = json!(3);
    let elements = typed.as_object_mut().unwrap().remove("elements").unwrap();
    typed["types"] = elements;
    assert!(matches!(
        read(&typed),
        Err(AlpbParametersError::UnsupportedVersion {
            found: 3,
            supported: 4
        })
    ));
}

#[test]
fn malformed_files_are_rejected_with_their_place() {
    for text in ["", "[]", "{\"format\": \"alpb-ff/parameters\"}"] {
        assert!(matches!(
            AlpbParameters::from_json(text),
            Err(AlpbParametersError::Invalid { .. })
        ));
    }
    for (pointer, value) in [
        ("/extra", json!(1)),
        ("/types", json!({})),
        ("/globals/extra", json!(1)),
        ("/provenance/extra", json!(1)),
        ("/elements/N/extra", json!(1)),
        ("/globals/obc", json!([1.0, 0.8])),
        ("/globals/born_scale", json!("1")),
        ("/elements/N/descreening", json!([1.0])),
        ("/elements/N/descreening", Value::Null),
    ] {
        assert!(
            matches!(failure(pointer, value), AlpbParametersError::Invalid { .. }),
            "{pointer}"
        );
    }
    // Every value of an element is required.
    let mut partial = file();
    partial["elements"]["C"] = json!({ "born_radius_nm": 0.145515 });
    assert!(matches!(
        read(&partial),
        Err(AlpbParametersError::Invalid { .. })
    ));
    for key in ["solvent", "elements", "provenance"] {
        let mut missing = file();
        missing.as_object_mut().unwrap().remove(key);
        assert!(
            matches!(read(&missing), Err(AlpbParametersError::Invalid { .. })),
            "{key}"
        );
    }
    let repeated = file().to_string().replace("\"H\":", "\"N\":");
    let error = AlpbParameters::from_json(&repeated).unwrap_err();
    let AlpbParametersError::Invalid { source, .. } = error else {
        panic!("{error:?}");
    };
    assert!(source.to_string().contains("repeated element"), "{source}");
}

#[test]
fn values_out_of_range_are_rejected_by_key() {
    for (pointer, value, key) in [
        (
            "/globals/solvent_dielectric",
            0.5,
            "globals.solvent_dielectric",
        ),
        ("/globals/born_offset_nm", 0.0, "globals.born_offset_nm"),
        (
            "/globals/sasa_smoothing_nm",
            0.0,
            "globals.sasa_smoothing_nm",
        ),
        ("/globals/p16_zeta", 100.5, "globals.p16_zeta"),
        // 2 sqrt(1 * 4.85) = 4.4: more would let descreening shrink a radius.
        ("/globals/obc/1", 4.5, "globals.obc[1]"),
        (
            "/elements/N/born_radius_nm",
            0.0099,
            "elements.N.born_radius_nm",
        ),
        ("/elements/N/descreening", -0.1, "elements.N.descreening"),
        (
            "/elements/N/sasa_radius_nm",
            1.1,
            "elements.N.sasa_radius_nm",
        ),
        (
            "/elements/H/hbond_strength_kj_per_mol_e2",
            -1e4 - 1.0,
            "elements.H.hbond_strength_kj_per_mol_e2",
        ),
    ] {
        match failure(pointer, json!(value)) {
            AlpbParametersError::OutOfRange {
                key: found,
                value: found_value,
                minimum,
                maximum,
            } => {
                assert_eq!((&*found, found_value), (key, value));
                assert!(value < minimum || value > maximum);
            }
            other => panic!("{pointer}: {other:?}"),
        }
    }
    for (pointer, key) in [
        ("/globals/p16_zeta", "globals.p16_zeta"),
        ("/elements/N/sasa_radius_nm", "elements.N.sasa_radius_nm"),
    ] {
        match failure(pointer, json!(0.0)) {
            AlpbParametersError::NotPositive { key: found, value } => {
                assert_eq!((&*found, value), (key, 0.0));
            }
            other => panic!("{pointer}: {other:?}"),
        }
    }
    assert!(matches!(
        failure("/globals/lebedev_points", json!(200)),
        AlpbParametersError::UnsupportedGrid { points: 200 }
    ));
    for pointer in ["/name", "/solvent", "/charge_model"] {
        assert!(matches!(
            failure(pointer, json!(" ")),
            AlpbParametersError::EmptyText { .. }
        ));
    }
}

/// Without a probe, the surface radius alone must exceed the half-width.
#[test]
fn spheres_stay_larger_than_the_switch() {
    let mut file = file();
    file["globals"]["probe_radius_nm"] = json!(0.0);
    file["elements"]["N"]["sasa_radius_nm"] = json!(0.0305);
    assert!(matches!(
        read(&file),
        Err(AlpbParametersError::OutOfRange { .. })
    ));
    file["elements"]["N"]["sasa_radius_nm"] = json!(0.032);
    file["elements"]["H"]["sasa_radius_nm"] = json!(0.032);
    assert!(read(&file).is_ok());
}

#[test]
fn elements_are_keyed_by_their_symbols() {
    for key in ["", "n", "CL", "Xx", "D", "N.plus", "C1", " C"] {
        let mut file = file();
        file["elements"][key] = file["elements"]["N"].clone();
        let error = read(&file).unwrap_err();
        assert!(
            matches!(&error, AlpbParametersError::InvalidElement { key: found } if &**found == key),
            "{key}: {error:?}"
        );
    }
}
