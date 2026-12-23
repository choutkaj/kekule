use serde_json::{json, Value};

use super::{fallbacks, AlpbParameters};
use crate::AlpbParametersError;

fn entry(born_radius: f64) -> Value {
    json!({
        "born_radius_nm": born_radius,
        "descreening": 0.8,
        "sasa_radius_nm": 0.16,
        "surface_tension_kj_per_mol_nm2": 2.0,
        "charge_surface_kj_per_mol_e2": -5.0
    })
}

/// A small valid file.
fn file() -> Value {
    json!({
        "format": "alpb-ff/parameters",
        "version": 5,
        "name": "test",
        "charge_model": "example.charges",
        "provenance": {
            "created": "2026-12-20",
            "method": "by hand",
            "sources": ["nothing"]
        },
        "globals": {
            "solvent_dielectric": 78.5,
            "alpb_alpha": 0.571412,
            "p16_zeta": 1.028,
            "obc": [1.0, 0.8, 4.85],
            "born_scale": 1.0,
            "born_offset_nm": 0.009,
            "probe_radius_nm": 0.14,
            "sasa_smoothing_nm": 0.03,
            "energy_shift_kj_per_mol": -2.5
        },
        "types": {
            "N": entry(0.155),
            "N.plus": entry(0.14),
            "H": entry(0.12)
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

#[test]
fn the_shipped_set_is_valid_licensed_and_named_for_its_charges() {
    let set = AlpbParameters::ash();
    assert_eq!(set.charge_model(), "openff-gnn-am1bcc-1.0.0");
    assert!(set.license().unwrap().contains("CC-BY-SA-4.0"));
    assert!(set.description().is_some() && !set.sources().is_empty());
    for element in ["H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I"] {
        assert!(set.resolve(element).is_some(), "{element}");
    }
    assert!(set.resolve("Si").is_none());
}

#[test]
fn a_file_gives_its_texts_and_no_license() {
    let set = read(&file()).unwrap();
    assert_eq!(set.name(), "test");
    assert_eq!(set.description(), None);
    assert_eq!(set.charge_model(), "example.charges");
    assert_eq!(set.sources(), ["nothing"]);
    assert_eq!(set.license(), None);
    assert_eq!(set.globals().shift, -2.5);
    assert_eq!(
        format!("{set:?}"),
        "AlpbParameters { name: \"test\", charge_model: \"example.charges\", .. }"
    );
}

#[test]
fn a_type_without_an_entry_takes_that_of_its_shortened_form() {
    assert_eq!(
        fallbacks("N.plus.am").collect::<Vec<_>>(),
        ["N.plus.am", "N.plus", "N"]
    );
    let set = read(&file()).unwrap();
    let radius = |atom_type| set.resolve(atom_type).map(|values| values.born_radius);
    assert_eq!(radius("N.plus.am"), Some(0.14));
    assert_eq!(radius("N.ar"), Some(0.155));
    assert_eq!(radius("H.N"), Some(0.12));
    assert_eq!(radius("C"), None);
}

#[test]
fn another_format_or_version_is_named_before_its_content() {
    let other = AlpbParameters::from_json(r#"{"format": "other", "version": 9}"#).unwrap_err();
    assert!(
        matches!(&other, AlpbParametersError::UnsupportedFormat { found } if &**found == "other")
    );
    let newer = r#"{"format": "alpb-ff/parameters", "version": 6, "new": 1}"#;
    assert!(matches!(
        AlpbParameters::from_json(newer),
        Err(AlpbParametersError::UnsupportedVersion {
            found: 6,
            supported: 5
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
        ("/globals/extra", json!(1)),
        ("/provenance/extra", json!(1)),
        ("/types/N/extra", json!(1)),
        ("/globals/obc", json!([1.0, 0.8])),
        ("/globals/born_scale", json!("1")),
        ("/types/N/descreening", json!([1.0])),
        ("/types/N/descreening", Value::Null),
    ] {
        assert!(
            matches!(failure(pointer, value), AlpbParametersError::Invalid { .. }),
            "{pointer}"
        );
    }
    let repeated = file().to_string().replace("\"H\":", "\"N\":");
    let error = AlpbParameters::from_json(&repeated).unwrap_err();
    let AlpbParametersError::Invalid { source, .. } = error else {
        panic!("{error:?}");
    };
    assert!(source.to_string().contains("repeated type"), "{source}");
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
        // 2 sqrt(1 * 4.85) = 4.4: more would let descreening shrink a radius.
        ("/globals/obc/1", 4.5, "globals.obc[1]"),
        ("/types/N/born_radius_nm", 0.0099, "types.N.born_radius_nm"),
        ("/types/N/descreening", -0.1, "types.N.descreening"),
        ("/types/N/sasa_radius_nm", -0.1, "types.N.sasa_radius_nm"),
        ("/types/N/sasa_radius_nm", 1.1, "types.N.sasa_radius_nm"),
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
    for pointer in ["/name", "/charge_model"] {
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
    file["types"]["N"]["sasa_radius_nm"] = json!(0.0305);
    assert!(matches!(
        read(&file),
        Err(AlpbParametersError::OutOfRange { .. })
    ));
    file["types"]["N"]["sasa_radius_nm"] = json!(0.032);
    assert!(read(&file).is_ok());
}

#[test]
fn types_are_element_symbols_with_qualifiers() {
    for key in ["", "n", "Xx", "N.", "N..plus", "N.pl us", ".plus", "CL"] {
        let error = failure(&format!("/types/{key}"), entry(0.15));
        assert!(
            matches!(&error, AlpbParametersError::InvalidAtomType { key: found } if &**found == key),
            "{key}: {error:?}"
        );
    }
}
