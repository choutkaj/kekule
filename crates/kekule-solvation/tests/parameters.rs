//! Parameter files: the shipped set, and what a file may hold.

use std::error::Error;

use kekule_solvation::{AlpbParameters, SolvationError, SolvationErrorKind};
use serde_json::{json, Value};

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
    serde_json::from_str(include_str!("fixtures/parameters.json")).unwrap()
}

fn read(file: &Value) -> Result<AlpbParameters, SolvationError> {
    AlpbParameters::from_json(&file.to_string())
}

/// The kind of failure of the test file with `value` at a JSON pointer.
#[track_caller]
fn failure(pointer: &str, value: Value) -> SolvationErrorKind {
    let mut file = file();
    let (parent, key) = pointer.rsplit_once('/').unwrap();
    let parent = file.pointer_mut(parent).unwrap();
    match parent {
        Value::Array(items) => items[key.parse::<usize>().unwrap()] = value,
        parent => parent[key] = value,
    }
    read(&file).unwrap_err().kind().clone()
}

#[test]
fn the_shipped_sets_are_valid_licensed_and_named_for_their_charges() {
    for (set, charge_model, file) in [
        (
            AlpbParameters::ash(),
            "openff-gnn-am1bcc-1.0.0",
            "params/alpb-ff.json",
        ),
        (
            AlpbParameters::eeq_graph(),
            "kekule.eeq_graph",
            "params/alpb-ff-eeq-graph.json",
        ),
    ] {
        assert_eq!(set.charge_model(), charge_model);
        let license = set.license().unwrap();
        assert!(license.contains("CC-BY-SA-4.0"), "{charge_model}");
        assert!(license.contains(file), "{charge_model}");
        assert!(set.description().is_some() && !set.sources().is_empty());
    }
}

#[test]
fn a_file_gives_its_texts_and_no_license() {
    let set = read(&file()).unwrap();
    assert_eq!(set.name(), "test");
    assert_eq!(set.description(), None);
    assert_eq!(set.charge_model(), "example.charges");
    assert_eq!(set.sources(), ["nothing"]);
    assert_eq!(set.license(), None);
    assert_eq!(
        format!("{set:?}"),
        "AlpbParameters { name: \"test\", charge_model: \"example.charges\", .. }"
    );
}

#[test]
fn another_format_or_version_is_named_before_its_content() {
    let other = AlpbParameters::from_json(r#"{"format": "other", "version": 9}"#).unwrap_err();
    assert!(
        matches!(other.kind(), SolvationErrorKind::UnsupportedFormat { found } if &**found == "other")
    );
    let newer = r#"{"format": "alpb-ff/parameters", "version": 6, "new": 1}"#;
    assert!(matches!(
        AlpbParameters::from_json(newer).map_err(|error| error.kind().clone()),
        Err(SolvationErrorKind::UnsupportedVersion {
            found: 6,
            supported: 5
        })
    ));
}

#[test]
fn malformed_files_are_rejected_with_their_place() {
    for text in ["", "[]", "{\"format\": \"alpb-ff/parameters\"}"] {
        assert!(matches!(
            AlpbParameters::from_json(text).map_err(|error| error.kind().clone()),
            Err(SolvationErrorKind::InvalidParameters { .. })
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
            matches!(
                failure(pointer, value),
                SolvationErrorKind::InvalidParameters { .. }
            ),
            "{pointer}"
        );
    }
    let repeated = file().to_string().replace("\"H\":", "\"N\":");
    let error = AlpbParameters::from_json(&repeated).unwrap_err();
    let SolvationErrorKind::InvalidParameters { .. } = error.kind() else {
        panic!("{error:?}");
    };
    let source = error.source().unwrap();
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
            SolvationErrorKind::OutOfRange {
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
            SolvationErrorKind::EmptyText { .. }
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
        read(&file).map_err(|error| error.kind().clone()),
        Err(SolvationErrorKind::OutOfRange { .. })
    ));
    file["types"]["N"]["sasa_radius_nm"] = json!(0.032);
    assert!(read(&file).is_ok());
}

#[test]
fn types_are_element_symbols_with_qualifiers() {
    for key in ["", "n", "Xx", "N.", "N..plus", "N.pl us", ".plus", "CL"] {
        let error = failure(&format!("/types/{key}"), entry(0.15));
        assert!(
            matches!(&error, SolvationErrorKind::InvalidAtomType { key: found } if &**found == key),
            "{key}: {error:?}"
        );
    }
}
