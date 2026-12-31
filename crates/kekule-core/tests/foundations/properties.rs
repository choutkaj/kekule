//! Owner properties of the public property API.

use kekule_core::diagnostics::EditErrorKind;
use kekule_core::properties::{OwnerProperties, PropertyValue};
use kekule_core::structure::{Geometry, Positions};
use kekule_core::topology::AtomIndex;

#[test]
fn scalar_values_cover_the_complete_domain_and_reject_non_finite_reals() {
    let mut properties = OwnerProperties::new();
    properties
        .insert("bool", PropertyValue::Bool(true))
        .unwrap();
    properties.insert("int", PropertyValue::Int(-7)).unwrap();
    properties.insert("real", PropertyValue::Real(2.5)).unwrap();
    properties
        .insert("string", PropertyValue::String("value".into()))
        .unwrap();
    assert_eq!(properties.iter().count(), 4);
    assert_eq!(
        properties.iter().map(|(key, _)| key).collect::<Vec<_>>(),
        ["bool", "int", "real", "string"]
    );
    let error = properties
        .insert("nan", PropertyValue::Real(f64::NAN))
        .unwrap_err();
    assert_eq!(error.kind(), &EditErrorKind::NonFinite { index: None });
    assert_eq!(error.to_string(), "The property value is not finite.");
}

#[test]
fn any_string_is_a_key_in_byte_order() {
    let long = "k".repeat(300);
    let keys = [
        "zeta",
        "",
        "a b",
        " padded ",
        "unicode_µ",
        "Zeta",
        "line\nbreak",
        "<angled>",
        long.as_str(),
    ];
    let mut sorted = keys.to_vec();
    sorted.sort_unstable();

    let mut properties = OwnerProperties::new();
    for (index, key) in keys.iter().enumerate() {
        let value = PropertyValue::Int(i64::try_from(index).unwrap());
        assert_eq!(properties.insert(*key, value), Ok(None), "{key:?}");
    }
    assert_eq!(properties.keys().collect::<Vec<_>>(), sorted);
    for (index, key) in keys.iter().enumerate() {
        let value = PropertyValue::Int(i64::try_from(index).unwrap());
        assert_eq!(properties.get(key), Some(&value), "{key:?}");
    }
    assert_eq!(properties.remove(""), Some(PropertyValue::Int(1)));
    assert_eq!(properties.get(""), None);
    assert_eq!(properties.len(), keys.len() - 1);

    // A table takes the same keys, in the same order.
    let mut geometry = Geometry::new(Positions::zeros(1));
    let mut geometry_properties = geometry.properties_mut();
    let mut atoms = geometry_properties.atoms_mut();
    for key in keys {
        atoms
            .set_value(key, AtomIndex::new(0), Some(PropertyValue::Bool(true)))
            .unwrap();
    }
    assert_eq!(atoms.keys().collect::<Vec<_>>(), sorted);
    for key in keys {
        assert_eq!(
            atoms.value(key, AtomIndex::new(0)),
            Ok(Some(PropertyValue::Bool(true))),
            "{key:?}"
        );
    }
}
