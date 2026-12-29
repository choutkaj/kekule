//! Owner properties of the public property API.

use kekule::properties::{
    OwnerProperties, PropertyError, PropertyKey, PropertyUnit, PropertyValue,
};

fn key(value: &str) -> PropertyKey {
    PropertyKey::new(value).unwrap()
}

#[test]
fn scalar_values_cover_the_complete_domain_and_reject_non_finite_reals() {
    let mut properties = OwnerProperties::new();
    properties
        .insert(key("bool"), PropertyValue::Bool(true))
        .unwrap();
    properties
        .insert(key("int"), PropertyValue::Int(-7))
        .unwrap();
    properties
        .insert(
            key("real"),
            PropertyValue::Real {
                value: 2.5,
                unit: PropertyUnit::Dimensionless,
            },
        )
        .unwrap();
    properties
        .insert(key("string"), PropertyValue::String("value".into()))
        .unwrap();
    assert_eq!(properties.iter().count(), 4);
    assert_eq!(
        properties
            .iter()
            .map(|(key, _)| key.as_str())
            .collect::<Vec<_>>(),
        ["bool", "int", "real", "string"]
    );
    assert!(matches!(
        properties.insert(
            key("nan"),
            PropertyValue::Real {
                value: f64::NAN,
                unit: PropertyUnit::Dimensionless,
            },
        ),
        Err(PropertyError::NonFiniteValue { index: None })
    ));
}
