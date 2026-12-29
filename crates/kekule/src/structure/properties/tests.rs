use super::*;
use crate::properties::{PropertyKey, PropertyValue};

#[test]
fn detached_structure_bond_rows_bind_once_and_then_must_match() {
    let score = PropertyKey::new("score").unwrap();
    let mut properties = GeometryProperties::new(3);
    properties
        .owner_mut()
        .insert(score.clone(), PropertyValue::Int(9))
        .unwrap();
    assert_eq!(properties.atoms().len(), 3);
    assert!(properties.bonds().is_empty());
    assert!(properties.validate_bond_rows(2).is_ok());
    properties.bind_bond_rows(2);
    GeometryPropertiesMut::new(&mut properties)
        .bonds_mut()
        .set_value(
            score.clone(),
            BondIndex::new(1),
            Some(PropertyValue::Int(3)),
        )
        .unwrap();
    assert_eq!(
        properties.validate_bond_rows(1),
        Err(PropertyError::LengthMismatch(LengthMismatch::new(
            Countable::Value,
            1,
            2
        )))
    );
    let remapped = properties
        .remap(&[Some(2), Some(0), None], &[Some(1), None])
        .unwrap();
    assert_eq!(remapped.owner().get(&score), Some(&PropertyValue::Int(9)));
    assert_eq!(remapped.atoms().len(), 3);
    assert_eq!(
        remapped.bonds().value(&score, BondIndex::new(0)).unwrap(),
        Some(PropertyValue::Int(3))
    );
    assert_eq!(
        remapped.bonds().value(&score, BondIndex::new(1)).unwrap(),
        None
    );
    assert_eq!(properties.owner().get(&score), Some(&PropertyValue::Int(9)));
}
