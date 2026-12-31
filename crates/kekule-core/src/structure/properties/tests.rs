use super::*;
use crate::properties::{PropertyKey, PropertyValue};

#[test]
fn remapping_keeps_scalars_and_moves_atom_rows() {
    let score = PropertyKey::new("score").unwrap();
    let mut properties = GeometryProperties::new(3);
    properties
        .owner_mut()
        .insert(score.clone(), PropertyValue::Int(9))
        .unwrap();
    GeometryPropertiesMut::new(&mut properties)
        .atoms_mut()
        .set_value(
            score.clone(),
            AtomIndex::new(2),
            Some(PropertyValue::Int(3)),
        )
        .unwrap();
    let remapped = properties.remap(&[Some(2), Some(0), None]).unwrap();
    assert_eq!(remapped.owner().get(&score), Some(&PropertyValue::Int(9)));
    assert_eq!(remapped.atoms().len(), 3);
    assert_eq!(
        remapped.atoms().value(&score, AtomIndex::new(0)).unwrap(),
        Some(PropertyValue::Int(3))
    );
    assert_eq!(
        remapped.atoms().value(&score, AtomIndex::new(2)).unwrap(),
        None
    );
}
