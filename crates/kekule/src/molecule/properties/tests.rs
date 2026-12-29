use super::*;
use crate::failure::{Countable, IndexOutOfRange};
use crate::properties::{PropertyError, PropertyKey, PropertyValue};

#[test]
fn typed_tables_address_rows_and_batch_updates_are_transactional() {
    let tag = PropertyKey::new("tag").unwrap();
    let mut properties = MoleculeProperties::new(3, 0);
    let mut guard = MoleculePropertiesMut::new(&mut properties, LiveRows::All, LiveRows::All);
    guard
        .atoms_mut()
        .set_values(
            tag.clone(),
            [
                (AtomIndex::new(0), Some(PropertyValue::Int(1))),
                (AtomIndex::new(2), Some(PropertyValue::Int(3))),
            ],
        )
        .unwrap();
    let before = guard.atoms().clone();
    assert!(matches!(
        guard.atoms_mut().set_values(
            tag.clone(),
            [
                (AtomIndex::new(1), Some(PropertyValue::Int(2))),
                (AtomIndex::new(3), Some(PropertyValue::Int(4))),
            ],
        ),
        Err(PropertyError::InvalidIndex(payload)) if payload == IndexOutOfRange::new(Countable::Row, 3, 3)
    ));
    assert_eq!(guard.atoms(), &before);
    assert_eq!(
        properties.atoms().value(&tag, AtomIndex::new(2)).unwrap(),
        Some(PropertyValue::Int(3))
    );
    assert!(!properties.atoms().row_has_data(AtomIndex::new(1)).unwrap());
    assert_eq!(properties.atoms().keys().collect::<Vec<_>>(), [&tag]);
}
