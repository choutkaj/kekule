use kekule_core::diagnostics::Countable;
use kekule_core::diagnostics::{EditErrorKind, IndexOutOfRange};
use kekule_core::math::Point3;
use kekule_core::properties::{PropertyColumn, PropertyKey, PropertyUnit, PropertyValue};
use kekule_core::structure::{Geometry, Positions};
use kekule_core::topology::AtomIndex;

#[test]
fn public_dense_containers_are_topology_free() {
    let positions = Positions::from_angstrom([Point3::new(10.0, 0.0, 0.0)]).unwrap();
    assert_eq!(positions.len(), 1);
    assert!((positions.values()[0].x - 1.0).abs() < 1.0e-15);

    let mut geometry = Geometry::new(Positions::zeros(2));
    let mut properties = geometry.properties_mut();
    let mut atoms = properties.atoms_mut();
    let key = PropertyKey::new("score").unwrap();
    atoms
        .set_value(
            key.clone(),
            AtomIndex::new(1),
            Some(PropertyValue::Real {
                value: 0.5,
                unit: PropertyUnit::Dimensionless,
            }),
        )
        .unwrap();
    assert_eq!(atoms.value(&key, AtomIndex::new(0)).unwrap(), None);
    assert_eq!(
        atoms.value(&key, AtomIndex::new(1)).unwrap(),
        Some(PropertyValue::Real {
            value: 0.5,
            unit: PropertyUnit::Dimensionless
        })
    );
    assert!(atoms
        .insert(key, PropertyColumn::Int(vec![Some(1)]))
        .is_err());
}

#[test]
fn dense_position_projection_is_checked() {
    let positions = Positions::zeros(2);
    assert!(matches!(
        positions.select_indices(&[2]).unwrap_err().kind(),
        EditErrorKind::IndexOutOfRange(payload)
            if *payload == IndexOutOfRange::new(Countable::Row, 2, 2)
    ));
}
