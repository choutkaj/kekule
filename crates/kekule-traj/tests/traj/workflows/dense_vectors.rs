use kekule::diagnostics::EditErrorKind;
use kekule::math::Point3;
use kekule::math::Vector3;
use kekule::structure::{Forces, Geometry, Positions, Velocities};

#[test]
fn vector_arrays_construct_from_dense_values_without_topology_imports() {
    let values = [Vector3::new(1.0, 2.0, 3.0)];
    let velocities = Velocities::new(values).unwrap();
    let forces = Forces::new(values).unwrap();
    assert_eq!(velocities.len(), 1);
    assert_eq!(forces.len(), 1);
}

#[test]
fn vector_replacement_validates_and_copies_one_borrowed_slice() {
    let valid = [Vector3::new(1.0, 2.0, 3.0)];
    let invalid = [Vector3::new(f64::NAN, 0.0, 0.0)];
    let mut velocities = Velocities::zeros(1);
    let mut forces = Forces::zeros(1);
    velocities.set_all(&valid).unwrap();
    forces.set_all(&valid).unwrap();
    assert!(velocities.set_all(&invalid).is_err());
    assert!(forces.set_all(&invalid).is_err());
    assert_eq!(velocities.values(), &valid);
    assert_eq!(forces.values(), &valid);
    let mut geometry = one_atom();
    geometry.set_velocities(Some(velocities.clone())).unwrap();
    geometry.set_forces(Some(forces.clone())).unwrap();
    assert!(geometry.set_velocities(Some(Velocities::zeros(2))).is_err());
    assert!(geometry.set_forces(Some(Forces::zeros(2))).is_err());
    assert_eq!(geometry.velocities().unwrap().values(), velocities.values());
    assert_eq!(geometry.forces().unwrap().values(), forces.values());
}

fn one_atom() -> Geometry {
    Geometry::new(Positions::from_nm(vec![Point3::origin()]).unwrap())
}

#[test]
fn owned_vector_construction_keeps_allocations_and_validates_values() {
    let values = vec![Vector3::new(1.0, 2.0, 3.0)];
    let pointer = values.as_ptr();
    let velocities = Velocities::new(values).unwrap();
    assert_eq!(velocities.values().as_ptr(), pointer);
    let values = velocities.into_values();
    assert_eq!(values.as_ptr(), pointer);
    let values = vec![Vector3::new(1.0, 2.0, 3.0)];
    let pointer = values.as_ptr();
    let forces = Forces::new(values).unwrap();
    assert_eq!(forces.values().as_ptr(), pointer);
    let values = forces.into_values();
    assert_eq!(values.as_ptr(), pointer);
    assert!(matches!(
        Velocities::new(vec![Vector3::new(f64::NAN, 0.0, 0.0)])
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::NonFinite { index: Some(0) })
    ));
    assert!(matches!(
        Forces::new(vec![Vector3::new(f64::INFINITY, 0.0, 0.0)])
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::NonFinite { index: Some(0) })
    ));
}

#[test]
fn taking_vectors_keeps_their_allocations_and_the_other_state() {
    let mut geometry = one_atom();
    geometry.set_step(Some(42));
    geometry
        .set_velocities(Some(
            Velocities::new([Vector3::new(1.0, 2.0, 3.0)]).unwrap(),
        ))
        .unwrap();
    geometry
        .set_forces(Some(Forces::new([Vector3::new(4.0, 5.0, 6.0)]).unwrap()))
        .unwrap();
    let velocity_pointer = geometry.velocities().unwrap().values().as_ptr();
    let force_pointer = geometry.forces().unwrap().values().as_ptr();
    let velocities = geometry.take_velocities().unwrap();
    assert!(geometry.velocities().is_none());
    assert!(geometry.forces().is_some());
    let forces = geometry.take_forces().unwrap();
    assert!(geometry.forces().is_none());
    assert_eq!(geometry.step(), Some(42));
    geometry.set_velocities(Some(velocities)).unwrap();
    geometry.set_forces(Some(forces)).unwrap();
    assert_eq!(
        geometry.velocities().unwrap().values().as_ptr(),
        velocity_pointer
    );
    assert_eq!(geometry.forces().unwrap().values().as_ptr(), force_pointer);
}
