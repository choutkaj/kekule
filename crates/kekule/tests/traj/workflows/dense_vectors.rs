use kekule::math::Vector3;
use kekule::structure::{DenseArrayError, Forces, Velocities};
use kekule::traj::FrameBuffer;

use crate::support;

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
    let mut buffer = FrameBuffer::new(support::linear_carbon_topology(1));
    buffer.set_velocities(Some(&valid)).unwrap();
    buffer.set_forces(Some(&valid)).unwrap();
    assert!(buffer.set_velocities(Some(&invalid)).is_err());
    assert!(buffer.set_forces(Some(&invalid)).is_err());
    assert_eq!(
        buffer.frame_view().velocities().unwrap().values(),
        velocities.values()
    );
    assert_eq!(
        buffer.frame_view().forces().unwrap().values(),
        forces.values()
    );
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
        Velocities::new(vec![Vector3::new(f64::NAN, 0.0, 0.0)]),
        Err(DenseArrayError::NonFinite { index: 0 })
    ));
    assert!(matches!(
        Forces::new(vec![Vector3::new(f64::INFINITY, 0.0, 0.0)]),
        Err(DenseArrayError::NonFinite { index: 0 })
    ));
}

#[test]
fn buffer_vector_clear_methods_need_no_type_annotations_and_preserve_other_state() {
    let mut buffer = FrameBuffer::new(support::linear_carbon_topology(1));
    buffer.set_step(Some(42));
    buffer
        .set_velocities(Some(&[Vector3::new(1.0, 2.0, 3.0)]))
        .unwrap();
    buffer
        .set_forces(Some(&[Vector3::new(4.0, 5.0, 6.0)]))
        .unwrap();
    let velocity_pointer = buffer.frame_view().velocities().unwrap().values().as_ptr();
    let force_pointer = buffer.frame_view().forces().unwrap().values().as_ptr();
    buffer.clear_velocities();
    assert!(buffer.frame_view().velocities().is_none());
    assert!(buffer.frame_view().forces().is_some());
    buffer.clear_forces();
    assert!(buffer.frame_view().forces().is_none());
    assert_eq!(buffer.frame_view().step(), Some(42));
    buffer.set_velocities(Some(&[Vector3::zero()])).unwrap();
    buffer.set_forces(Some(&[Vector3::zero()])).unwrap();
    assert_eq!(
        buffer.frame_view().velocities().unwrap().values().as_ptr(),
        velocity_pointer
    );
    assert_eq!(
        buffer.frame_view().forces().unwrap().values().as_ptr(),
        force_pointer
    );
}
