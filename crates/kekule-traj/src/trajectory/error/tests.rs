use std::error::Error;
use std::sync::Arc;

use kekule_core::diagnostics::{EditError, EditErrorKind};
use kekule_core::math::Point3;
use kekule_core::properties::{PropertyKey, PropertyValue};
use kekule_core::structure::{Geometry, Positions, StructureSet};

use super::{TrajectoryIoError, TrajectoryIoErrorKind};

/// The source of `error`, as the geometry error it must be.
fn edit_source(error: &TrajectoryIoError) -> &EditError {
    error
        .source()
        .and_then(|source| source.downcast_ref::<EditError>())
        .expect("an invalid geometry keeps the geometry's error")
}

#[test]
fn an_invalid_geometry_keeps_the_geometry_error_as_its_source() {
    let position_error = Positions::from_nm([Point3::new(f64::NAN, 0.0, 0.0)]).unwrap_err();
    let error = TrajectoryIoError::invalid_geometry(position_error.clone());
    assert_eq!(error.kind(), TrajectoryIoErrorKind::InvalidGeometry);
    assert_eq!(edit_source(&error).to_string(), position_error.to_string());
}

/// A structure set that refuses a frame as an invalid geometry wraps the
/// geometry's own error; the trajectory error keeps that error as its
/// source, as it kept the set error's geometry cause before, so the chain
/// an application walks does not gain the set's sentence.
#[test]
fn a_set_refusing_a_geometry_gives_the_geometry_error_as_the_source() {
    let topology = Arc::new(
        kekule_chem::smiles::read("CC", &Default::default())
            .unwrap()
            .topology,
    );
    let refused = StructureSet::new(Arc::clone(&topology))
        .push(Geometry::new(Positions::zeros(3)))
        .unwrap_err();
    assert_eq!(refused.kind(), &EditErrorKind::InvalidGeometry);
    let geometry_error = refused
        .source()
        .and_then(|source| source.downcast_ref::<EditError>())
        .expect("the set keeps the geometry's error")
        .clone();

    let error = TrajectoryIoError::invalid_set_geometry(refused);
    assert_eq!(error.kind(), TrajectoryIoErrorKind::InvalidGeometry);
    let source = edit_source(&error);
    assert_eq!(source, &geometry_error);
    assert_eq!(
        source.source().map(ToString::to_string),
        geometry_error.source().map(ToString::to_string)
    );
}

/// Any other set failure stays the source itself.
#[test]
fn another_set_failure_stays_the_source() {
    let topology = Arc::new(
        kekule_chem::smiles::read("CC", &Default::default())
            .unwrap()
            .topology,
    );
    let geometry = |value| {
        let mut geometry = Geometry::new(Positions::zeros(2));
        geometry
            .properties_mut()
            .owner_mut()
            .insert(PropertyKey::new("energy").unwrap(), value)
            .unwrap();
        geometry
    };
    let refused = StructureSet::from_geometries(
        Arc::clone(&topology),
        [
            geometry(PropertyValue::Int(3)),
            geometry(PropertyValue::Bool(true)),
        ],
    )
    .unwrap_err();
    assert_ne!(refused.kind(), &EditErrorKind::InvalidGeometry);
    let error = TrajectoryIoError::invalid_set_geometry(refused.clone());
    assert_eq!(edit_source(&error), &refused);
}
