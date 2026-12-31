//! `GeometryBuilder`: a decoded frame checked against a topology and
//! published as a new geometry or into a reused one.

use std::sync::Arc;

use kekule_chem::smiles;
use kekule_core::diagnostics::EditErrorKind;
use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::properties::{OwnerProperties, PropertyKey, PropertyUnit, PropertyValue};
use kekule_core::structure::{Geometry, GeometryBuilder, Positions};
use kekule_core::units::{LengthUnit, Time};

fn water() -> Arc<kekule_core::topology::Topology> {
    Arc::new(
        smiles::read("[H]O[H]", &Default::default())
            .unwrap()
            .topology,
    )
}

const POINTS: [Point3; 3] = [
    Point3::new(1.0, 2.0, 3.0),
    Point3::new(4.0, 5.0, 6.0),
    Point3::new(7.0, 8.0, 9.0),
];

#[test]
fn a_built_geometry_has_the_state_given_in_nm() {
    let topology = water();
    let velocities = [Vector3::new(0.1, 0.0, 0.0); 3];
    let forces = [Vector3::new(0.0, -1.0, 0.0); 3];
    let cell = PeriodicCell::orthorhombic(Vector3::new(2.0, 3.0, 4.0), [true; 3]).unwrap();
    let mut owner = OwnerProperties::new();
    let key = PropertyKey::new("lambda").unwrap();
    owner
        .insert(
            key.clone(),
            PropertyValue::Real {
                value: 0.5,
                unit: PropertyUnit::Dimensionless,
            },
        )
        .unwrap();
    let geometry = GeometryBuilder::new(&POINTS[..])
        .with_length_unit(LengthUnit::Angstrom)
        .with_cell(cell)
        .with_velocities(&velocities[..])
        .with_forces(&forces[..])
        .with_time(Time::from_ps(2.5))
        .with_step(7)
        .with_owner_properties(owner.clone())
        .build(&topology)
        .unwrap();
    let expected = Positions::from_angstrom(POINTS).unwrap();
    assert_eq!(geometry.positions(), &expected);
    assert_eq!(geometry.cell(), Some(&cell));
    assert_eq!(geometry.velocities().unwrap().values(), velocities);
    assert_eq!(geometry.forces().unwrap().values(), forces);
    assert_eq!(geometry.time(), Some(Time::from_ps(2.5)));
    assert_eq!(geometry.step(), Some(7));
    assert_eq!(geometry.properties().owner(), &owner);

    // Positions are nm unless a unit is given, and nothing else is set.
    let bare = GeometryBuilder::new(&POINTS[..]).build(&topology).unwrap();
    assert_eq!(bare.positions(), &Positions::from_nm(POINTS).unwrap());
    assert_eq!(bare, Geometry::new(Positions::from_nm(POINTS).unwrap()));
}

#[test]
fn a_fill_replaces_every_field_of_a_reused_geometry() {
    let topology = water();
    let velocities = [Vector3::new(0.1, 0.0, 0.0); 3];
    let mut frame = GeometryBuilder::new(&POINTS[..])
        .with_velocities(&velocities[..])
        .with_time(Time::from_ps(1.0))
        .with_step(1)
        .build(&topology)
        .unwrap();
    let next = [Point3::new(0.5, 0.5, 0.5); 3];
    GeometryBuilder::new(&next[..])
        .with_step(2)
        .fill(&topology, &mut frame)
        .unwrap();
    // State the second frame lacks is cleared, not kept.
    assert_eq!(
        frame,
        GeometryBuilder::new(&next[..])
            .with_step(2)
            .build(&topology)
            .unwrap()
    );
    assert!(frame.velocities().is_none());
    assert_eq!(frame.time(), None);

    // A geometry of another atom count is refilled to this topology's.
    let mut other = Geometry::new(Positions::from_nm([Point3::new(0.0, 0.0, 0.0)]).unwrap());
    GeometryBuilder::new(&next[..])
        .fill(&topology, &mut other)
        .unwrap();
    assert_eq!(other.atom_count(), 3);
}

#[test]
fn a_failed_fill_leaves_the_geometry_unchanged() {
    let topology = water();
    let mut frame = GeometryBuilder::new(&POINTS[..])
        .with_step(1)
        .build(&topology)
        .unwrap();
    let before = frame.clone();

    let short = &POINTS[..2];
    let error = GeometryBuilder::new(short)
        .fill(&topology, &mut frame)
        .unwrap_err();
    assert!(crate::support::is_dense_array_failure(&error), "{error:?}");
    let velocities = [Vector3::new(0.0, 0.0, 0.0); 2];
    let error = GeometryBuilder::new(&POINTS[..])
        .with_velocities(&velocities[..])
        .fill(&topology, &mut frame)
        .unwrap_err();
    assert!(crate::support::is_dense_array_failure(&error), "{error:?}");
    // Finite in metres, but not once converted to nm.
    let huge = [Point3::new(f64::MAX, 0.0, 0.0), POINTS[1], POINTS[2]];
    let error = GeometryBuilder::new(&huge[..])
        .with_length_unit(LengthUnit::Meter)
        .fill(&topology, &mut frame)
        .unwrap_err();
    assert!(crate::support::is_dense_array_failure(&error), "{error:?}");
    let error = GeometryBuilder::new(&POINTS[..])
        .with_time(Time::from_ps(f64::NAN))
        .fill(&topology, &mut frame)
        .unwrap_err();
    assert_eq!(
        crate::support::edit_failure(&error),
        (
            EditErrorKind::NonFinite { index: None },
            "The time is not finite.".to_owned()
        )
    );
    assert_eq!(frame, before);
}

#[test]
fn owned_arrays_move_into_a_built_geometry_without_a_copy() {
    let topology = water();
    let positions = POINTS.to_vec();
    let velocities = vec![Vector3::new(0.1, 0.0, 0.0); 3];
    let forces = vec![Vector3::new(0.0, 1.0, 0.0); 3];
    let addresses = (positions.as_ptr(), velocities.as_ptr(), forces.as_ptr());
    // Positions in ångström are converted to nm in place.
    let geometry = GeometryBuilder::new(positions)
        .with_length_unit(LengthUnit::Angstrom)
        .with_velocities(velocities)
        .with_forces(forces)
        .build(&topology)
        .unwrap();
    assert_eq!(geometry.positions().values().as_ptr(), addresses.0);
    assert_eq!(
        geometry.velocities().unwrap().values().as_ptr(),
        addresses.1
    );
    assert_eq!(geometry.forces().unwrap().values().as_ptr(), addresses.2);
    assert_eq!(
        geometry.positions(),
        &Positions::from_angstrom(POINTS).unwrap()
    );
}

#[test]
fn build_and_fill_agree_on_results_and_errors() {
    let topology = water();
    let velocities = [Vector3::new(0.1, 0.0, 0.0); 3];
    let builder = GeometryBuilder::new(&POINTS[..])
        .with_length_unit(LengthUnit::Bohr)
        .with_velocities(&velocities[..])
        .with_step(4);
    let mut filled = Geometry::default();
    builder.fill(&topology, &mut filled).unwrap();
    assert_eq!(builder.build(&topology).unwrap(), filled);

    let short = [Vector3::new(0.0, 0.0, 0.0); 2];
    let not_finite = [Point3::new(f64::NAN, 0.0, 0.0), POINTS[1], POINTS[2]];
    let failing = [
        GeometryBuilder::new(&POINTS[..2]),
        GeometryBuilder::new(&not_finite[..]),
        GeometryBuilder::new(&POINTS[..]).with_forces(&short[..]),
        // Positions are checked before velocities.
        GeometryBuilder::new(&not_finite[..]).with_velocities(&short[..]),
        GeometryBuilder::new(&POINTS[..]).with_time(Time::from_ps(f64::INFINITY)),
    ];
    for builder in failing {
        let filled = builder
            .fill(&topology, &mut Geometry::default())
            .unwrap_err();
        let built = builder.build(&topology).unwrap_err();
        assert_eq!(built, filled);
    }
}
