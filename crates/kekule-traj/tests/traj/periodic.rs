use std::sync::Arc;

use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::structure::{Positions, StructureSet};
use kekule_traj::periodic::{self, UnwrapError, UnwrapErrorKind};

use crate::support::{linear_carbon_topology, time_ordered, Frame};

fn cell(length: f64) -> PeriodicCell {
    PeriodicCell::orthorhombic(Vector3::new(length, length, length), [true; 3]).unwrap()
}

fn frame(points: &[[f64; 3]], cell: Option<PeriodicCell>) -> Frame {
    let points = points
        .iter()
        .map(|p| Point3::new(p[0], p[1], p[2]))
        .collect::<Vec<_>>();
    let mut frame = Frame::new(Positions::from_nm(points).unwrap());
    frame.set_cell(cell);
    frame
}

fn xyz(set: &StructureSet, frame: usize) -> Vec<Point3> {
    set.get(frame).unwrap().positions().values().to_vec()
}

/// Asserts that `copy` has the geometries of `set` with only their positions
/// moved: the same count, and every cell, velocity, and force unchanged.
fn assert_only_positions_moved(set: &StructureSet, copy: &StructureSet) {
    assert_eq!(copy.len(), set.len());
    for (original, moved) in set.iter().zip(copy.iter()) {
        assert_eq!(moved.positions().len(), original.positions().len());
        assert_eq!(moved.cell(), original.cell());
        assert_eq!(moved.velocities(), original.velocities());
        assert_eq!(moved.forces(), original.forces());
    }
}

fn unwrapped(set: &StructureSet) -> Result<StructureSet, UnwrapError> {
    let mut copy = set.clone();
    periodic::unwrap_trajectory(&mut copy)?;
    assert_only_positions_moved(set, &copy);
    Ok(copy)
}

fn close(actual: Point3, expected: [f64; 3]) {
    let expected = Point3::new(expected[0], expected[1], expected[2]);
    assert!(
        (actual - expected).norm() < 1.0e-10,
        "{actual:?} != {expected:?}"
    );
}

#[test]
fn unwrapping_tracks_multiple_crossings_and_preserves_the_first_frame() {
    let topology = linear_carbon_topology(1);
    let frames = [0.9, 0.1, 0.4, 0.8, 0.2].map(|x| frame(&[[x, 0.0, 0.0]], Some(cell(1.0))));
    let mut set = time_ordered(topology.clone(), frames);
    let before = format!("{set:?}");
    let unwrapped = unwrapped(&set).unwrap();
    assert_eq!(xyz(&unwrapped, 0), xyz(&set, 0));
    for (frame, expected) in [0.9, 1.1, 1.4, 1.8, 2.2].into_iter().enumerate() {
        close(xyz(&unwrapped, frame)[0], [expected, 0.0, 0.0]);
    }
    assert!(Arc::ptr_eq(&topology, &unwrapped.shared_topology()));
    assert_eq!(format!("{set:?}"), before);
    periodic::unwrap_trajectory(&mut set).unwrap();
    assert_eq!(format!("{set:?}"), format!("{unwrapped:?}"));
}

#[test]
fn unwrapping_uses_current_triclinic_cells_and_only_periodic_fractional_axes() {
    let topology = linear_carbon_topology(1);
    let first = PeriodicCell::new(
        [
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.4, 1.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
        ],
        [true, false, true],
    )
    .unwrap();
    let second = PeriodicCell::new(
        [
            Vector3::new(2.0, 0.0, 0.0),
            Vector3::new(0.6, 1.5, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
        ],
        [true, false, true],
    )
    .unwrap();
    // Fractional positions (0.9, 0.1, 0.0) -> (0.1, 1.4, 0.0).
    let set = time_ordered(
        topology,
        [
            frame(&[[0.94, 0.1, 0.0]], Some(first)),
            frame(&[[1.04, 2.1, 0.0]], Some(second)),
        ],
    );
    let unwrapped = unwrapped(&set).unwrap();
    // The first frame is the reference and stays.
    close(xyz(&unwrapped, 0)[0], [0.94, 0.1, 0.0]);
    // Unwrapped fractional position (1.1, 1.4, 0.0) in the second cell.
    close(xyz(&unwrapped, 1)[0], [3.04, 2.1, 0.0]);
    assert_eq!(unwrapped.get(1).unwrap().cell(), Some(&second));
}

#[test]
fn unwrapping_failures_are_transactional_and_include_frame_context() {
    let topology = linear_carbon_topology(1);
    let mut missing = time_ordered(
        topology.clone(),
        [
            frame(&[[0.9, 0.0, 0.0]], Some(cell(1.0))),
            frame(&[[0.1, 0.0, 0.0]], None),
        ],
    );
    let before = format!("{missing:?}");
    assert!(matches!(
        periodic::unwrap_trajectory(&mut missing).map_err(|error| error.kind().clone()),
        Err(UnwrapErrorKind::MissingCell { frame: 1 })
    ));
    assert_eq!(format!("{missing:?}"), before);

    let mut ambiguous = time_ordered(
        topology.clone(),
        [
            frame(&[[0.9, 0.0, 0.0]], Some(cell(1.0))),
            frame(&[[0.4, 0.0, 0.0]], Some(cell(1.0))),
        ],
    );
    let before = format!("{ambiguous:?}");
    assert!(matches!(
        periodic::unwrap_trajectory(&mut ambiguous).map_err(|error| error.kind().clone()),
        Err(UnwrapErrorKind::AmbiguousDisplacement {
            frame: 1,
            axis: 0,
            ..
        })
    ));
    assert_eq!(format!("{ambiguous:?}"), before);

    let partial =
        PeriodicCell::orthorhombic(Vector3::new(1.0, 1.0, 1.0), [true, false, false]).unwrap();
    let changed = time_ordered(
        topology,
        [
            frame(&[[0.0; 3]], Some(cell(1.0))),
            frame(&[[0.1; 3]], Some(partial)),
        ],
    );
    assert!(matches!(
        unwrapped(&changed).map_err(|error| error.kind().clone()),
        Err(UnwrapErrorKind::PeriodicAxesChanged { frame: 1 })
    ));
}

#[test]
fn empty_trajectories_and_single_atom_molecules_need_no_special_cases() {
    let topology = linear_carbon_topology(1);
    let empty = StructureSet::new(topology.clone());
    assert!(unwrapped(&empty).unwrap().is_empty());
    let single = time_ordered(topology, [frame(&[[3.0, 4.0, 5.0]], Some(cell(1.0)))]);
    assert_eq!(xyz(&unwrapped(&single).unwrap(), 0), xyz(&single, 0));
}
