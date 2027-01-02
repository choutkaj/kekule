//! Making molecules whole, imaging them and unwrapping them through time,
//! on a set and one frame at a time.

use std::sync::Arc;

use kekule_core::diagnostics::{GeometryError, GeometryErrorKind, TopologyMismatch};
use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::properties::PropertyValue;
use kekule_core::structure::periodic::{self, FrameUnwrapper, MoleculeImager};
use kekule_core::structure::{Forces, Geometry, Positions, StructureSet, Velocities};
use kekule_core::topology::{AtomSelection, Topology, TopologyEditor};
use kekule_core::units::Time;

/// A frame a test unwraps: a geometry, with its time and MD step.
type Frame = Geometry;

/// A chain of `atom_count` singly bonded carbons.
fn linear_carbon_topology(atom_count: usize) -> Arc<Topology> {
    let mut editor = TopologyEditor::new();
    let atoms = (0..atom_count)
        .map(|_| {
            editor
                .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
                .unwrap()
        })
        .collect::<Vec<_>>();
    for pair in atoms.windows(2) {
        editor
            .add_bond(pair[0], pair[1], BondOrder::Single)
            .unwrap();
    }
    Arc::new(editor.finish().unwrap().0)
}

/// The set of `frames`, in the order given.
fn time_ordered(
    topology: impl Into<Arc<Topology>>,
    frames: impl IntoIterator<Item = Frame>,
) -> StructureSet {
    StructureSet::from_geometries(topology, frames).unwrap()
}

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

fn unwrapped(set: &StructureSet) -> Result<StructureSet, GeometryError> {
    let mut copy = set.clone();
    periodic::unwrap_frames(&mut copy)?;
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
    periodic::unwrap_frames(&mut set).unwrap();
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
        periodic::unwrap_frames(&mut missing).map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::MissingCell { frame: 1 })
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
        periodic::unwrap_frames(&mut ambiguous).map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::AmbiguousDisplacement {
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
        Err(GeometryErrorKind::PeriodicAxesChanged { frame: 1 })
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

/// The x coordinate of atom 0 in each frame of [`source`].
const XS: [f64; 5] = [0.9, 0.1, 0.4, 0.8, 0.2];

/// Five frames of a three-carbon chain in a 1 nm cubic cell: atom 0 at
/// `(x, 0.2, 0.2)`, atom 1 at `(x + 0.2, 0.2, 0.2)` wrapped into the cell,
/// and atom 2 at `(x, 0.4, 0.2)`, for each `x` of [`XS`].
fn source() -> StructureSet {
    let mut frames = Vec::new();
    for (index, x) in XS.into_iter().enumerate() {
        let mut frame = Frame::new(
            Positions::from_nm([
                Point3::new(x, 0.2, 0.2),
                Point3::new((x + 0.2) % 1.0, 0.2, 0.2),
                Point3::new(x, 0.4, 0.2),
            ])
            .unwrap(),
        );
        frame.set_cell(Some(
            PeriodicCell::orthorhombic(Vector3::new(1.0, 1.0, 1.0), [true; 3]).unwrap(),
        ));
        frame.set_time(Some(Time::from_ps(index as f64))).unwrap();
        frame.set_step(Some(index as u64 * 10));
        frame.set_velocities(Some(Velocities::zeros(3))).unwrap();
        frame.set_forces(Some(Forces::zeros(3))).unwrap();
        frame
            .properties_mut()
            .owner_mut()
            .insert(String::from("label"), PropertyValue::Int(index as i64))
            .unwrap();
        frames.push(frame);
    }
    time_ordered(linear_carbon_topology(3), frames)
}

/// Asserts that every geometry of `set` has the positions `expected` gives
/// for its index, and the zero velocities and forces of [`source`].
fn assert_positions(set: &StructureSet, expected: impl Fn(usize) -> [[f64; 3]; 3]) {
    assert_eq!(set.len(), XS.len());
    for (index, geometry) in set.iter().enumerate() {
        let positions = geometry.positions().values();
        for (atom, (a, e)) in positions.iter().zip(expected(index)).enumerate() {
            let e = Point3::new(e[0], e[1], e[2]);
            assert!(
                (*a - e).norm() < 1.0e-12,
                "geometry {index} atom {atom}: {a:?} != {e:?}"
            );
        }
        assert_eq!(geometry.velocities(), Some(&Velocities::zeros(3)));
        assert_eq!(geometry.forces(), Some(&Forces::zeros(3)));
    }
}

/// `set` made whole. The first atom of each frame stays and atom 1 takes
/// its image 0.2 nm along x from it, so no bond crosses the cell.
fn whole(set: &StructureSet) -> StructureSet {
    let mut whole = set.clone();
    periodic::make_molecules_whole(&mut whole).unwrap();
    assert_positions(&whole, |index| {
        let x = XS[index];
        [[x, 0.2, 0.2], [x + 0.2, 0.2, 0.2], [x, 0.4, 0.2]]
    });
    whole
}

/// A copy of geometry `index` of `set`, as a reader fills a frame.
fn frame_of(set: &StructureSet, index: usize) -> Geometry {
    set.geometries()[index].clone()
}

#[test]
fn streaming_and_loaded_whole_image_and_unwrap_preserve_identical_complete_frames() {
    let set = source();
    let topology = set.shared_topology();
    let anchors = AtomSelection::all(Arc::clone(&topology));
    let imager = MoleculeImager::new(topology.clone());
    let expected_whole = whole(&set);
    let mut expected_image = set.clone();
    periodic::image_molecules(&mut expected_image, &anchors).unwrap();
    // Imaging moves the whole molecule's geometric center, (x + 1/15, 4/15,
    // 0.2), to the cell center in every frame.
    let (dx, dy) = (1.0 / 15.0, 4.0 / 15.0);
    assert_positions(&expected_image, |_| {
        [
            [0.5 - dx, 0.7 - dy, 0.5],
            [0.7 - dx, 0.7 - dy, 0.5],
            [0.5 - dx, 0.9 - dy, 0.5],
        ]
    });
    let mut expected_unwrap = expected_whole.clone();
    periodic::unwrap_frames(&mut expected_unwrap).unwrap();
    // Each atom moves by under half a cell between frames: atom 0 by +0.2
    // (crossing x = 1), +0.3, +0.4, and +0.4 (crossing again).
    let unwrapped_xs = [0.9, 1.1, 1.4, 1.8, 2.2];
    assert_positions(&expected_unwrap, |index| {
        let x = unwrapped_xs[index];
        [[x, 0.2, 0.2], [x + 0.2, 0.2, 0.2], [x, 0.4, 0.2]]
    });
    let mut unwrapper = FrameUnwrapper::new(topology.clone());
    for index in 0..set.len() {
        let mut buffer = frame_of(&set, index);
        let mut image = buffer.clone();
        imager.image(index, &mut image, &anchors).unwrap();
        assert_eq!(image, expected_image.geometries()[index]);
        imager.make_whole(index, &mut buffer).unwrap();
        assert_eq!(buffer, expected_whole.geometries()[index]);
        unwrapper.unwrap(index, &mut buffer).unwrap();
        assert_eq!(buffer, expected_unwrap.geometries()[index]);
        // The same unwrapper survives processing-chunk boundaries.
        assert_eq!(unwrapper.last_frame_index(), Some(index));
        let mut buffer = frame_of(&set, index);
        imager.image(index, &mut buffer, &anchors).unwrap();
        assert_eq!(buffer, image);
    }
}

#[test]
fn unwrapper_rejects_skips_reordering_and_failures_without_advancing_and_supports_reset() {
    let set = source();
    let topology = set.shared_topology();
    let mut unwrapper = FrameUnwrapper::new(topology.clone());
    let mut buffer = frame_of(&set, 0);
    unwrapper.unwrap(10, &mut buffer).unwrap();
    let mut buffer = frame_of(&set, 1);
    let before = format!("{buffer:?}");
    for index in [10, 9, 12] {
        assert_eq!(
            unwrapper
                .unwrap(index, &mut buffer)
                .map_err(|error| error.kind().clone()),
            Err(GeometryErrorKind::NonSequentialFrame {
                previous: 10,
                frame: index
            })
        );
        assert_eq!(format!("{buffer:?}"), before);
        assert_eq!(unwrapper.last_frame_index(), Some(10));
    }
    let cell = buffer.cell().copied();
    buffer.set_cell(None);
    let missing = format!("{buffer:?}");
    assert_eq!(
        unwrapper
            .unwrap(11, &mut buffer)
            .map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::MissingCell { frame: 11 })
    );
    assert_eq!(format!("{buffer:?}"), missing);
    assert_eq!(unwrapper.last_frame_index(), Some(10));
    buffer.set_cell(cell);
    unwrapper.unwrap(11, &mut buffer).unwrap();
    assert_eq!(unwrapper.last_frame_index(), Some(11));
    unwrapper.reset();
    let mut buffer = frame_of(&set, 0);
    let before = buffer.clone();
    unwrapper.unwrap(100, &mut buffer).unwrap();
    assert_eq!(buffer, before);
    // A frame of another atom count is refused.
    let mut foreign = Geometry::new(Positions::zeros(4));
    assert_eq!(
        unwrapper
            .unwrap(101, &mut foreign)
            .map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::TopologyMismatch(
            TopologyMismatch::Frame(101)
        ))
    );
    assert_eq!(unwrapper.last_frame_index(), Some(100));
    assert_eq!(
        MoleculeImager::new(topology)
            .make_whole(8, &mut foreign)
            .map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::TopologyMismatch(
            TopologyMismatch::Frame(8)
        ))
    );
}

#[test]
fn unwrapping_checks_that_time_increases_transactionally() {
    let mut set = source();
    {
        let mut geometry = set.get_mut(2).unwrap();
        geometry.set_time(Some(Time::from_ps(-1.0))).unwrap();
        geometry.set_step(Some(20));
    }
    let before = format!("{set:?}");
    assert_eq!(
        periodic::unwrap_frames(&mut set).map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::NonMonotonicTime { frame: 2 })
    );
    assert_eq!(format!("{set:?}"), before);
}

#[test]
fn ambiguous_crossings_and_changed_axes_do_not_advance_streaming_state() {
    let set = source();
    let topology = set.shared_topology();
    let mut unwrapper = FrameUnwrapper::new(topology.clone());
    let mut buffer = frame_of(&set, 0);
    unwrapper.unwrap(0, &mut buffer).unwrap();
    let mut buffer = frame_of(&set, 1);
    let mut points = buffer.positions().values().to_vec();
    points[0].x = 1.4; // Half a cell from the previous x = 0.9.
    buffer.set_positions(&points).unwrap();
    let before = buffer.clone();
    assert!(matches!(
        unwrapper
            .unwrap(1, &mut buffer)
            .map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::AmbiguousDisplacement {
            frame: 1,
            axis: 0,
            ..
        })
    ));
    assert_eq!(buffer, before);
    assert_eq!(unwrapper.last_frame_index(), Some(0));
    let mut buffer = frame_of(&set, 1);
    buffer.set_cell(Some(
        PeriodicCell::orthorhombic(Vector3::new(1.0, 1.0, 1.0), [true, true, false]).unwrap(),
    ));
    let before = buffer.clone();
    assert_eq!(
        unwrapper
            .unwrap(1, &mut buffer)
            .map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::PeriodicAxesChanged { frame: 1 })
    );
    assert_eq!(buffer, before);
    assert_eq!(unwrapper.last_frame_index(), Some(0));
    let mut buffer = frame_of(&set, 1);
    unwrapper.unwrap(1, &mut buffer).unwrap();
    let mut unwrapped = set.clone();
    periodic::unwrap_frames(&mut unwrapped).unwrap();
    // Unwrapped atom by atom: atom 0 and atom 2 move as in the whole
    // molecule; atom 1 starts wrapped at 0.1 and moves by +0.2, +0.3, +0.4
    // (from 0.6 to 0.0, crossing x = 1), and +0.4.
    let atom_0_xs = [0.9, 1.1, 1.4, 1.8, 2.2];
    let atom_1_xs = [0.1, 0.3, 0.6, 1.0, 1.4];
    assert_positions(&unwrapped, |index| {
        let (x, x1) = (atom_0_xs[index], atom_1_xs[index]);
        [[x, 0.2, 0.2], [x1, 0.2, 0.2], [x, 0.4, 0.2]]
    });
    assert_eq!(buffer, unwrapped.geometries()[1]);
}
