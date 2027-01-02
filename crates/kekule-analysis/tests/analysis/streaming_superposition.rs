//! Superposing streamed frames one at a time matches superposing the loaded
//! set.

use std::sync::Arc;

use kekule_analysis::alignment::{
    fit, fit_with, superpose, superpose_with, AlignmentOptions, AtomCorrespondence, Weighting,
};
use kekule_analysis::diagnostics::AnalysisErrorKind;
use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::properties::PropertyValue;
use kekule_core::structure::periodic;
use kekule_core::structure::{
    Forces, Geometry, Positions, Structure, StructureSet, StructureView, Velocities,
};
use kekule_core::topology::AtomSelection;
use kekule_core::units::Time;

use super::frames::{linear_carbon_topology, time_ordered, Frame};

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

const X: Vector3 = Vector3::new(1.0, 0.0, 0.0);
const Y: Vector3 = Vector3::new(0.0, 1.0, 0.0);
const Z: Vector3 = Vector3::new(0.0, 0.0, 1.0);

/// Asserts that geometry `index` of `set` has a cell of these vectors.
fn assert_cell(set: &StructureSet, index: usize, expected: [Vector3; 3]) {
    let vectors = set.get(index).unwrap().cell().unwrap().vectors();
    for (actual, expected) in vectors.iter().zip(expected) {
        assert!(
            (*actual - expected).norm() < 1.0e-12,
            "geometry {index}: {actual:?} != {expected:?}"
        );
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
fn superposition_streams_the_same_transforms_and_metadata_and_refuses_degenerate_frames() {
    let set = whole(&source());
    let topology = set.shared_topology();
    let selection = AtomSelection::all(Arc::clone(&topology));
    let mut expected = set.clone();
    let reports = superpose(&mut expected, 0, &selection).unwrap();
    // Every whole frame is frame 0 translated along x, so each superposes
    // exactly onto it, with zero RMSD.
    assert_positions(&expected, |_| {
        let x = XS[0];
        [[x, 0.2, 0.2], [x + 0.2, 0.2, 0.2], [x, 0.4, 0.2]]
    });
    for index in 0..expected.len() {
        assert!(reports.alignment(index).unwrap().rmsd.as_nm() < 1.0e-12);
        // The fitted rotation is the identity to rounding, so the cell is
        // the unit cube still.
        assert_cell(&expected, index, [X, Y, Z]);
    }
    let reference = set.get(0).unwrap();
    for index in 0..set.len() {
        let mut buffer = frame_of(&set, index);
        let report = fit(
            StructureView::new(&topology, &buffer).unwrap(),
            reference,
            &selection,
        )
        .unwrap();
        assert_eq!(&report, reports.alignment(index).unwrap());
        buffer.apply_rigid_transform(&report.transform).unwrap();
        assert_eq!(buffer, expected.geometries()[index]);
    }
    let mut buffer = frame_of(&set, 1);
    buffer.set_positions(&[Point3::origin(); 3]).unwrap();
    assert!(matches!(
        fit(
            StructureView::new(&topology, &buffer).unwrap(),
            reference,
            &selection
        )
        .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::DegenerateGeometry { .. })
    ));
}

#[test]
fn correspondence_streaming_matches_loaded_superposition_and_refuses_degenerate_frames() {
    let set = whole(&source());
    let moving = set.shared_topology();
    let first = set.get(0).unwrap().positions().values().to_vec();
    let turn = |p: Point3| Point3::new(-p.y + 2.0, p.x - 3.0, p.z + 1.0);
    // An independent reference with permuted atoms and an unpaired extra atom.
    let reference = Structure::new(
        linear_carbon_topology(4),
        Positions::from_nm([
            turn(first[2]),
            turn(first[0]),
            Point3::new(9.0, 9.0, 9.0),
            turn(first[1]),
        ])
        .unwrap(),
    )
    .unwrap();
    let reference_ids = reference.topology().atom_indices().collect::<Vec<_>>();
    let correspondence = AtomCorrespondence::from_pairs(
        Arc::clone(&moving),
        reference.shared_topology(),
        [(0, 1), (1, 3), (2, 0)]
            .map(|(a, b)| (moving.atom_indices().nth(a).unwrap(), reference_ids[b])),
    )
    .unwrap();
    let options = AlignmentOptions {
        weighting: Weighting::Explicit(&[4.0, 1.0, 2.0]),
        ..Default::default()
    };
    let mut loaded = set.clone();
    superpose_with(&mut loaded, &reference, &correspondence, &options).unwrap();
    // Every whole frame is frame 0 translated, and the paired reference
    // atoms are frame 0 turned rigidly, so every frame lands on them.
    assert_positions(&loaded, |_| {
        [turn(first[0]), turn(first[1]), turn(first[2])].map(|p| [p.x, p.y, p.z])
    });
    // The cell turns with the frame: a to +y, b to -x, c unchanged.
    for index in 0..loaded.len() {
        assert_cell(&loaded, index, [Y, -X, Z]);
    }
    let mut index = 0;
    for frame in set.iter() {
        let mut buffer = frame.geometry().clone();
        let source = buffer.clone();
        let (time, step) = (buffer.time(), buffer.step());
        let alignment = fit_with(
            StructureView::new(&moving, &buffer).unwrap(),
            &reference,
            &correspondence,
            &options,
        )
        .unwrap();
        buffer.apply_rigid_transform(&alignment.transform).unwrap();
        assert_eq!(buffer, loaded.geometries()[index]);
        assert_eq!(buffer.properties(), source.properties());
        assert_eq!((buffer.time(), buffer.step()), (time, step));
        assert!(time.is_some() && step.is_some());
        index += 1;
    }
    assert_eq!(index, set.len());
    for (actual, expected) in loaded.get(0).unwrap().positions().values()[..2]
        .iter()
        .zip([turn(first[0]), turn(first[1])])
    {
        assert!((*actual - expected).norm() < 1.0e-12);
    }

    let collapsed = Geometry::new(Positions::zeros(3));
    assert!(matches!(
        fit_with(
            StructureView::new(&moving, &collapsed).unwrap(),
            &reference,
            &correspondence,
            &options
        )
        .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::DegenerateGeometry { .. })
    ));
}
