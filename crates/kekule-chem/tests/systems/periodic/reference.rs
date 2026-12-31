//! Imaging molecules onto a reference, on a set and one geometry at a time.

use kekule_core::diagnostics::{GeometryError, GeometryErrorKind, TopologyMismatch};
use std::sync::Arc;

use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::properties::{PropertyKey, PropertyValue};
use kekule_core::structure::periodic::{self, MoleculeImager};
use kekule_core::structure::{Forces, Geometry, Positions, StructureSet, Velocities};
use kekule_core::units::Time;

use super::{time_ordered, topology};

fn cubic() -> PeriodicCell {
    PeriodicCell::orthorhombic(Vector3::new(1.0, 1.0, 1.0), [true; 3]).unwrap()
}

fn frame(points: &[[f64; 3]], cell: Option<PeriodicCell>, index: usize) -> Geometry {
    let points: Vec<_> = points
        .iter()
        .map(|p| Point3::new(p[0], p[1], p[2]))
        .collect();
    let count = points.len();
    let mut frame = Geometry::new(Positions::from_nm(points).unwrap());
    frame.set_cell(cell);
    frame.set_time(Some(Time::from_ps(index as f64))).unwrap();
    frame.set_step(Some(index as u64 * 10));
    frame
        .set_velocities(Some(Velocities::zeros(count)))
        .unwrap();
    frame.set_forces(Some(Forces::zeros(count))).unwrap();
    frame
        .properties_mut()
        .owner_mut()
        .insert(
            PropertyKey::new("label").unwrap(),
            PropertyValue::Int(index as i64),
        )
        .unwrap();
    frame
}

fn points(buffer: &Geometry) -> Vec<Point3> {
    buffer.positions().values().to_vec()
}

fn close(actual: &[Point3], expected: &[[f64; 3]]) {
    assert_eq!(actual.len(), expected.len());
    for (a, e) in actual.iter().zip(expected) {
        let e = Point3::new(e[0], e[1], e[2]);
        assert!((*a - e).norm() < 1.0e-12, "{actual:?} != {expected:?}");
    }
}

/// Images a copy of `set[frame]` onto `set[reference]`, checking that the
/// copy keeps the frame's cell and atom count.
fn imaged(set: &StructureSet, frame: usize, reference: usize) -> Result<Geometry, GeometryError> {
    let imager = MoleculeImager::new(set.shared_topology());
    let mut buffer = set.geometries()[frame].clone();
    imager.image_onto(frame, &mut buffer, &set.get(reference).unwrap())?;
    let original = set.get(frame).unwrap();
    assert_eq!(buffer.cell(), original.cell());
    assert_eq!(buffer.positions().len(), original.positions().len());
    Ok(buffer)
}

#[test]
fn a_molecule_crossing_the_boundary_is_imaged_onto_references_before_and_after_it() {
    // An ethane-like C–C molecule and a lone O atom. Between frames 0 and 1 the
    // C–C molecule crosses x = 1 and is wrapped back; the O atom stays put.
    let topology = Arc::new(
        kekule_chem::smiles::read("CC.O", &Default::default())
            .unwrap()
            .topology,
    );
    let before = frame(
        &[[0.9, 0.5, 0.5], [1.05, 0.5, 0.5], [0.5, 0.5, 0.5]],
        Some(cubic()),
        0,
    );
    let after = frame(
        &[[0.0, 0.5, 0.5], [0.15, 0.5, 0.5], [0.5, 0.5, 0.5]],
        Some(cubic()),
        1,
    );
    let set = time_ordered(topology, [before, after]);

    // Reference before the frame: the molecule continues past x = 1.
    let forward = imaged(&set, 1, 0).unwrap();
    close(
        &points(&forward),
        &[[1.0, 0.5, 0.5], [1.15, 0.5, 0.5], [0.5, 0.5, 0.5]],
    );
    // Reference after the frame: the molecule continues below x = 0.
    let backward = imaged(&set, 0, 1).unwrap();
    close(
        &points(&backward),
        &[[-0.1, 0.5, 0.5], [0.05, 0.5, 0.5], [0.5, 0.5, 0.5]],
    );

    // Everything but positions is kept.
    for (buffer, index) in [(&forward, 1), (&backward, 0)] {
        let original = set.get(index).unwrap();
        assert_eq!(buffer.cell(), original.cell());
        assert_eq!(buffer.time(), original.time());
        assert_eq!(buffer.step(), original.step());
        assert_eq!(buffer.velocities(), original.velocities());
        assert_eq!(buffer.forces(), original.forces());
        assert_eq!(buffer.properties(), original.properties());
    }

    // The in-memory form matches the streaming form frame by frame.
    let reference = set.get(0).unwrap().to_structure();
    let mut loaded = set.clone();
    periodic::image_onto(&mut loaded, &reference).unwrap();
    // Frame 0 is the reference itself and stays; frame 1 continues past x = 1.
    close(
        loaded.get(0).unwrap().positions().values(),
        &[[0.9, 0.5, 0.5], [1.05, 0.5, 0.5], [0.5, 0.5, 0.5]],
    );
    close(
        loaded.get(1).unwrap().positions().values(),
        &[[1.0, 0.5, 0.5], [1.15, 0.5, 0.5], [0.5, 0.5, 0.5]],
    );
    for (imaged, original) in loaded.iter().zip(set.iter()) {
        assert_eq!(imaged.cell(), original.cell());
        assert_eq!(imaged.velocities(), original.velocities());
        assert_eq!(imaged.forces(), original.forces());
    }
    for index in 0..loaded.len() {
        let streamed = imaged(&set, index, 0).unwrap();
        assert_eq!(
            streamed.clone(),
            loaded.get(index).unwrap().payload().clone()
        );
    }
    // Imaging is idempotent: a frame imaged onto itself is unchanged.
    let itself = imaged(&set, 1, 1).unwrap();
    assert_eq!(itself.clone(), set.get(1).unwrap().payload().clone());
}

#[test]
fn whole_molecules_move_together_even_when_their_atoms_straddle_half_a_cell() {
    let topology = topology(&["C", "C"], &[(0, 1)]);
    let reference = frame(&[[0.0, 0.5, 0.5], [0.15, 0.5, 0.5]], Some(cubic()), 0);
    // Atom 0 is 0.44 and atom 1 is 0.55 from its reference position: per-atom
    // images would move atom 1 alone and split the molecule.
    let moved = frame(&[[0.44, 0.5, 0.5], [0.7, 0.5, 0.5]], Some(cubic()), 1);
    let set = time_ordered(topology, [reference, moved]);
    close(
        &points(&imaged(&set, 1, 0).unwrap()),
        &[[0.44, 0.5, 0.5], [0.7, 0.5, 0.5]],
    );
}

#[test]
fn triclinic_and_partially_periodic_cells_use_exact_lattice_images() {
    let a = Vector3::new(1.0, 0.0, 0.0);
    let b = Vector3::new(0.5, 0.9, 0.0);
    let c = Vector3::new(0.2, 0.1, 1.0);
    let cell = |axes| PeriodicCell::new([a, b, c], axes).unwrap();
    let topology = topology(&["O"], &[]);
    let near = Point3::new(0.15, 0.12, 0.5);
    let shifted = near + b - a + c;
    let at = |p: Point3| [p.x, p.y, p.z];

    for (axes, expected) in [
        // Every lattice translation is removed.
        ([true; 3], near),
        // Along the nonperiodic c axis no image exists, so c remains.
        ([true, true, false], near + c),
    ] {
        let set = time_ordered(
            topology.clone(),
            [
                frame(&[at(Point3::new(0.1, 0.1, 0.5))], Some(cell(axes)), 0),
                frame(&[at(shifted)], Some(cell(axes)), 1),
            ],
        );
        close(&points(&imaged(&set, 1, 0).unwrap()), &[at(expected)]);
    }
}

#[test]
fn imaging_onto_a_reference_requires_the_frame_cell_and_is_transactional() {
    let topology = topology(&["C", "C"], &[(0, 1)]);
    let with_cell = frame(&[[0.0, 0.5, 0.5], [0.15, 0.5, 0.5]], Some(cubic()), 0);
    let without_cell = frame(&[[0.9, 0.5, 0.5], [1.05, 0.5, 0.5]], None, 1);
    let set = time_ordered(topology.clone(), [with_cell, without_cell]);
    let imager = MoleculeImager::new(topology.clone());

    // A frame without a cell has no lattice to image by.
    let mut buffer = set.geometries()[1].clone();
    let snapshot = format!("{buffer:?}");
    assert_eq!(
        imager
            .image_onto(1, &mut buffer, &set.get(0).unwrap())
            .map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::MissingCell { frame: 1 })
    );
    assert_eq!(format!("{buffer:?}"), snapshot);
    let mut loaded = set.clone();
    let reference = set.get(0).unwrap().to_structure();
    assert_eq!(
        periodic::image_onto(&mut loaded, &reference).map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::MissingCell { frame: 1 })
    );
    assert_eq!(format!("{loaded:?}"), format!("{set:?}"));

    // A reference without a cell is fine: only the frame's cell is used.
    close(
        &points(&imaged(&set, 0, 1).unwrap()),
        &[[1.0, 0.5, 0.5], [1.15, 0.5, 0.5]],
    );

    // Foreign layouts and unbound frames fail without changing the frame.
    let foreign = time_ordered(
        super::topology(&["C", "C"], &[(0, 1)]),
        [frame(&[[0.0; 3], [0.15, 0.0, 0.0]], Some(cubic()), 0)],
    );
    let mut buffer = set.geometries()[0].clone();
    let snapshot = format!("{buffer:?}");
    assert_eq!(
        imager
            .image_onto(0, &mut buffer, &foreign.get(0).unwrap())
            .map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::TopologyMismatch(
            TopologyMismatch::Reference
        ))
    );
    let mut unbound = Geometry::new(Positions::zeros(3));
    assert_eq!(
        imager
            .image_onto(4, &mut unbound, &set.get(0).unwrap())
            .map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::TopologyMismatch(
            TopologyMismatch::Frame(4)
        ))
    );
    assert_eq!(unbound, Geometry::new(Positions::zeros(3)));
    assert_eq!(format!("{buffer:?}"), snapshot);
}
