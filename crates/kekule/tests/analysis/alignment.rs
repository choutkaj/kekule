//! Superposition and RMSD over structure sets, against geometries of the set or
//! independent references.

use kekule::diagnostics::Countable;
use kekule::diagnostics::IndexOutOfRange;
use kekule::diagnostics::LengthMismatch;
use std::sync::Arc;

use kekule::alignment::{
    self, aligned_rmsd, rmsd, superpose, AlignedRmsdOptions, AlignmentError, AlignmentGeometry,
    AlignmentOptions, AlignmentReference, AtomCorrespondence, Geometries, Pair, PeriodicPolicy,
    SymmetricSelection, Weighting,
};
use kekule::diagnostics::TopologyMismatch;
use kekule::math::{Matrix3, PeriodicCell, Point3, RigidTransform, Vector3};
use kekule::molecule::{Atom, BondOrder, Element, MoleculeEditor};
use kekule::properties::{PropertyKey, PropertyValue, PropertyValueRef};
use kekule::structure::{
    Forces, Geometry, Order, OrderPlace, Positions, Structure, StructureSet, TimeAxis, Velocities,
};
use kekule::topology::{AtomSelection, Topology, TopologyAtomIndex};
use kekule::units::{
    Quantity, ANGSTROM, CANONICAL_FORCE_UNIT, CANONICAL_LENGTH_UNIT, CANONICAL_VELOCITY_UNIT,
    DIMENSIONLESS, NANOMETER, PICOSECOND,
};

fn chain(atoms: usize) -> Arc<Topology> {
    let mut editor = MoleculeEditor::new();
    let mut previous = None;
    for _ in 0..atoms {
        let atom = editor
            .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
            .unwrap();
        if let Some(previous) = previous {
            editor.add_bond(previous, atom, BondOrder::Single).unwrap();
        }
        previous = Some(atom);
    }
    Arc::new(Topology::from_molecule(editor.finish().unwrap()).unwrap())
}

fn selection(topology: &Arc<Topology>, indices: &[usize]) -> AtomSelection {
    AtomSelection::from_atoms(
        Arc::clone(topology),
        indices.iter().map(|index| topology.atom_ids()[*index]),
    )
    .unwrap()
}

fn frame(points: &[Point3]) -> Geometry {
    Geometry::new(Positions::new(Quantity::new(points, NANOMETER)).unwrap())
}

fn quarter_turn() -> RigidTransform {
    RigidTransform::new(
        Matrix3::from_columns(
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(-1.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
        ),
        Quantity::new(Vector3::new(4.0, -2.0, 1.0), NANOMETER),
    )
    .unwrap()
}

fn transformed(points: &[Point3], transform: RigidTransform) -> Vec<Point3> {
    points
        .iter()
        .map(|point| transform.transform_point(*point))
        .collect()
}

fn spread() -> [Point3; 4] {
    [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(0.0, 1.5, 0.0),
        Point3::new(0.5, 0.4, 1.2),
    ]
}

fn collinear() -> [Point3; 4] {
    [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(3.0, 0.0, 0.0),
    ]
}

fn payloads(trajectory: &StructureSet) -> Vec<Geometry> {
    trajectory
        .iter()
        .map(|frame| frame.payload().clone())
        .collect()
}

fn assert_close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "expected {expected}, received {actual}"
    );
}

fn assert_vector_close(actual: Vector3, expected: Vector3, tolerance: f64) {
    assert!(
        (actual - expected).norm() <= tolerance,
        "expected {expected:?}, received {actual:?}"
    );
}

fn periodic_cell(edge: f64) -> PeriodicCell {
    PeriodicCell::orthorhombic(
        Quantity::new(Vector3::new(edge, edge, edge), NANOMETER),
        [true; 3],
    )
    .unwrap()
}

#[test]
fn direct_rmsd_does_not_fit_and_explicit_weights_follow_pair_order() {
    let topology = chain(2);
    let reference = [Point3::origin(), Point3::origin()];
    let moving = [Point3::new(1.0, 0.0, 0.0), Point3::new(3.0, 0.0, 0.0)];
    let trajectory =
        StructureSet::from_geometries(Arc::clone(&topology), [frame(&reference), frame(&moving)])
            .unwrap();
    let all = AtomSelection::all(Arc::clone(&topology));

    let uniform = rmsd(Geometries::new(&trajectory, 0), &all, Default::default()).unwrap();
    assert_eq!(uniform.unit(), CANONICAL_LENGTH_UNIT);
    assert_close(uniform.value()[0], 0.0, 1.0e-14);
    assert_close(uniform.value()[1], 5.0_f64.sqrt(), 1.0e-14);

    let weighted = rmsd(
        Geometries::new(&trajectory, 0),
        &all,
        AlignmentOptions::default().with_weighting(Weighting::Explicit(&[3.0, 1.0])),
    )
    .unwrap();
    assert_close(weighted.value()[1], 3.0_f64.sqrt(), 1.0e-14);
    let scaled = rmsd(
        Geometries::new(&trajectory, 0),
        &all,
        AlignmentOptions::default().with_weighting(Weighting::Explicit(&[30.0, 10.0])),
    )
    .unwrap();
    assert_eq!(scaled, weighted);
}

#[test]
fn split_and_fused_fit_measure_workflows_agree_for_distinct_selections() {
    let topology = chain(4);
    let moving = spread();
    let mut reference = transformed(&moving, quarter_turn());
    reference[3].x += 2.0;
    let trajectory =
        StructureSet::from_geometries(Arc::clone(&topology), [frame(&reference), frame(&moving)])
            .unwrap();
    let fit = selection(&topology, &[0, 1, 2]);
    let measured = selection(&topology, &[3]);

    let fused = aligned_rmsd(
        Geometries::new(&trajectory, 0),
        &fit,
        &measured,
        Default::default(),
    )
    .unwrap();
    assert_close(fused.value()[0], 0.0, 1.0e-12);
    assert_close(fused.value()[1], 2.0, 2.0e-12);
    // The single-view form computes each collection value exactly.
    let first = trajectory.get(0).unwrap();
    for (frame, fused) in trajectory.iter().zip(fused.value()) {
        let single = aligned_rmsd(
            Pair::new(&frame, &first),
            &fit,
            &measured,
            AlignedRmsdOptions::default(),
        )
        .unwrap();
        assert_eq!(single.into_value(), *fused);
    }

    let mut split = trajectory.clone();
    let report = superpose(&mut split, 0, &fit, Default::default()).unwrap();
    assert_eq!(report.reference_index(), Some(0));
    assert_eq!(report.len(), 2);
    assert_close(
        report.alignment(1).unwrap().rmsd().into_value(),
        0.0,
        1.0e-12,
    );
    let split = rmsd(Geometries::new(&split, 0), &measured, Default::default()).unwrap();
    for (split, fused) in split.value().iter().zip(fused.value()) {
        assert_close(*split, *fused, 2.0e-12);
    }
}

#[test]
fn superposition_rotates_complete_geometric_state_and_preserves_metadata() {
    let topology = chain(4);
    let moving = spread();
    let transform = quarter_turn();
    let reference = transformed(&moving, transform);
    let vectors = [
        Vector3::new(10.0, 0.0, 0.0),
        Vector3::new(0.0, 20.0, 0.0),
        Vector3::new(0.0, 0.0, 30.0),
    ];
    let moving_cell = PeriodicCell::new(Quantity::new(vectors, ANGSTROM), [true; 3]).unwrap();
    let reference_cell = PeriodicCell::new(
        Quantity::new(
            vectors.map(|vector| transform.transform_vector(vector)),
            ANGSTROM,
        ),
        [true; 3],
    )
    .unwrap();

    let mut reference_frame = frame(&reference);
    reference_frame.set_cell(Some(reference_cell));
    let mut moving_frame = frame(&moving);
    moving_frame.set_cell(Some(moving_cell));
    moving_frame
        .set_velocities(Some(
            Velocities::new(Quantity::new(
                vec![Vector3::new(1.0, 0.0, 0.0); 4],
                CANONICAL_VELOCITY_UNIT,
            ))
            .unwrap(),
        ))
        .unwrap();
    moving_frame
        .set_forces(Some(
            Forces::new(Quantity::new(
                vec![Vector3::new(0.0, 1.0, 0.0); 4],
                CANONICAL_FORCE_UNIT,
            ))
            .unwrap(),
        ))
        .unwrap();
    let score = PropertyKey::new("score").unwrap();
    let label = PropertyKey::new("label").unwrap();
    let mut properties = moving_frame.properties_mut();
    properties
        .atoms_mut()
        .set_value(
            score.clone(),
            TopologyAtomIndex::new(0),
            Some(PropertyValue::Real {
                value: 0.7,
                unit: DIMENSIONLESS,
            }),
        )
        .unwrap();
    properties
        .owner_mut()
        .insert(label.clone(), PropertyValue::String("moving".into()))
        .unwrap();
    let mut trajectory =
        StructureSet::from_geometries(Arc::clone(&topology), [reference_frame, moving_frame])
            .unwrap();
    let axis = TimeAxis::new(
        Some(Quantity::new(vec![0.0, 2.5], PICOSECOND)),
        Some(vec![0, 25]),
    )
    .unwrap();
    trajectory.set_order(Some(Order::Time(axis))).unwrap();
    let expected_properties = trajectory.get(1).unwrap().properties().clone();

    let report = superpose(
        &mut trajectory,
        0,
        &AtomSelection::all(Arc::clone(&topology)),
        Default::default(),
    )
    .unwrap();
    assert_eq!(report.alignments().len(), 2);
    let aligned = trajectory.get(1).unwrap();
    for (actual, expected) in aligned
        .positions()
        .values()
        .value()
        .iter()
        .zip(reference.iter())
    {
        assert!((*actual - *expected).norm() <= 3.0e-12);
    }
    let cell = aligned.cell().copied().unwrap();
    assert_eq!(cell.periodic_axes(), reference_cell.periodic_axes());
    for (actual, expected) in cell
        .vectors()
        .into_value()
        .into_iter()
        .zip(reference_cell.vectors().into_value())
    {
        assert_vector_close(actual, expected, 1.0e-12);
    }
    for velocity in aligned.velocities().unwrap().values().value().iter() {
        assert_vector_close(*velocity, Vector3::new(0.0, 1.0, 0.0), 2.0e-12);
    }
    for force in aligned.forces().unwrap().values().value().iter() {
        assert_vector_close(*force, Vector3::new(-1.0, 0.0, 0.0), 2.0e-12);
    }
    assert_eq!(
        aligned.place(),
        Some(OrderPlace::Time {
            time: Some(Quantity::new(2.5, PICOSECOND)),
            step: Some(25),
        })
    );
    assert_eq!(aligned.properties(), &expected_properties);
    assert_eq!(
        aligned.row().unwrap().get(&label),
        Some(PropertyValueRef::String("moving"))
    );
}

#[test]
fn superposition_failure_leaves_the_complete_collection_unchanged() {
    let topology = chain(4);
    let reference = spread();
    let moving = transformed(&reference, quarter_turn());
    let mut trajectory = StructureSet::from_geometries(
        Arc::clone(&topology),
        [frame(&reference), frame(&moving), frame(&collinear())],
    )
    .unwrap();
    let before = payloads(&trajectory);
    let all = AtomSelection::all(Arc::clone(&topology));

    assert_eq!(
        superpose(&mut trajectory, 3, &all, Default::default()),
        Err(AlignmentError::ReferenceOutOfRange(IndexOutOfRange::new(
            Countable::Structure,
            3,
            3
        )))
    );
    // The last item fails after earlier items fitted; nothing is published.
    assert_eq!(
        superpose(&mut trajectory, 0, &all, Default::default()),
        Err(AlignmentError::Item {
            index: 2,
            source: Box::new(AlignmentError::DegenerateGeometry {
                geometry: AlignmentGeometry::Moving,
            }),
        })
    );
    assert_eq!(
        superpose(
            &mut trajectory,
            0,
            &selection(&topology, &[0, 1]),
            Default::default()
        ),
        Err(AlignmentError::InsufficientSelectedAtoms {
            selected: 2,
            minimum: 3,
        })
    );
    assert_eq!(payloads(&trajectory), before);
}

#[test]
fn rmsd_reports_reference_selection_weight_and_periodic_failures() {
    let topology = chain(4);
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
    ];
    let mut periodic = frame(&points);
    periodic.set_cell(Some(periodic_cell(1.0)));
    let trajectory = StructureSet::from_geometries(Arc::clone(&topology), [periodic]).unwrap();
    let all = AtomSelection::all(Arc::clone(&topology));

    assert_eq!(
        rmsd(Geometries::new(&trajectory, 1), &all, Default::default()),
        Err(AlignmentError::ReferenceOutOfRange(IndexOutOfRange::new(
            Countable::Structure,
            1,
            1
        )))
    );
    // Collection-wide failures are reported once, not per item.
    assert_eq!(
        rmsd(
            Geometries::new(&trajectory, 0),
            &selection(&topology, &[]),
            Default::default()
        ),
        Err(AlignmentError::EmptySelection)
    );
    assert_eq!(
        rmsd(
            Geometries::new(&trajectory, 0),
            &AtomSelection::all(Arc::clone(&chain(4))),
            Default::default()
        ),
        Err(AlignmentError::TopologyMismatch(
            TopologyMismatch::Selection
        ))
    );
    let with_weights = |weights: &[f64]| {
        rmsd(
            Geometries::new(&trajectory, 0),
            &all,
            AlignmentOptions::default().with_weighting(Weighting::Explicit(weights)),
        )
    };
    assert_eq!(
        with_weights(&[1.0]),
        Err(AlignmentError::WeightCountMismatch(LengthMismatch::new(
            Countable::Weight,
            4,
            1
        )))
    );
    assert_eq!(
        with_weights(&[1.0, 1.0, f64::NAN, 1.0]),
        Err(AlignmentError::NonFiniteWeight { selection_index: 2 })
    );
    assert_eq!(
        with_weights(&[1.0, 1.0, 0.0, 1.0]),
        Err(AlignmentError::NonPositiveWeight { selection_index: 2 })
    );
    assert_eq!(
        rmsd(
            Geometries::new(&trajectory, 0),
            &all,
            AlignmentOptions::default().with_periodic_policy(PeriodicPolicy::RejectPeriodic)
        ),
        Err(AlignmentError::Item {
            index: 0,
            source: Box::new(AlignmentError::PeriodicCoordinates {
                moving: true,
                reference: true,
            }),
        })
    );
    assert_eq!(
        rmsd(Geometries::new(&trajectory, 0), &all, Default::default())
            .unwrap()
            .value(),
        &[0.0]
    );
}

#[test]
fn aligned_rmsd_reports_the_failing_item_without_mutating_input() {
    let topology = chain(4);
    let trajectory = StructureSet::from_geometries(
        Arc::clone(&topology),
        [frame(&spread()), frame(&collinear())],
    )
    .unwrap();
    let before = payloads(&trajectory);
    let all = AtomSelection::all(Arc::clone(&topology));
    assert_eq!(
        aligned_rmsd(
            Geometries::new(&trajectory, 0),
            &all,
            &all,
            Default::default()
        ),
        Err(AlignmentError::Item {
            index: 1,
            source: Box::new(AlignmentError::DegenerateGeometry {
                geometry: AlignmentGeometry::Moving,
            }),
        })
    );
    assert_eq!(payloads(&trajectory), before);
}

#[test]
fn split_and_fused_workflows_keep_collection_and_item_properties() {
    let topology = chain(3);
    let reference = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    let moving = reference.map(|point| Point3::new(point.x + 4.0, point.y - 2.0, point.z + 1.0));
    let key = PropertyKey::new("simulation").unwrap();
    let mut annotated = frame(&moving);
    annotated
        .properties_mut()
        .owner_mut()
        .insert(key.clone(), PropertyValue::Int(7))
        .unwrap();
    let mut trajectory =
        StructureSet::from_geometries(Arc::clone(&topology), [frame(&reference), annotated])
            .unwrap();
    trajectory
        .properties_mut()
        .insert(key, PropertyValue::String("run_1".into()))
        .unwrap();
    let owner_properties = trajectory.properties().clone();
    let item_properties = trajectory.get(1).unwrap().properties().clone();
    let all = AtomSelection::all(Arc::clone(&topology));
    let reject = AlignmentOptions::default().with_periodic_policy(PeriodicPolicy::RejectPeriodic);

    assert!(
        rmsd(Geometries::new(&trajectory, 0), &all, reject)
            .unwrap()
            .value()[1]
            > 0.4
    );
    let fused = aligned_rmsd(
        Geometries::new(&trajectory, 0),
        &all,
        &all,
        AlignedRmsdOptions::default().with_fit(reject),
    )
    .unwrap();
    assert!(fused.value()[1] < 1.0e-12);

    superpose(&mut trajectory, 0, &all, Default::default()).unwrap();
    assert!(Arc::ptr_eq(&topology, &trajectory.shared_topology()));
    assert_eq!(trajectory.properties(), &owner_properties);
    assert_eq!(trajectory.get(1).unwrap().properties(), &item_properties);
    assert!(
        rmsd(Geometries::new(&trajectory, 0), &all, Default::default())
            .unwrap()
            .value()[1]
            < 1.0e-12
    );
}

#[test]
fn superposition_uses_stored_periodic_coordinates_and_explicit_weights() {
    let topology = chain(3);
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.1, 0.0, 0.0),
        Point3::new(0.0, 0.1, 0.0),
    ];
    let mut reference = frame(&points);
    let mut moving = frame(&points.map(|p| Point3::new(p.x + 0.3, p.y - 0.2, p.z + 0.1)));
    reference.set_cell(Some(periodic_cell(1.0)));
    moving.set_cell(Some(periodic_cell(1.0)));
    let original =
        StructureSet::from_geometries(Arc::clone(&topology), [reference, moving]).unwrap();
    let all = AtomSelection::all(Arc::clone(&topology));
    assert!(
        rmsd(Geometries::new(&original, 0), &all, Default::default())
            .unwrap()
            .value()[1]
            > 0.3
    );

    let mut weighted = original.clone();
    superpose(
        &mut weighted,
        0,
        &all,
        AlignmentOptions::default().with_weighting(Weighting::Explicit(&[1.0, 2.0, 3.0])),
    )
    .unwrap();
    assert!(
        rmsd(Geometries::new(&weighted, 0), &all, Default::default())
            .unwrap()
            .value()[1]
            < 1.0e-12
    );

    let mut rejected = original.clone();
    assert!(superpose(
        &mut rejected,
        0,
        &all,
        AlignmentOptions::default().with_periodic_policy(PeriodicPolicy::RejectPeriodic)
    )
    .is_err());
    assert_eq!(payloads(&rejected), payloads(&original));
    superpose(&mut rejected, 0, &all, Default::default()).unwrap();
    for (actual, expected) in rejected.iter().zip(weighted.iter()) {
        for (a, b) in actual
            .positions()
            .values()
            .value()
            .iter()
            .zip(expected.positions().values().value().iter())
        {
            assert!((*a - *b).norm() < 1.0e-12);
        }
        // Uniform and weighted exact fits agree up to roundoff.
        let (actual, expected) = (actual.cell().unwrap(), expected.cell().unwrap());
        assert_eq!(actual.periodic_axes(), expected.periodic_axes());
        for (a, b) in actual
            .vectors()
            .into_value()
            .into_iter()
            .zip(expected.vectors().into_value())
        {
            assert_vector_close(a, b, 1.0e-12);
        }
    }
}

#[test]
fn sets_share_the_collection_contract() {
    let topology = chain(4);
    let reference = spread();
    let member = Geometry::new(
        Positions::new(Quantity::new(
            transformed(&reference, quarter_turn()),
            NANOMETER,
        ))
        .unwrap(),
    );
    let mut ensemble = StructureSet::from_geometries(Arc::clone(&topology), [member]).unwrap();
    let structure = Structure::new(
        Arc::clone(&topology),
        Positions::new(Quantity::new(reference, NANOMETER)).unwrap(),
    )
    .unwrap();
    let all = AtomSelection::all(Arc::clone(&topology));
    assert!(
        rmsd(
            Geometries::new(&ensemble, &structure),
            &all,
            Default::default()
        )
        .unwrap()
        .value()[0]
            > 1.0
    );
    let report = superpose(&mut ensemble, &structure, &all, Default::default()).unwrap();
    assert_eq!(report.reference_index(), None);
    assert!(
        rmsd(
            Geometries::new(&ensemble, &structure),
            &all,
            Default::default()
        )
        .unwrap()
        .value()[0]
            < 1.0e-12
    );

    // The free kernel and collection items share one view contract.
    let item = ensemble.get(0).unwrap();
    let fit = alignment::fit(
        item.as_structure_view(),
        structure.as_structure_view(),
        &all,
        Default::default(),
    )
    .unwrap();
    assert!(fit.rmsd().into_value() < 1.0e-12);
    let reference: AlignmentReference<'_> = (&structure).into();
    assert!(matches!(reference, AlignmentReference::View(_)));
    assert!(matches!(
        AlignmentReference::from(0),
        AlignmentReference::Index(0)
    ));
}

#[test]
fn a_degenerate_geometry_fails_the_superposition_and_changes_no_geometry() {
    let topology = chain(4);
    let reference = spread();
    let mut set = StructureSet::from_geometries(
        Arc::clone(&topology),
        [
            frame(&reference),
            frame(&transformed(&reference, quarter_turn())),
            frame(&transformed(&collinear(), quarter_turn())),
        ],
    )
    .unwrap();
    let all = AtomSelection::all(Arc::clone(&topology));
    let before = payloads(&set);
    assert!(superpose(&mut set, 0, &all, Default::default()).is_err());
    assert_eq!(payloads(&set), before);
    set.remove(2).unwrap();
    assert!(superpose(&mut set, 0, &all, Default::default()).is_ok());
}

fn moved(point: Point3) -> Point3 {
    Point3::new(-point.y + 2.0, point.x - 3.0, point.z + 1.0)
}

fn chain_structure(points: &[Point3]) -> Structure {
    Structure::new(
        chain(points.len()),
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
    )
    .unwrap()
}

/// A moving trajectory, an independent reference whose atoms are permuted and
/// rigidly moved, a fit correspondence, and a measured correspondence.
fn correspondence_fixture() -> (
    StructureSet,
    Structure,
    AtomCorrespondence,
    AtomCorrespondence,
) {
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(0.0, 3.0, 0.0),
        Point3::new(0.0, 0.0, 4.0),
        Point3::new(2.0, 2.0, 2.0),
    ];
    let reference = chain_structure(&[
        moved(points[2]),
        moved(points[0]),
        moved(points[3]),
        moved(points[1]),
        moved(points[4]),
        Point3::new(99.0, 99.0, 99.0),
    ]);
    let topology = chain(points.len());
    let reference_ids = reference.topology().atom_ids();
    let fit = AtomCorrespondence::from_pairs(
        Arc::clone(&topology),
        reference.shared_topology(),
        [(3, 2), (0, 1), (2, 0), (1, 3)].map(|(a, b)| (topology.atom_ids()[a], reference_ids[b])),
    )
    .unwrap();
    let measurement = AtomCorrespondence::from_pairs(
        Arc::clone(&topology),
        reference.shared_topology(),
        [(topology.atom_ids()[4], reference_ids[4])],
    )
    .unwrap();
    let frames = (0..2).map(|index| {
        let mut points = points;
        points[4].x += index as f64;
        let mut frame = frame(&points);
        frame
            .set_velocities(Some(
                Velocities::new(Quantity::new(
                    vec![Vector3::new(1.0, 0.0, 0.0); 5],
                    CANONICAL_VELOCITY_UNIT,
                ))
                .unwrap(),
            ))
            .unwrap();
        frame
            .set_forces(Some(
                Forces::new(Quantity::new(
                    vec![Vector3::new(0.0, 1.0, 0.0); 5],
                    CANONICAL_FORCE_UNIT,
                ))
                .unwrap(),
            ))
            .unwrap();
        frame.set_cell(Some(periodic_cell(20.0)));
        let mut properties = frame.properties_mut();
        properties
            .owner_mut()
            .insert(
                PropertyKey::new("label").unwrap(),
                PropertyValue::String(format!("frame {index}")),
            )
            .unwrap();
        properties
            .atoms_mut()
            .set_value(
                PropertyKey::new("tag").unwrap(),
                TopologyAtomIndex::new(4),
                Some(PropertyValue::String("moving site".into())),
            )
            .unwrap();
        frame
    });
    let mut trajectory = StructureSet::from_geometries(topology, frames).unwrap();
    let axis = TimeAxis::new(
        Some(Quantity::new(vec![2.0, 3.0], PICOSECOND)),
        Some(vec![20, 21]),
    )
    .unwrap();
    trajectory.set_order(Some(Order::Time(axis))).unwrap();
    trajectory
        .properties_mut()
        .insert(
            PropertyKey::new("source").unwrap(),
            PropertyValue::String("moving system".into()),
        )
        .unwrap();
    (trajectory, reference, fit, measurement)
}

#[test]
fn correspondence_superposition_keeps_identity_and_transforms_every_vector_field() {
    let (trajectory, reference, fit, _) = correspondence_fixture();
    let reference_before = reference.clone();
    let weights = [8.0, 1.0, 4.0, 2.0];
    let mut aligned = trajectory.clone();
    let report = superpose(
        &mut aligned,
        &reference,
        &fit,
        AlignmentOptions::default().with_weighting(Weighting::Explicit(&weights)),
    )
    .unwrap();
    assert_eq!(report.reference_index(), None);
    assert!(Arc::ptr_eq(
        &trajectory.shared_topology(),
        &aligned.shared_topology()
    ));
    assert_eq!(aligned.properties(), trajectory.properties());
    for (actual, source) in aligned.iter().zip(trajectory.iter()) {
        assert_eq!(actual.properties(), source.properties());
        assert_eq!(actual.place(), source.place());
        for (p, q) in actual
            .positions()
            .values()
            .value()
            .iter()
            .zip(source.positions().values().value().iter())
        {
            assert!((*p - moved(*q)).norm() < 1.0e-12);
        }
        for v in actual.velocities().unwrap().values().value().iter() {
            assert_vector_close(*v, Vector3::new(0.0, 1.0, 0.0), 1.0e-12);
        }
        for f in actual.forces().unwrap().values().value().iter() {
            assert_vector_close(*f, Vector3::new(-1.0, 0.0, 0.0), 1.0e-12);
        }
        let cell = actual.cell().unwrap();
        assert_vector_close(
            cell.vectors().value()[0],
            Vector3::new(0.0, 20.0, 0.0),
            1.0e-12,
        );
        assert_eq!(cell.periodic_axes(), [true; 3]);
    }
    assert_eq!(reference, reference_before);
}

#[test]
fn correspondence_fit_and_measurement_are_independent_and_weighted_in_pair_order() {
    let (trajectory, reference, fit, measurement) = correspondence_fixture();
    let fused = aligned_rmsd(
        Geometries::new(&trajectory, &reference),
        &fit,
        &measurement,
        Default::default(),
    )
    .unwrap();
    assert!(fused.value()[0].abs() < 1.0e-12);
    assert!((fused.value()[1] - 1.0).abs() < 1.0e-12);
    let mut loaded = trajectory.clone();
    superpose(&mut loaded, &reference, &fit, Default::default()).unwrap();
    let split = rmsd(
        Geometries::new(&loaded, &reference),
        &measurement,
        Default::default(),
    )
    .unwrap();
    for (a, b) in fused.value().iter().zip(split.value()) {
        assert!((a - b).abs() < 1.0e-12);
    }

    let top = trajectory.shared_topology();
    let reference_ids = reference.topology().atom_ids();
    let measured = AtomCorrespondence::from_pairs(
        Arc::clone(&top),
        reference.shared_topology(),
        [
            (top.atom_ids()[4], reference_ids[4]),
            (top.atom_ids()[0], reference_ids[1]),
        ],
    )
    .unwrap();
    let weighted = aligned_rmsd(
        Geometries::new(&trajectory, &reference),
        &fit,
        &measured,
        AlignedRmsdOptions::default().with_measurement_weighting(Weighting::Explicit(&[3.0, 1.0])),
    )
    .unwrap();
    assert!((weighted.value()[1] - 0.75_f64.sqrt()).abs() < 1.0e-12);
    let single = aligned_rmsd(
        Pair::new(&trajectory.get(1).unwrap(), &reference),
        &fit,
        &measured,
        AlignedRmsdOptions::default().with_measurement_weighting(Weighting::Explicit(&[3.0, 1.0])),
    )
    .unwrap();
    assert_eq!(single.into_value(), weighted.value()[1]);
    let direct = rmsd(
        Geometries::new(&trajectory, &reference),
        &measured,
        Default::default(),
    )
    .unwrap();
    for (frame, actual) in trajectory.iter().zip(direct.value()) {
        let expected = measured
            .index_pairs()
            .iter()
            .map(|&(a, b)| {
                (frame.positions().values().value()[a.index()]
                    - reference.positions().values().value()[b.index()])
                .norm_squared()
            })
            .sum::<f64>()
            / 2.0;
        assert!((actual - expected.sqrt()).abs() < 1.0e-12);
    }
    assert!(direct.value()[0] > 1.0);
}

#[test]
fn correspondence_failures_preserve_whole_collections() {
    let (mut trajectory, reference, fit, measurement) = correspondence_fixture();
    let atoms = trajectory.topology().atom_count();
    let place = OrderPlace::Time {
        time: Some(Quantity::new(4.0, PICOSECOND)),
        step: Some(22),
    };
    trajectory
        .push(Geometry::new(Positions::zeros(atoms)), Some(place))
        .unwrap();
    let before = payloads(&trajectory);
    assert!(matches!(
        superpose(&mut trajectory, &reference, &fit, Default::default()),
        Err(AlignmentError::Item { index: 2, source })
            if matches!(*source, AlignmentError::DegenerateGeometry { .. })
    ));
    assert_eq!(payloads(&trajectory), before);
    assert!(matches!(
        aligned_rmsd(
            Geometries::new(&trajectory, &reference),
            &fit,
            &measurement,
            Default::default()
        ),
        Err(AlignmentError::Item { index: 2, .. })
    ));
    let wrong = chain_structure(reference.positions().values().value());
    assert_eq!(
        rmsd(
            Geometries::new(&trajectory, &wrong),
            &measurement,
            Default::default()
        ),
        Err(AlignmentError::TopologyMismatch(
            TopologyMismatch::Reference
        ))
    );
    let mut empty = StructureSet::new(wrong.shared_topology());
    assert_eq!(
        superpose(&mut empty, &reference, &fit, Default::default()),
        Err(AlignmentError::TopologyMismatch(TopologyMismatch::Moving))
    );
}

#[test]
fn correspondence_measurement_validates_weights_empty_pairs_and_periodic_policy() {
    let (trajectory, reference, fit, measurement) = correspondence_fixture();
    let empty = AtomCorrespondence::from_pairs(
        trajectory.shared_topology(),
        reference.shared_topology(),
        [],
    )
    .unwrap();
    assert_eq!(
        rmsd(
            Geometries::new(&trajectory, &reference),
            &empty,
            Default::default()
        ),
        Err(AlignmentError::EmptySelection)
    );
    assert!(matches!(
        rmsd(
            Geometries::new(&trajectory, &reference),
            &measurement,
            AlignmentOptions::default().with_weighting(Weighting::Explicit(&[]))
        ),
        Err(AlignmentError::WeightCountMismatch { .. })
    ));
    let reject = AlignmentOptions::default().with_periodic_policy(PeriodicPolicy::RejectPeriodic);
    assert!(matches!(
        rmsd(Geometries::new(&trajectory, &reference), &measurement, reject),
        Err(AlignmentError::Item { index: 0, source })
            if matches!(*source, AlignmentError::PeriodicCoordinates { moving: true, reference: false })
    ));
    assert!(matches!(
        aligned_rmsd(
            Geometries::new(&trajectory, &reference),
            &fit,
            &measurement,
            AlignedRmsdOptions::default().with_fit(reject),
        ),
        Err(AlignmentError::Item { index: 0, source })
            if matches!(*source, AlignmentError::PeriodicCoordinates { .. })
    ));
}

/// Acetate (C0, C1, O2, O3) with its oxygens mirrored across the xz plane
/// but lifted out of it, so no proper rotation exchanges them.
fn acetate_points(swapped: bool) -> [Point3; 4] {
    let (o2, o3) = if swapped {
        (-0.125, 0.125)
    } else {
        (0.125, -0.125)
    };
    [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.125, 0.0, 0.0),
        Point3::new(0.25, o2, 0.0625),
        Point3::new(0.25, o3, 0.0625),
    ]
}

fn acetate_structure(topology: &Arc<Topology>, points: &[Point3]) -> Structure {
    Structure::new(
        Arc::clone(topology),
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
    )
    .unwrap()
}

fn nanometers(positions: &Positions) -> Vec<Point3> {
    (0..positions.len())
        .map(|index| positions.get(index).unwrap().into_value())
        .collect()
}

#[test]
fn symmetric_rmsd_pairs_equivalent_atoms_with_their_closest_counterparts() {
    let topology = kekule::smiles::to_topology("CC(=O)[O-]").unwrap();
    let reference = acetate_structure(&topology, &acetate_points(false));
    let swapped = acetate_structure(&topology, &acetate_points(true));
    let all = AtomSelection::all(Arc::clone(&topology));
    let symmetric = SymmetricSelection::new(&all).unwrap();
    assert_eq!(symmetric.permutation_count(), 2);

    // Each oxygen is 0.25 nm from its label, so the plain RMSD over four
    // atoms is sqrt(2 * 0.25^2 / 4); exchanging the oxygens removes it.
    let plain = rmsd(Pair::new(&swapped, &reference), &all, Default::default()).unwrap();
    assert_eq!(plain, Quantity::new(0.03125_f64.sqrt(), NANOMETER));
    let corrected = rmsd(
        Pair::new(&swapped, &reference),
        &symmetric,
        Default::default(),
    )
    .unwrap();
    assert_eq!(corrected, Quantity::new(0.0, NANOMETER));

    let fit = alignment::fit(
        swapped.as_structure_view(),
        reference.as_structure_view(),
        &symmetric,
        Default::default(),
    )
    .unwrap();
    assert_close(fit.rmsd().into_value(), 0.0, 1.0e-12);
    assert_eq!(fit.selected_atom_count(), 4);

    let foreign = SymmetricSelection::new(&AtomSelection::all(
        kekule::smiles::to_topology("CC(=O)[O-]").unwrap(),
    ))
    .unwrap();
    assert_eq!(
        rmsd(
            Pair::new(&swapped, &reference),
            &foreign,
            Default::default()
        ),
        Err(AlignmentError::TopologyMismatch(
            TopologyMismatch::Selection
        ))
    );
}

#[test]
fn collections_fit_and_measure_under_the_best_symmetry_permutation() {
    let topology = kekule::smiles::to_topology("CC(=O)[O-]").unwrap();
    let reference = acetate_points(false);
    let moved_swapped = transformed(&acetate_points(true), quarter_turn());
    let members = [reference.to_vec(), moved_swapped.clone()]
        .map(|points| Geometry::new(Positions::new(Quantity::new(points, NANOMETER)).unwrap()));
    let mut ensemble = StructureSet::from_geometries(Arc::clone(&topology), members).unwrap();
    let all = AtomSelection::all(Arc::clone(&topology));
    let symmetric = SymmetricSelection::new(&all).unwrap();
    let oxygens = selection(&topology, &[2, 3]);
    let symmetric_oxygens = SymmetricSelection::new(&oxygens).unwrap();

    // The best fit exchanges the oxygens; a measurement that may not
    // exchange them then sees each 0.25 nm from its label.
    let plain_oxygens = aligned_rmsd(
        Geometries::new(&ensemble, 0),
        &symmetric,
        &oxygens,
        Default::default(),
    )
    .unwrap();
    assert_close(plain_oxygens.value()[0], 0.0, 1.0e-12);
    assert_close(plain_oxygens.value()[1], 0.25, 1.0e-12);
    let corrected = aligned_rmsd(
        Geometries::new(&ensemble, 0),
        &symmetric,
        &symmetric_oxygens,
        Default::default(),
    )
    .unwrap();
    assert_close(corrected.value()[0], 0.0, 1.0e-12);
    assert_close(corrected.value()[1], 0.0, 1.0e-12);

    superpose(&mut ensemble, 0, &symmetric, Default::default()).unwrap();
    let superposed = nanometers(ensemble.get(1).unwrap().positions());
    for (actual, expected) in superposed.iter().zip(acetate_points(true)) {
        assert_vector_close(*actual - expected, Vector3::new(0.0, 0.0, 0.0), 1.0e-12);
    }
    let direct = rmsd(
        Geometries::new(&ensemble, 0),
        &symmetric,
        Default::default(),
    )
    .unwrap();
    assert_eq!(direct.value()[0], 0.0);
    assert_close(direct.value()[1], 0.0, 1.0e-12);

    // Sets of frames share the kernels and report each fit.
    let mut trajectory = StructureSet::from_geometries(
        Arc::clone(&topology),
        [frame(&reference), frame(&moved_swapped)],
    )
    .unwrap();
    let report = superpose(&mut trajectory, 0, &symmetric, Default::default()).unwrap();
    assert_close(
        report.alignment(1).unwrap().rmsd().into_value(),
        0.0,
        1.0e-12,
    );

    // An empty collection still validates the selection binding.
    let foreign = kekule::smiles::to_topology("CC(=O)[O-]").unwrap();
    let foreign = SymmetricSelection::new(&AtomSelection::all(Arc::clone(&foreign))).unwrap();
    let structure = acetate_structure(&topology, &reference);
    assert_eq!(
        rmsd(
            Geometries::new(&StructureSet::new(Arc::clone(&topology)), &structure),
            &foreign,
            Default::default()
        ),
        Err(AlignmentError::TopologyMismatch(
            TopologyMismatch::Selection
        ))
    );
}
