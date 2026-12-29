use super::*;
use crate::{
    math::Matrix3,
    smiles,
    structure::Positions,
    units::{ANGSTROM, NANOMETER},
};

fn fixture(smiles: &str, points: &[Point3]) -> Structure {
    Structure::new(
        smiles::to_topology(smiles).unwrap(),
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
    )
    .unwrap()
}

fn chain() -> Structure {
    fixture(
        "CCCC",
        &[
            Point3::new(0.0, 1.0, 0.0),
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 1.0),
        ],
    )
}

fn ids(structure: &Structure) -> [InstanceAtomId; 4] {
    structure.topology().atom_ids().try_into().unwrap()
}
fn point(structure: &Structure, atom: InstanceAtomId) -> Point3 {
    structure.position(atom).unwrap().into_value()
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-10, "{a} != {b}");
}
fn close_point(a: Point3, b: Point3) {
    close((a - b).norm(), 0.0);
}

#[test]
fn dihedral_scan_uses_current_coordinates_and_matches_measurement_sign() {
    let mut structure = chain();
    let baseline = structure.clone();
    let [a, b, c, d] = ids(&structure);
    let edit = DihedralEdit::new(structure.shared_topology(), [a, b, c, d]).unwrap();
    assert_eq!(edit.atoms(), [a, b, c, d]);
    close(
        edit.measure(structure.as_structure_view())
            .unwrap()
            .as_degrees(),
        45.0,
    );
    for target in [
        -180.0, -179.0, -90.0, 0.0, 120.0, 179.0, 180.0, 540.0, -720.0,
    ] {
        edit.apply(&mut structure, Angle::from_degrees(target))
            .unwrap();
        let actual = measure::dihedral(
            structure.as_structure_view(),
            a,
            b,
            c,
            d,
            measure::ConnectivityCheck::Unrestricted,
        )
        .unwrap()
        .as_radians();
        close(signed_angle(actual - target.to_radians()), 0.0);
        for atom in [a, b, c] {
            assert_eq!(point(&structure, atom), point(&baseline, atom));
        }
        close(
            (point(&structure, d) - point(&structure, c)).norm(),
            2.0_f64.sqrt(),
        );
        let once = structure.clone();
        edit.apply(&mut structure, Angle::from_degrees(target))
            .unwrap();
        close_point(point(&structure, d), point(&once, d));
    }
    // A changed reference plane must be read at application time.
    structure
        .set_position(a, Quantity::new(Point3::new(0.0, 0.0, 1.0), NANOMETER))
        .unwrap();
    edit.apply(&mut structure, Angle::from_radians(0.0))
        .unwrap();
    close_point(point(&structure, d), Point3::new(1.0, 0.0, 2.0_f64.sqrt()));
    let mut independent = baseline.clone();
    independent
        .set_dihedral(a, b, c, d, Angle::from_degrees(90.0))
        .unwrap();
    close_point(
        point(&independent, d),
        Point3::new(1.0, 0.0, 2.0_f64.sqrt()),
    );
    // Reversing all references retains the measurement sign, and moves A's side.
    let mut reversed = baseline.clone();
    reversed
        .set_dihedral(d, c, b, a, Angle::from_degrees(-90.0))
        .unwrap();
    close(
        measure::dihedral(
            reversed.as_structure_view(),
            a,
            b,
            c,
            d,
            measure::ConnectivityCheck::Unrestricted,
        )
        .unwrap()
        .as_degrees(),
        -90.0,
    );
    assert_eq!(point(&reversed, d), point(&baseline, d));
}

#[test]
fn half_turn_ties_and_large_finite_targets_wrap_without_overflow() {
    assert_eq!(signed_angle(-PI), PI);
    assert_eq!(signed_angle(PI), PI);
    let mut structure = chain();
    let [a, b, c, d] = ids(&structure);
    let edit = DihedralEdit::new(structure.shared_topology(), [a, b, c, d]).unwrap();
    for target in [PI, -PI, f64::MAX, -f64::MAX] {
        edit.apply(&mut structure, Angle::from_radians(target))
            .unwrap();
        close(
            signed_angle(
                edit.measure(structure.as_structure_view())
                    .unwrap()
                    .as_radians()
                    - signed_angle(target),
            ),
            0.0,
        );
    }
}

#[test]
fn preparation_validates_references_connectivity_and_selections() {
    let structure = chain();
    let [a, b, c, d] = ids(&structure);
    let topology = structure.shared_topology();
    assert_eq!(
        DistanceEdit::new(topology.clone(), [a, a]).unwrap_err(),
        CoordinateError::RepeatedAtom(a)
    );
    assert_eq!(
        AngleEdit::new(topology.clone(), [a, c, d]).unwrap_err(),
        CoordinateError::MissingBond { a, b: c }
    );
    assert_eq!(
        DihedralEdit::new(topology.clone(), [a, b, d, c]).unwrap_err(),
        CoordinateError::MissingBond { a: b, b: d }
    );
    let larger = fixture("CCCCC", &[Point3::origin(); 5]);
    let invalid = larger.topology().atom_ids()[4];
    assert_eq!(
        DistanceEdit::new(topology.clone(), [a, invalid]).unwrap_err(),
        CoordinateError::InvalidAtomId(invalid)
    );
    for selected in [vec![], vec![a, d], vec![b, c]] {
        let moving = AtomSelection::from_atoms(topology.clone(), selected).unwrap();
        assert_eq!(
            DihedralEdit::with_moving_atoms(topology.clone(), [a, b, c, d], &moving).unwrap_err(),
            CoordinateError::InvalidMovingSelection
        );
    }
    let different = chain();
    let foreign = AtomSelection::all(different.shared_topology());
    assert_eq!(
        DistanceEdit::with_moving_atoms(topology.clone(), [a, b], &foreign).unwrap_err(),
        CoordinateError::TopologyMismatch(TopologyMismatch::Selection)
    );
    // Consecutive bonds need not be single or chemically rotatable.
    let unsaturated = fixture("C=CC#N", structure.positions().values().value());
    assert!(DihedralEdit::new(unsaturated.shared_topology(), ids(&unsaturated)).is_ok());
}

#[test]
fn numerical_failures_in_late_atoms_do_not_publish_earlier_atoms() {
    let mut structure = chain();
    let [a, b, c, d] = ids(&structure);
    structure
        .set_position(d, Quantity::new(Point3::new(f64::MAX, 0.0, 0.0), NANOMETER))
        .unwrap();
    let baseline = structure.clone();
    assert_eq!(
        structure.set_distance(b, c, Length::from_nm(f64::MAX)),
        Err(CoordinateError::NumericalFailure)
    );
    assert_eq!(structure, baseline);
    let all = AtomSelection::all(structure.shared_topology());
    assert_eq!(
        structure.translate(
            &all,
            Quantity::new(Vector3::new(f64::MAX, 0.0, 0.0), NANOMETER)
        ),
        Err(CoordinateError::NumericalFailure)
    );
    assert_eq!(structure, baseline);
    let transform =
        RigidTransform::from_canonical(Matrix3::identity(), Vector3::new(f64::MAX, 0.0, 0.0))
            .unwrap();
    assert_eq!(
        structure.transform_atoms(&all, &transform),
        Err(CoordinateError::NumericalFailure)
    );
    assert_eq!(structure, baseline);
    structure
        .set_position(
            a,
            Quantity::new(Point3::new(-f64::MAX, 0.0, 0.0), NANOMETER),
        )
        .unwrap();
    let baseline = structure.clone();
    assert_eq!(
        structure.rotate(
            &all,
            Quantity::new(Point3::new(f64::MAX, 0.0, 0.0), NANOMETER),
            Vector3::new(0.0, 0.0, 1.0),
            Angle::from_degrees(90.0)
        ),
        Err(CoordinateError::NumericalFailure)
    );
    assert_eq!(structure, baseline);
}

#[test]
fn rigid_operations_use_units_right_handed_rotation_and_exact_selection() {
    let mut structure = chain();
    let [a, b, c, d] = ids(&structure);
    let baseline = structure.clone();
    let selected = AtomSelection::from_atoms(structure.shared_topology(), [c, d]).unwrap();
    structure
        .translate(
            &selected,
            Quantity::new(Vector3::new(10.0, 20.0, 30.0), ANGSTROM),
        )
        .unwrap();
    close_point(point(&structure, c), Point3::new(2.0, 2.0, 3.0));
    structure
        .rotate(
            &selected,
            Quantity::new(Point3::new(10.0, 20.0, 30.0), ANGSTROM),
            Vector3::new(0.0, 0.0, 8.0),
            Angle::from_degrees(90.0),
        )
        .unwrap();
    close_point(point(&structure, c), Point3::new(1.0, 3.0, 3.0));
    close_point(point(&structure, d), Point3::new(0.0, 3.0, 4.0));
    for atom in [a, b] {
        assert_eq!(point(&structure, atom), point(&baseline, atom));
    }
    let transform =
        RigidTransform::from_canonical(Matrix3::identity(), Vector3::new(1.0, 0.0, 0.0)).unwrap();
    structure.transform_atoms(&selected, &transform).unwrap();
    close_point(point(&structure, c), Point3::new(2.0, 3.0, 3.0));
    // Both huge and subnormal finite axes are accepted.
    for scale in [f64::MAX, f64::from_bits(1)] {
        let mut rotated = baseline.clone();
        rotated
            .rotate(
                &selected,
                Quantity::new(Point3::origin(), NANOMETER),
                Vector3::new(0.0, 0.0, scale),
                Angle::from_degrees(90.0),
            )
            .unwrap();
        close_point(point(&rotated, c), Point3::new(0.0, 1.0, 0.0));
    }
}

#[test]
fn automatic_fragments_may_contain_a_ring_on_the_moving_side() {
    let structure = fixture("CCC1CC1", &[Point3::origin(); 5]);
    let atoms = structure.topology().atom_ids();
    let edit = AngleEdit::new(structure.shared_topology(), [atoms[0], atoms[1], atoms[2]]).unwrap();
    assert_eq!(
        edit.moving_atoms().atom_ids().collect::<Vec<_>>(),
        atoms[2..]
    );
}

#[test]
fn prepared_selection_is_a_snapshot_and_repeated_definitions_stay_independent() {
    let molecule = smiles::to_molecules("CCCC").unwrap().pop().unwrap();
    let mut builder = crate::topology::TopologyBuilder::new();
    let definition = builder.add_molecule_definition(molecule.clone()).unwrap();
    builder.add_instance(definition).unwrap();
    builder.add_instance(definition).unwrap();
    let baseline = chain();
    let points = baseline.positions().values().value().repeat(2);
    let mut structure = Structure::new(
        builder.build().unwrap(),
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
    )
    .unwrap();
    let topology = structure.shared_topology();
    let [a, b, c, d] = structure.topology().atom_ids()[..4].try_into().unwrap();
    let mut moving = AtomSelection::from_atoms(topology.clone(), [d]).unwrap();
    let edit = DihedralEdit::with_moving_atoms(topology.clone(), [a, b, c, d], &moving).unwrap();
    moving.clear();
    assert_eq!(edit.moving_atoms().len(), 1);
    let before = structure.clone();
    edit.apply(&mut structure, Angle::from_degrees(-90.0))
        .unwrap();
    structure.set_distance(b, c, Length::from_nm(2.0)).unwrap();
    for &atom in &structure.topology().atom_ids()[4..] {
        assert_eq!(point(&structure, atom), point(&before, atom));
    }
}

#[test]
fn transform_atoms_uses_rotation_and_translation_together() {
    let mut structure = chain();
    let baseline = structure.clone();
    let [a, b, c, d] = ids(&structure);
    let selected = AtomSelection::from_atoms(structure.shared_topology(), [c, d]).unwrap();
    let transform = RigidTransform::from_canonical(
        Matrix3::from_columns(
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(-1.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
        ),
        Vector3::new(2.0, 3.0, 4.0),
    )
    .unwrap();
    structure.transform_atoms(&selected, &transform).unwrap();
    close_point(point(&structure, c), Point3::new(2.0, 4.0, 4.0));
    close_point(point(&structure, d), Point3::new(1.0, 4.0, 5.0));
    for atom in [a, b] {
        assert_eq!(point(&structure, atom), point(&baseline, atom));
    }
}
