use super::*;
use crate::{smiles, structure::Positions};

fn fixture(smiles: &str, points: &[Point3]) -> Structure {
    Structure::new(
        smiles::to_topology(smiles).unwrap(),
        Positions::from_nm(points).unwrap(),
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
    structure.position(atom).unwrap()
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
        .set_position(a, Point3::new(0.0, 0.0, 1.0))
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
    let points = baseline.positions().values().repeat(2);
    let mut structure = Structure::new(
        builder.build().unwrap(),
        Positions::from_nm(points).unwrap(),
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
