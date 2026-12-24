//! `Structure::make_molecules_whole`, against the same operation on sets.

use std::sync::Arc;

use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::smiles;
use kekule::structure::{CoordinateError, Geometry, Positions, Structure, StructureSet};
use kekule::traj::periodic;
use kekule::units::{Quantity, CANONICAL_VELOCITY_UNIT, NANOMETER};

fn structure(smiles: &str, points: &[[f64; 3]], cell: Option<PeriodicCell>) -> Structure {
    let points = points.iter().map(|&[x, y, z]| Point3::new(x, y, z));
    let positions = Positions::new(Quantity::new(points.collect::<Vec<_>>(), NANOMETER)).unwrap();
    let mut structure = Structure::new(smiles::to_topology(smiles).unwrap(), positions).unwrap();
    structure.geometry_mut().set_cell(cell);
    structure
}

fn cube() -> PeriodicCell {
    let lengths = Quantity::new(Vector3::new(1.0, 1.0, 1.0), NANOMETER);
    PeriodicCell::orthorhombic(lengths, [true; 3]).unwrap()
}

fn points(structure: &Structure) -> &[Point3] {
    structure.positions().values().into_value()
}

fn whole_as_set(structure: &Structure) -> Vec<Point3> {
    let geometry =
        Geometry::new(structure.positions().clone()).with_cell(*structure.cell().unwrap());
    let mut set = StructureSet::from_geometries(structure.shared_topology(), [geometry]).unwrap();
    periodic::make_molecules_whole(&mut set).unwrap();
    let whole = set
        .get(0)
        .unwrap()
        .positions()
        .values()
        .into_value()
        .to_vec();
    whole
}

#[test]
fn molecules_are_rejoined_and_everything_else_is_kept() {
    // A propane that wraps along x and z, and a water that does not.
    let mut broken = structure(
        "CCC.O",
        &[
            [0.95, 0.5, 0.05],
            [0.08, 0.5, 0.95],
            [0.2, 0.5, 0.9],
            [0.5; 3],
        ],
        Some(cube()),
    );
    let velocities = kekule::structure::Velocities::new(Quantity::new(
        [Vector3::new(1.0, 2.0, 3.0); 4],
        CANONICAL_VELOCITY_UNIT,
    ))
    .unwrap();
    broken
        .geometry_mut()
        .set_velocities(Some(velocities))
        .unwrap();
    let mut whole = broken.clone();
    whole.make_molecules_whole().unwrap();

    let expected = [
        [0.95, 0.5, 0.05],
        [1.08, 0.5, -0.05],
        [1.2, 0.5, -0.1],
        [0.5; 3],
    ];
    for (point, [x, y, z]) in points(&whole).iter().zip(expected) {
        assert!((*point - Point3::new(x, y, z)).norm() < 1e-14);
    }
    assert_eq!(points(&whole), whole_as_set(&broken));
    assert!(Arc::ptr_eq(
        &whole.shared_topology(),
        &broken.shared_topology()
    ));
    assert_eq!(whole.cell(), broken.cell());
    assert_eq!(whole.velocities(), broken.velocities());

    // Whole molecules stay as they are, and shared.
    let again = whole.clone();
    whole.make_molecules_whole().unwrap();
    assert!(std::ptr::eq(points(&whole), points(&again)));
}

#[test]
fn skewed_and_partly_periodic_cells_take_the_shortest_bond_image() {
    let vectors = [
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(0.9, 0.2, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
    ];
    for (axes, [x, y]) in [
        ([true; 3], [0.031, -0.102]),
        ([true, false, true], [-0.069, 0.098]),
    ] {
        let cell = PeriodicCell::new(Quantity::new(vectors, NANOMETER), axes).unwrap();
        let mut whole = structure("CC", &[[0.0; 3], [0.931, 0.098, 0.0]], Some(cell));
        let as_set = whole_as_set(&whole);
        whole.make_molecules_whole().unwrap();
        assert!((points(&whole)[1] - Point3::new(x, y, 0.0)).norm() < 1e-14);
        assert_eq!(points(&whole), as_set);
    }
}

#[test]
fn a_failure_names_its_cause_and_changes_nothing() {
    let mut without_cell = structure("CC", &[[0.9, 0.0, 0.0], [0.1, 0.0, 0.0]], None);
    let error = without_cell.make_molecules_whole().unwrap_err();
    assert_eq!(error, CoordinateError::MissingCell);
    assert_eq!(error.to_string(), "The structure has no periodic cell.");

    // A ring that winds once around the cell has no finite whole.
    let mut winding = structure(
        "C1CC1.CC",
        &[
            [0.1, 0.0, 0.0],
            [0.4, 0.0, 0.0],
            [0.8, 0.0, 0.0],
            [0.9, 0.0, 0.0],
            [0.1, 0.0, 0.0],
        ],
        Some(cube()),
    );
    let before = winding.clone();
    let error = winding.make_molecules_whole().unwrap_err();
    assert!(
        matches!(error, CoordinateError::InconsistentBondImages(bond)
        if winding.topology().bond(bond).is_some())
    );
    assert_eq!(points(&winding), points(&before));

    // A nearly flat cell needs an unbounded image search.
    let vectors = [
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(1.0, 1.0e-9, 0.0),
        Vector3::new(0.0, 0.0, 1.0e9),
    ];
    let cell = PeriodicCell::new(Quantity::new(vectors, NANOMETER), [true; 3]).unwrap();
    let mut flat = structure("CC", &[[0.0; 3], [0.3, 0.4e-9, 0.0]], Some(cell));
    let error = flat.make_molecules_whole().unwrap_err();
    assert!(
        matches!(error, CoordinateError::LimitExceeded(_)),
        "{error}"
    );
}
