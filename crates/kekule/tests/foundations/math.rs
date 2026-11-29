use kekule::math::{Lattice, PeriodicCell, PeriodicCellError, Point3, Vector3};
use kekule::units::{Quantity, KELVIN, NANOMETER};

#[test]
fn vector_norm_preserves_representable_extreme_magnitudes() {
    for scale in [1e-200, 1.0, 1e200] {
        let norm = Vector3::new(3.0 * scale, -4.0 * scale, 0.0).norm();
        assert!((norm / (5.0 * scale) - 1.0).abs() < 1e-15);
    }
    for magnitude in [f64::from_bits(1), f64::MIN_POSITIVE, f64::MAX] {
        assert_eq!(Vector3::new(0.0, 0.0, magnitude).norm(), magnitude);
    }
    assert_eq!(Vector3::zero().norm(), 0.0);
}

#[test]
fn a_cell_has_an_origin_its_center_and_equality_include() {
    let cell = PeriodicCell::orthorhombic(
        Quantity::new(Vector3::new(1.0, 2.0, 3.0), NANOMETER),
        [true; 3],
    )
    .unwrap();
    assert!(cell.is_at_coordinate_origin());
    assert_eq!(cell.center().into_value(), Point3::new(0.5, 1.0, 1.5));
    let placed = cell
        .with_origin(Quantity::new(Point3::new(1.0, 0.0, -2.0), NANOMETER))
        .unwrap();
    assert!(!placed.is_at_coordinate_origin());
    assert_eq!(placed.origin().into_value(), Point3::new(1.0, 0.0, -2.0));
    assert_eq!(placed.center().into_value(), Point3::new(1.5, 1.0, -0.5));
    assert_ne!(placed, cell);
    assert_eq!(placed.vectors(), cell.vectors());
    assert!(matches!(
        cell.with_origin(Quantity::new(Point3::new(f64::NAN, 0.0, 0.0), NANOMETER)),
        Err(PeriodicCellError::NonFiniteOrigin)
    ));
    assert!(matches!(
        cell.with_origin(Quantity::new(Point3::origin(), KELVIN)),
        Err(PeriodicCellError::Unit(_))
    ));
    let lattice = Lattice::new(placed).unwrap();
    let fractional = lattice
        .fractional_point(Quantity::new(Point3::new(1.5, 1.0, -0.5), NANOMETER))
        .unwrap();
    assert!(fractional.iter().all(|value| (value - 0.5).abs() < 1e-15));
}
