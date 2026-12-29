use super::*;

mod reference;

#[test]
fn unit_conversion_and_dimensional_rejection() {
    let bond = parse_quantity("2 * kilocalorie_per_mole * angstrom ** -2", KJ_PER_MOL_NM2).unwrap();
    assert!((bond - 836.8).abs() < 1e-10);
    assert!((parse_quantity("180 * degree", RAD).unwrap() - std::f64::consts::PI).abs() < 1e-14);
    assert!(parse_quantity("1 * angstrom", KJ_PER_MOL).is_err());
    assert!(parse_quantity("NaN * angstrom", NM).is_err());
}
