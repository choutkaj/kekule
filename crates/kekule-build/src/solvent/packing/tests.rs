use super::*;

#[test]
fn charry_tkatchenko_conversion_is_unchanged_for_solvation() {
    let oxygen = Element::from_atomic_number(8).unwrap();
    assert_eq!(
        reference_radius(oxygen),
        Some(3.2314 * BOHR_TO_ANGSTROM * 0.1)
    );
}
