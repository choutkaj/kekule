use super::MOLAR_GAS_CONSTANT;

/// The molar gas constant of the 2019 SI, the Avogadro constant times the
/// Boltzmann constant, exactly `8.314 462 618 153 24 J/(mol K)`.
const SI_MOLAR_GAS_CONSTANT: f64 = 8.314_462_618_153_24;

#[test]
fn the_gas_constant_is_the_si_constant_in_kilojoules() {
    // J/(mol K) to kJ/(mol K): the ratio of the joule's and kilojoule's
    // scales.
    let si = SI_MOLAR_GAS_CONSTANT * (1.0 / 1.0e3);
    assert!(
        (si - MOLAR_GAS_CONSTANT).abs() <= f64::EPSILON * MOLAR_GAS_CONSTANT,
        "{si} != {MOLAR_GAS_CONSTANT}"
    );
}
