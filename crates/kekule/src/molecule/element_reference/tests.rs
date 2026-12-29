use super::*;

#[test]
fn requested_reference_radius_falls_back_to_free_atom_value() {
    let neodymium = Element::from_atomic_number(60).unwrap();
    assert!(REFERENCE_VDW_RADIUS_BOHR[60].is_none());
    assert!(
        (neodymium
            .van_der_waals_radius(VanDerWaalsRadiusSource::Reference)
            .unwrap()
            .as_angstrom()
            - 2.90)
            .abs()
            < 0.03
    );
}

#[test]
fn charry_tkatchenko_conversion_is_unchanged_for_solvation() {
    let oxygen = Element::from_atomic_number(8).unwrap();
    assert_eq!(
        oxygen.van_der_waals_radius_angstrom(VanDerWaalsRadiusSource::Reference),
        Some(3.2314 * BOHR_TO_ANGSTROM)
    );
    assert_eq!(
        oxygen.van_der_waals_radius_angstrom(VanDerWaalsRadiusSource::Bondi),
        Some(1.52)
    );
    assert_eq!(
        VanDerWaalsRadiusSource::default(),
        VanDerWaalsRadiusSource::FreeAtom
    );
}

#[test]
fn missing_both_vdw_sources_is_explicit() {
    let livermorium = Element::from_atomic_number(116).unwrap();
    assert_eq!(
        livermorium.van_der_waals_radius(VanDerWaalsRadiusSource::FreeAtom),
        None
    );
}
