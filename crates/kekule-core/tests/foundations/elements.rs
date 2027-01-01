//! Element data that hosts share with Kekule.

use kekule_core::molecule::{Element, VanDerWaalsRadiusSource};
use kekule_core::units::Length;

#[test]
fn display_radii_cascade_through_bondi_mantina_bondi_and_alvarez() {
    let mut covered = 0;
    for number in 1..=118 {
        let element = Element::from_atomic_number(number).unwrap();
        let cascade = [
            VanDerWaalsRadiusSource::BondiMantina,
            VanDerWaalsRadiusSource::Bondi,
            VanDerWaalsRadiusSource::Alvarez,
        ]
        .into_iter()
        .find_map(|source| element.van_der_waals_radius(source));
        assert_eq!(element.display_radius(), cascade, "{}", element.symbol());
        covered += usize::from(cascade.is_some());
    }
    assert!(covered > 90, "{covered} elements have a display radius");
    let radius = |symbol: &str| {
        Element::from_symbol(symbol)
            .unwrap()
            .display_radius()
            .unwrap()
    };
    assert_eq!(radius("H"), Length::from_angstrom(1.10));
    assert_eq!(radius("C"), Length::from_angstrom(1.70));
    assert_eq!(radius("Fe"), Length::from_angstrom(2.44));
}

#[test]
fn carbon_reference_values_match_archived_sources() {
    let carbon = Element::from_atomic_number(6).unwrap();

    assert_eq!(carbon.covalent_radius(), Some(Length::from_angstrom(0.76)));
    let bohr = Length::from_bohr(1.0).as_nm();
    assert_eq!(
        carbon.dipole_polarizability(),
        Some(11.3 * (bohr * bohr * bohr))
    );
    assert!(
        (carbon
            .van_der_waals_radius(VanDerWaalsRadiusSource::FreeAtom)
            .unwrap()
            .as_angstrom()
            - 1.91)
            .abs()
            < 0.02
    );
}

fn radius(element: u8, source: VanDerWaalsRadiusSource) -> Option<Length> {
    Element::from_atomic_number(element)
        .unwrap()
        .van_der_waals_radius(source)
}

fn angstrom(value: f64) -> Option<Length> {
    Some(Length::from_angstrom(value))
}

#[test]
fn bondi_column_follows_bondi_1964_with_mantina_completions() {
    use VanDerWaalsRadiusSource::Bondi;
    // Table I hydrogen, carbon, and bromine; Table XIV lithium, mercury,
    // cadmium, and platinum's X-ray value; a Mantina completion.
    for (element, expected) in [
        (1, 1.20),
        (6, 1.70),
        (35, 1.85),
        (3, 1.82),
        (80, 1.55),
        (48, 1.58),
        (78, 1.72),
        (38, 2.49),
    ] {
        assert_eq!(
            radius(element, Bondi),
            angstrom(expected),
            "element {element}"
        );
    }
    let covered = (1..=118).filter(|&z| radius(z, Bondi).is_some()).count();
    assert_eq!(covered, 54);
    // No fallback to another column: iron and the lanthanides have no
    // Bondi radius.
    assert_eq!(radius(26, Bondi), None);
    assert_eq!(radius(64, Bondi), None);
}

#[test]
fn bondi_mantina_column_is_table_twelve() {
    use VanDerWaalsRadiusSource::{Bondi, BondiMantina};
    let covered = (1..=118)
        .filter(|&z| radius(z, BondiMantina).is_some())
        .collect::<Vec<_>>();
    assert_eq!(covered.len(), 44);
    let differing = covered
        .iter()
        .copied()
        .filter(|&z| radius(z, BondiMantina) != radius(z, Bondi))
        .collect::<Vec<_>>();
    // Hydrogen, lithium, and bromine.
    assert_eq!(differing, [1, 3, 35]);
    assert_eq!(radius(1, BondiMantina), angstrom(1.10));
    assert_eq!(radius(29, BondiMantina), None);
}

#[test]
fn alvarez_column_follows_table_one() {
    use VanDerWaalsRadiusSource::Alvarez;
    for (element, expected) in [(1, 1.20), (6, 1.77), (26, 2.44), (54, 2.06), (99, 2.7)] {
        assert_eq!(
            radius(element, Alvarez),
            angstrom(expected),
            "element {element}"
        );
    }
    let missing = (1..=118)
        .filter(|&z| radius(z, Alvarez).is_none())
        .collect::<Vec<_>>();
    let expected = [61, 84, 85, 86, 87, 88]
        .into_iter()
        .chain(100..=118)
        .collect::<Vec<_>>();
    assert_eq!(missing, expected);
}

#[test]
fn element_exposes_foundational_covalent_radii() {
    let hydrogen = Element::from_symbol("H").expect("hydrogen");
    let carbon = Element::from_symbol("C").expect("carbon");
    let curium = Element::from_symbol("Cm").expect("curium");
    let oganesson = Element::from_symbol("Og").expect("oganesson");

    assert_eq!(
        hydrogen.covalent_radius(),
        Some(Length::from_angstrom(0.31))
    );
    assert_eq!(carbon.covalent_radius(), Some(Length::from_angstrom(0.76)));
    assert_eq!(curium.covalent_radius(), Some(Length::from_angstrom(1.69)));
    assert_eq!(oganesson.covalent_radius(), None);
}

#[test]
fn missing_both_vdw_sources_is_explicit() {
    let livermorium = Element::from_atomic_number(116).unwrap();
    assert_eq!(
        livermorium.van_der_waals_radius(VanDerWaalsRadiusSource::FreeAtom),
        None
    );
}
