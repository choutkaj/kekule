//! Element data that hosts share with Kekule.

use kekule::molecule::{Element, VanDerWaalsRadiusSource};
use kekule::units::Length;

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
