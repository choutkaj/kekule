//! Element reference radii.
use kekule::molecule::{Element, VanDerWaalsRadiusSource};
use kekule::units::{Quantity, ANGSTROM, BOHR};

#[test]
fn oxygen_radii_and_the_default_source() {
    let oxygen = Element::from_atomic_number(8).unwrap();
    assert_eq!(
        oxygen.van_der_waals_radius(VanDerWaalsRadiusSource::Reference),
        Some(Quantity::new(3.2314, BOHR))
    );
    assert_eq!(
        oxygen.van_der_waals_radius(VanDerWaalsRadiusSource::Bondi),
        Some(Quantity::new(1.52, ANGSTROM))
    );
    assert_eq!(
        VanDerWaalsRadiusSource::default(),
        VanDerWaalsRadiusSource::FreeAtom
    );
}
