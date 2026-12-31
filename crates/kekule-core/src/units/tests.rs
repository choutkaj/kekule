use super::*;
use crate::properties::PropertyUnit;

const LENGTH_UNITS: [LengthUnit; 4] = [
    LengthUnit::Angstrom,
    LengthUnit::Nanometer,
    LengthUnit::Bohr,
    LengthUnit::Meter,
];

fn length(unit: LengthUnit, value: f64) -> Length {
    match unit {
        LengthUnit::Angstrom => Length::from_angstrom(value),
        LengthUnit::Nanometer => Length::from_nm(value),
        LengthUnit::Bohr => Length::from_bohr(value),
        LengthUnit::Meter => Length::from_meters(value),
    }
}

fn value_in(unit: LengthUnit, length: Length) -> f64 {
    match unit {
        LengthUnit::Angstrom => length.as_angstrom(),
        LengthUnit::Nanometer => length.as_nm(),
        LengthUnit::Bohr => length.as_bohr(),
        LengthUnit::Meter => length.as_meters(),
    }
}

#[test]
fn length_unit_factors_are_the_factors_of_lengths_and_property_units() {
    for unit in LENGTH_UNITS {
        assert_eq!(unit.nm_per_unit(), length(unit, 1.0).as_nm(), "{unit}");
        assert_eq!(unit.unit_per_nm(), value_in(unit, Length::from_nm(1.0)));
        let property = PropertyUnit::from_symbol(unit.symbol()).unwrap();
        let factor = |to| property.conversion_factor_to(to).unwrap();
        assert_eq!(unit.nm_per_unit(), factor(PropertyUnit::Nanometer));
        assert_eq!(unit.angstrom_per_unit(), factor(PropertyUnit::Angstrom));
        assert_eq!(
            unit.unit_per_nm(),
            PropertyUnit::Nanometer
                .conversion_factor_to(property)
                .unwrap()
        );
    }
}

#[test]
fn coordinate_factors_are_the_angstrom_factors() {
    assert_eq!(NM_PER_ANGSTROM, LengthUnit::Angstrom.nm_per_unit());
    assert_eq!(ANGSTROM_PER_NM, LengthUnit::Angstrom.unit_per_nm());
}
