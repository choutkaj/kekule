//! Length units: their factors, and units chosen at run time.

use kekule_core::units::{Length, LengthUnit, ANGSTROM_PER_NM, NM_PER_ANGSTROM};

/// A length unit with the named constructor and reader of [`Length`] for it.
type NamedUnit = (LengthUnit, fn(f64) -> Length, fn(Length) -> f64);

#[test]
fn lengths_convert_in_a_unit_chosen_at_run_time_as_the_named_ones_do() {
    let named: [NamedUnit; 4] = [
        (
            LengthUnit::Angstrom,
            Length::from_angstrom,
            Length::as_angstrom,
        ),
        (LengthUnit::Nanometer, Length::from_nm, Length::as_nm),
        (LengthUnit::Bohr, Length::from_bohr, Length::as_bohr),
        (LengthUnit::Meter, Length::from_meters, Length::as_meters),
    ];
    for (unit, from, read) in named {
        for value in [1.0, -2.5, 1.0e-3, 7.25e4] {
            // Bit for bit, so a codec's factors do not change its output.
            assert_eq!(Length::from_unit(value, unit), from(value), "{unit}");
            let length = Length::from_nm(value);
            assert_eq!(
                length.in_unit(unit).to_bits(),
                read(length).to_bits(),
                "{unit}"
            );
        }
    }
    let close = |left: f64, right: f64| (left / right - 1.0).abs() < 1e-15;
    assert!(close(
        Length::from_unit(1.0, LengthUnit::Angstrom).as_nm(),
        0.1
    ));
    assert!(close(
        Length::from_nm(1.0).in_unit(LengthUnit::Meter),
        1.0e-9
    ));
}

/// The length units of coordinates.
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
fn length_unit_factors_are_the_factors_of_lengths() {
    for unit in LENGTH_UNITS {
        assert_eq!(unit.nm_per_unit(), length(unit, 1.0).as_nm(), "{unit}");
        assert_eq!(unit.unit_per_nm(), value_in(unit, Length::from_nm(1.0)));
    }
}

#[test]
fn coordinate_factors_are_the_angstrom_factors() {
    assert_eq!(NM_PER_ANGSTROM, LengthUnit::Angstrom.nm_per_unit());
    assert_eq!(ANGSTROM_PER_NM, LengthUnit::Angstrom.unit_per_nm());
}
