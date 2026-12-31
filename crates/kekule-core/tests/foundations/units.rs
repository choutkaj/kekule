//! Length units chosen at run time.

/// A length unit with the named constructor and reader of [`Length`] for it.
type NamedUnit = (
    kekule_core::units::LengthUnit,
    fn(f64) -> kekule_core::units::Length,
    fn(kekule_core::units::Length) -> f64,
);

#[test]
fn lengths_convert_in_a_unit_chosen_at_run_time_as_the_named_ones_do() {
    use kekule_core::units::{Length, LengthUnit};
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
