//! Property units: their symbols, kinds and conversion factors.

use kekule_core::properties::{PropertyUnit, PropertyUnitKind};

/// The Avogadro constant of the 2019 SI, `6.022 140 76e23 1/mol`.
const AVOGADRO: f64 = 6.022_140_76e23;

fn factor(from: PropertyUnit, to: PropertyUnit) -> f64 {
    from.conversion_factor_to(to).unwrap()
}

#[test]
fn every_unit_has_its_own_symbol_which_names_it() {
    assert_eq!(PropertyUnit::ALL.len(), 37);
    for (index, unit) in PropertyUnit::ALL.iter().enumerate() {
        assert!(
            PropertyUnit::ALL[..index].iter().all(|other| other != unit),
            "{unit} is listed twice"
        );
        assert!(
            PropertyUnit::ALL[..index]
                .iter()
                .all(|other| other.symbol() != unit.symbol()),
            "{unit} shares its symbol"
        );
        assert_eq!(PropertyUnit::from_symbol(unit.symbol()), Some(*unit));
        assert_eq!(unit.to_string(), unit.symbol());
        assert_eq!(unit.conversion_factor_to(*unit), Some(1.0), "{unit}");
    }
    assert_eq!(PropertyUnit::from_symbol("nmx"), None);
    assert_eq!(PropertyUnit::from_symbol(""), None);
    assert_eq!(PropertyUnit::Dimensionless.symbol(), "1");
}

#[test]
fn values_convert_within_a_kind() {
    assert!((10.0 * factor(PropertyUnit::Angstrom, PropertyUnit::Nanometer) - 1.0).abs() < 1.0e-12);
    assert!(
        (factor(
            PropertyUnit::KilocaloriePerMole,
            PropertyUnit::KilojoulePerMole
        ) - 4.184)
            .abs()
            < 1.0e-12
    );
    assert!(
        (180.0 * factor(PropertyUnit::Degree, PropertyUnit::Radian) - std::f64::consts::PI).abs()
            < 1.0e-12
    );
    assert_eq!(
        factor(PropertyUnit::Nanometer, PropertyUnit::Angstrom),
        10.0
    );
    assert_eq!(
        factor(
            PropertyUnit::KilojoulePerMolePerAngstrom,
            PropertyUnit::KilojoulePerMolePerNanometer
        ),
        10.0
    );
    assert_eq!(
        100.0 * factor(PropertyUnit::Picometer, PropertyUnit::Angstrom),
        1.0
    );
    assert_eq!(
        PropertyUnit::Angstrom.conversion_factor_to(PropertyUnit::Kelvin),
        None
    );
}

#[test]
fn the_dalton_is_a_molar_mass() {
    assert_eq!(PropertyUnit::Dalton.kind(), PropertyUnitKind::MolarMass);
    assert_ne!(PropertyUnit::Dalton.kind(), PropertyUnit::Kilogram.kind());
    assert_eq!(
        PropertyUnit::Dalton.conversion_factor_to(PropertyUnit::Kilogram),
        None
    );
}

#[test]
fn bar_is_the_pressure_unit() {
    assert_eq!(PropertyUnit::Bar.kind(), PropertyUnitKind::Pressure);
    assert_eq!(PropertyUnit::Bar.symbol(), "bar");
}

#[test]
fn atomic_energy_units_are_molecular_and_reach_molar_units_through_avogadro() {
    for unit in [PropertyUnit::Hartree, PropertyUnit::Electronvolt] {
        assert_eq!(unit.kind(), PropertyUnit::Joule.kind());
        assert_eq!(
            unit.conversion_factor_to(PropertyUnit::KilojoulePerMole),
            None
        );
    }
    // CODATA 2018 (Tiesinga et al., Rev. Mod. Phys. 2021, 93, 025010): the
    // Hartree energy in eV, 27.211 386 245 988(53).
    let hartree = factor(PropertyUnit::Hartree, PropertyUnit::Electronvolt);
    assert!((hartree - 27.211_386_245_988).abs() < 5.3e-11, "{hartree}");
    // The energy of a mole of molecules: the Avogadro constant times the
    // molecular energy, in kJ and kcal.
    let molar = |unit, target| AVOGADRO * factor(unit, target);
    // 1 eV per particle is the Faraday constant in kJ/mol, exactly
    // 96.485 332 123 310 0184 in the 2019 SI (e times the Avogadro constant).
    let faraday = molar(PropertyUnit::Electronvolt, PropertyUnit::Kilojoule);
    assert!((faraday - 96.485_332_123_310_02).abs() < 1e-12, "{faraday}");
    // The product of the CODATA 2018 Hartree energy and Avogadro constant.
    let joules = molar(PropertyUnit::Hartree, PropertyUnit::Kilojoule);
    assert!((joules - 2_625.499_639_479_9).abs() < 1e-8, "{joules}");
    let calories = molar(PropertyUnit::Hartree, PropertyUnit::Kilocalorie);
    assert!((calories - 627.509_474_063).abs() < 1e-8, "{calories}");
}

#[test]
fn a_debye_is_a_dipole_moment() {
    assert_eq!(PropertyUnit::Debye.kind(), PropertyUnitKind::Dipole);
    assert_eq!(
        PropertyUnit::Debye.conversion_factor_to(PropertyUnit::ElementaryCharge),
        None
    );
}

#[test]
fn atomic_unit_symbols_name_their_units() {
    assert_eq!(PropertyUnit::Hartree.symbol(), "hartree");
    assert_eq!(PropertyUnit::Electronvolt.symbol(), "eV");
    assert_eq!(PropertyUnit::Debye.symbol(), "D");
}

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
