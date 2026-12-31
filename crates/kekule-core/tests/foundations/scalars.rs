//! Typed scalars: each kind converts between its units with the same factors
//! as property units, and keeps its own arithmetic.

use kekule_core::properties::PropertyUnit;
use kekule_core::units::{Angle, Area, Charge, Length, MolarEnergy, Temperature, Time};

/// The Avogadro constant of the 2019 SI, `6.022 140 76e23 1/mol`.
const AVOGADRO: f64 = 6.022_140_76e23;

/// `value` converted from `from` to `to` as a property value converts.
fn converted(value: f64, from: PropertyUnit, to: PropertyUnit) -> f64 {
    value * from.conversion_factor_to(to).unwrap()
}

#[test]
fn conversions_match_the_property_unit_factors_exactly() {
    use PropertyUnit as U;
    for value in [0.0, 1.0, 1.5, -2.25, 3.0e-7, 123.456] {
        let length = Length::from_angstrom(value);
        assert_eq!(length.as_nm(), converted(value, U::Angstrom, U::Nanometer));
        assert_eq!(
            Length::from_nm(value).as_angstrom(),
            converted(value, U::Nanometer, U::Angstrom)
        );
        assert_eq!(
            Length::from_bohr(value).as_nm(),
            converted(value, U::Bohr, U::Nanometer)
        );
        assert_eq!(
            Length::from_pm(value).as_nm(),
            converted(value, U::Picometer, U::Nanometer)
        );
        assert_eq!(
            Area::from_angstrom2(value).as_nm2(),
            converted(value, U::SquareAngstrom, U::SquareNanometer)
        );
        assert_eq!(
            Angle::from_degrees(value).as_radians(),
            converted(value, U::Degree, U::Radian)
        );
        assert_eq!(
            Angle::from_radians(value).as_degrees(),
            converted(value, U::Radian, U::Degree)
        );
        assert_eq!(
            Time::from_fs(value).as_ps(),
            converted(value, U::Femtosecond, U::Picosecond)
        );
        assert_eq!(
            MolarEnergy::from_kcal_per_mol(value).as_kj_per_mol(),
            converted(value, U::KilocaloriePerMole, U::KilojoulePerMole)
        );
        // A molecular energy is a molar one times the Avogadro constant.
        assert_eq!(
            MolarEnergy::from_hartree_per_molecule(value).as_kj_per_mol(),
            converted(value * AVOGADRO, U::Hartree, U::Kilojoule)
        );
        assert_eq!(
            MolarEnergy::from_electronvolts_per_molecule(value).as_kj_per_mol(),
            converted(value * AVOGADRO, U::Electronvolt, U::Kilojoule)
        );
    }
}

#[test]
fn fixed_units_round_trip_exactly() {
    assert_eq!(Length::from_nm(0.15).as_nm(), 0.15);
    assert_eq!(Length::from_angstrom(1.5).as_nm(), 0.15);
    assert!((Time::from_ps(2.0).as_fs() - 2000.0).abs() < 1.0e-9);
    assert_eq!(Charge::from_e(-0.5).as_e(), -0.5);
    assert_eq!(Temperature::from_kelvin(300.0).as_kelvin(), 300.0);
    assert_eq!(
        Angle::from_degrees(180.0).as_radians(),
        std::f64::consts::PI
    );
}

#[test]
fn arithmetic_keeps_the_kind() {
    let a = Length::from_nm(0.3);
    let b = Length::from_angstrom(1.0);
    assert_eq!(a + b, Length::from_nm(a.as_nm() + b.as_nm()));
    assert_eq!(a - b, Length::from_nm(a.as_nm() - b.as_nm()));
    assert_eq!(-a, Length::from_nm(-0.3));
    assert_eq!(a * 2.0, Length::from_nm(0.6));
    assert_eq!(2.0 * a, Length::from_nm(0.6));
    assert_eq!(a / 3.0, Length::from_nm(0.3 / 3.0));
    assert_eq!(a / b, a.as_nm() / b.as_nm());
    assert!(b < a);
    assert_eq!(a.min(b), b);
    assert_eq!(a.max(b), a);
    assert_eq!((-a).abs(), a);
    assert!(!Length::from_nm(f64::NAN).is_finite());
    assert_eq!([a, b].iter().sum::<Length>(), a + b);
    assert_eq!([a, b].into_iter().sum::<Length>(), a + b);
    let mut total = Length::ZERO;
    total += a;
    total -= b;
    assert_eq!(total, a - b);
}

#[test]
fn display_writes_the_fixed_unit() {
    assert_eq!(Length::from_angstrom(1.5).to_string(), "0.15 nm");
    assert_eq!(format!("{:.2}", Angle::from_radians(1.0)), "1.00 rad");
    assert_eq!(MolarEnergy::from_kj_per_mol(-4.0).to_string(), "-4 kJ/mol");
    assert_eq!(Area::from_nm2(2.0).to_string(), "2 nm^2");
    assert_eq!(Charge::from_e(1.0).to_string(), "1 e");
    assert_eq!(Temperature::from_kelvin(300.0).to_string(), "300 K");
    assert_eq!(Time::from_ps(0.5).to_string(), "0.5 ps");
}
