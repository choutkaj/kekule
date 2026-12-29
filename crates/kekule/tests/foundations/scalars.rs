//! Typed scalars: each kind converts between its units with the same factors
//! the runtime unit system used, and keeps its own arithmetic.

use kekule::units::{
    constants::AVOGADRO, Angle, Area, Charge, Length, MolarEnergy, Quantity, Temperature, Time,
    ANGSTROM, BOHR, DEGREE, ELECTRONVOLT, FEMTOSECOND, HARTREE, KILOCALORIE_PER_MOLE,
    KILOJOULE_PER_MOLE, NANOMETER, PICOSECOND, RADIAN, SQUARE_ANGSTROM, SQUARE_NANOMETER,
};

#[test]
fn conversions_match_the_runtime_unit_system_exactly() {
    for value in [0.0, 1.0, 1.5, -2.25, 3.0e-7, 123.456] {
        let length = Length::from_angstrom(value);
        assert_eq!(
            length.as_nm(),
            Quantity::new(value, ANGSTROM).value_in(NANOMETER).unwrap()
        );
        assert_eq!(
            Length::from_nm(value).as_angstrom(),
            Quantity::new(value, NANOMETER).value_in(ANGSTROM).unwrap()
        );
        assert_eq!(
            Length::from_bohr(value).as_nm(),
            Quantity::new(value, BOHR).value_in(NANOMETER).unwrap()
        );
        assert_eq!(
            Area::from_angstrom2(value).as_nm2(),
            Quantity::new(value, SQUARE_ANGSTROM)
                .value_in(SQUARE_NANOMETER)
                .unwrap()
        );
        assert_eq!(
            Angle::from_degrees(value).as_radians(),
            Quantity::new(value, DEGREE).value_in(RADIAN).unwrap()
        );
        assert_eq!(
            Angle::from_radians(value).as_degrees(),
            Quantity::new(value, RADIAN).value_in(DEGREE).unwrap()
        );
        assert_eq!(
            Time::from_fs(value).as_ps(),
            Quantity::new(value, FEMTOSECOND)
                .value_in(PICOSECOND)
                .unwrap()
        );
        assert_eq!(
            MolarEnergy::from_kcal_per_mol(value).as_kj_per_mol(),
            Quantity::new(value, KILOCALORIE_PER_MOLE)
                .value_in(KILOJOULE_PER_MOLE)
                .unwrap()
        );
        assert_eq!(
            MolarEnergy::from_hartree_per_molecule(value).as_kj_per_mol(),
            Quantity::new(value, HARTREE)
                .try_mul(AVOGADRO)
                .unwrap()
                .value_in(KILOJOULE_PER_MOLE)
                .unwrap()
        );
        assert_eq!(
            MolarEnergy::from_electronvolts_per_molecule(value).as_kj_per_mol(),
            Quantity::new(value, ELECTRONVOLT)
                .try_mul(AVOGADRO)
                .unwrap()
                .value_in(KILOJOULE_PER_MOLE)
                .unwrap()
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
