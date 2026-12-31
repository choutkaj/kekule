//! Typed scalars: each kind converts between its units by the ratio of their
//! SI scales, and keeps its own arithmetic.
use kekule_core::units::{Angle, Area, Charge, Length, MolarEnergy, Temperature, Time};

/// The Avogadro constant of the 2019 SI, `6.022 140 76e23 1/mol`.
const AVOGADRO: f64 = 6.022_140_76e23;

/// The SI scales of the units the scalars convert between: the 2019 SI, and
/// CODATA 2018 for the bohr and the hartree.
#[allow(non_upper_case_globals)]
mod si {
    pub(super) const Nanometer: f64 = 1.0e-9;
    pub(super) const Angstrom: f64 = 1.0e-10;
    pub(super) const Picometer: f64 = 1.0e-12;
    pub(super) const Bohr: f64 = 5.291_772_109_03e-11;
    pub(super) const SquareNanometer: f64 = 1.0e-18;
    pub(super) const SquareAngstrom: f64 = 1.0e-20;
    pub(super) const Radian: f64 = 1.0;
    pub(super) const Degree: f64 = std::f64::consts::PI / 180.0;
    pub(super) const Picosecond: f64 = 1.0e-12;
    pub(super) const Femtosecond: f64 = 1.0e-15;
    pub(super) const Kilojoule: f64 = 1.0e3;
    pub(super) const KilojoulePerMole: f64 = 1.0e3;
    pub(super) const KilocaloriePerMole: f64 = 4.184e3;
    pub(super) const Hartree: f64 = 4.359_744_722_207_1e-18;
    pub(super) const Electronvolt: f64 = 1.602_176_634e-19;
}

/// `value` converted from a unit of SI scale `from` to one of scale `to`.
fn converted(value: f64, from: f64, to: f64) -> f64 {
    value * (from / to)
}

#[test]
fn conversions_are_the_ratios_of_the_si_scales_exactly() {
    use si as U;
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
fn molecular_energies_reach_molar_units_through_avogadro() {
    let per_hartree = MolarEnergy::from_hartree_per_molecule(1.0);
    let per_electronvolt = MolarEnergy::from_electronvolts_per_molecule(1.0);
    // CODATA 2018 (Tiesinga et al., Rev. Mod. Phys. 2021, 93, 025010): the
    // Hartree energy in eV, 27.211 386 245 988(53).
    let hartree = per_hartree.as_kj_per_mol() / per_electronvolt.as_kj_per_mol();
    assert!((hartree - 27.211_386_245_988).abs() < 5.3e-11, "{hartree}");
    // 1 eV per particle is the Faraday constant in kJ/mol, exactly
    // 96.485 332 123 310 0184 in the 2019 SI (e times the Avogadro constant).
    let faraday = per_electronvolt.as_kj_per_mol();
    assert!((faraday - 96.485_332_123_310_02).abs() < 1e-12, "{faraday}");
    // The product of the CODATA 2018 Hartree energy and Avogadro constant.
    let joules = per_hartree.as_kj_per_mol();
    assert!((joules - 2_625.499_639_479_9).abs() < 1e-8, "{joules}");
    let calories = per_hartree.as_kcal_per_mol();
    assert!((calories - 627.509_474_063).abs() < 1e-8, "{calories}");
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
