//! Unit composition, conversion and approximate comparison at representability limits.

use kekule::math::Point3;
use kekule::structure::{DenseArrayError, Positions};
use kekule::units::{
    BaseDimension, Dimension, Quantity, Unit, UnitError, ANGSTROM, DIMENSIONLESS, METER, NANOMETER,
};

fn unit(dimension: Dimension, scale: f64) -> Unit {
    Unit::new(dimension, scale, None).unwrap()
}

#[test]
fn dynamic_unit_composition_rejects_unrepresentable_scales() {
    let tiny_length = unit(Dimension::LENGTH, 1e-200);
    let tiny_factor = unit(Dimension::DIMENSIONLESS, 1e-200);
    let huge_factor = unit(Dimension::DIMENSIONLESS, 1e200);
    let huge_length = unit(Dimension::LENGTH, 1e200);
    for result in [
        tiny_length.try_mul(tiny_factor),
        tiny_length.try_div(huge_factor),
        tiny_length.try_powi(2),
        huge_length.try_mul(huge_factor),
        huge_length.try_div(tiny_factor),
        tiny_length.try_powi(-2),
    ] {
        assert!(matches!(result, Err(UnitError::InvalidScale(_))));
    }
    assert_eq!(tiny_length.try_powi(0), Ok(DIMENSIONLESS));
    assert_eq!(tiny_length.try_mul(huge_factor), Ok(METER));
    assert_eq!(tiny_length.try_div(tiny_factor), Ok(METER));

    let tiny_quantity = Quantity::new(1.0, tiny_length);
    assert!(matches!(
        tiny_quantity.try_mul(Quantity::new(1.0, tiny_factor)),
        Err(UnitError::InvalidScale(_))
    ));
    assert!(matches!(
        tiny_quantity.try_div(Quantity::new(1.0, huge_factor)),
        Err(UnitError::InvalidScale(_))
    ));
    assert_eq!(
        Quantity::new(2.0, NANOMETER).try_mul(Quantity::new(3.0, DIMENSIONLESS)),
        Ok(Quantity::new(6.0, NANOMETER))
    );
    assert_eq!(
        Quantity::new(6.0, NANOMETER).try_div(Quantity::new(3.0, DIMENSIONLESS)),
        Ok(Quantity::new(2.0, NANOMETER))
    );
}

#[test]
fn dimension_composition_never_wraps_in_any_build_profile() {
    let max = unit(
        Dimension::LENGTH.with_exponent(BaseDimension::Length, i32::MAX),
        1.0,
    );
    let min = unit(
        Dimension::LENGTH.with_exponent(BaseDimension::Length, i32::MIN),
        1.0,
    );
    for result in [
        max.try_mul(METER),
        min.try_div(METER),
        max.try_powi(2),
        min.try_powi(-1),
    ] {
        assert_eq!(result, Err(UnitError::DimensionOverflow));
    }
    assert_eq!(max.try_div(max), Ok(DIMENSIONLESS));
    assert_eq!(min.try_powi(0), Ok(DIMENSIONLESS));
}

#[test]
fn composition_rejects_unrepresentable_scales() {
    let tiny = unit(Dimension::LENGTH, 1e-200);
    let huge = unit(Dimension::LENGTH, 1e200);
    assert_eq!(tiny.try_mul(tiny), Err(UnitError::InvalidScale(0.0)));
    assert_eq!(tiny.try_div(huge), Err(UnitError::InvalidScale(0.0)));
    assert_eq!(tiny.try_powi(2), Err(UnitError::InvalidScale(0.0)));
    assert_eq!(
        Quantity::new(1.0, tiny).try_mul(Quantity::new(1.0, tiny)),
        Err(UnitError::InvalidScale(0.0))
    );
    assert_eq!(
        Quantity::new(1.0, tiny).try_div(Quantity::new(1.0, huge)),
        Err(UnitError::InvalidScale(0.0))
    );
    let max = unit(
        Dimension::LENGTH.with_exponent(BaseDimension::Length, i32::MAX),
        1.0,
    );
    assert_eq!(max.try_mul(METER), Err(UnitError::DimensionOverflow));
}

#[test]
fn conversions_reject_zero_and_infinite_intermediate_factors() {
    let small = unit(Dimension::LENGTH, 1e-300);
    let large = unit(Dimension::LENGTH, 1e100);
    for (from, to) in [(small, large), (large, small)] {
        assert_eq!(
            from.conversion_factor_to(to),
            Err(UnitError::UnrepresentableConversion { from, to })
        );
        assert_eq!(
            Quantity::new(1e300, from).value_in(to),
            Err(UnitError::UnrepresentableConversion { from, to })
        );
        assert!(matches!(
            Quantity::new(vec![1e300], from).into_unit(to),
            Err(UnitError::UnrepresentableConversion { .. })
        ));
    }
    // Positive subnormal ratios are representable and remain usable.
    let subnormal = unit(Dimension::LENGTH, f64::from_bits(1));
    assert_eq!(subnormal.conversion_factor_to(METER), Ok(f64::from_bits(1)));
    assert_eq!(small.conversion_factor_to(small), Ok(1.0));

    let too_large = unit(Dimension::LENGTH, 1e300);
    assert!(matches!(
        Positions::new(Quantity::new(vec![Point3::new(1.0, 0.0, 0.0)], too_large)),
        Err(DenseArrayError::Unit(
            UnitError::UnrepresentableConversion { .. }
        ))
    ));
    let mut positions = Positions::zeros(1);
    let before = positions.clone();
    assert!(matches!(
        positions.set(0, Quantity::new(Point3::new(1.0, 0.0, 0.0), too_large)),
        Err(DenseArrayError::Unit(
            UnitError::UnrepresentableConversion { .. }
        ))
    ));
    assert_eq!(positions, before);
}

#[test]
fn approximate_comparison_rejects_nonfinite_values_before_tolerance_arithmetic() {
    let finite = Quantity::new(1.0, DIMENSIONLESS);
    for tolerance in [-1.0, f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        assert_eq!(
            finite.is_close(&finite, tolerance, Quantity::new(0.0, DIMENSIONLESS)),
            Ok(false)
        );
        assert_eq!(
            finite.is_close(&finite, 0.0, Quantity::new(tolerance, DIMENSIONLESS)),
            Ok(false)
        );
    }
    for invalid in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        let invalid = Quantity::new(invalid, DIMENSIONLESS);
        let finite = Quantity::new(1.0, DIMENSIONLESS);
        for tolerance in [0.0, 1e-6, 1.0, f64::MAX] {
            assert_eq!(
                finite.is_close(&invalid, tolerance, Quantity::new(0.0, DIMENSIONLESS)),
                Ok(false)
            );
            assert_eq!(
                invalid.is_close(&finite, tolerance, Quantity::new(0.0, DIMENSIONLESS)),
                Ok(false)
            );
            assert_eq!(
                invalid.is_close(&invalid, tolerance, Quantity::new(0.0, DIMENSIONLESS)),
                Ok(false)
            );
        }
    }
    assert_eq!(
        Quantity::new(1.0, NANOMETER).is_close(
            &Quantity::new(f64::MAX, METER),
            1e-6,
            Quantity::new(0.0, NANOMETER)
        ),
        Ok(false)
    );
    assert!(matches!(
        Quantity::new(1.0, NANOMETER).is_close(
            &Quantity::new(1.0, unit(Dimension::LENGTH, 1e300)),
            1e-6,
            Quantity::new(0.0, NANOMETER)
        ),
        Err(UnitError::UnrepresentableConversion { .. })
    ));
}

#[test]
fn approximate_comparison_handles_finite_extremes_without_overflow() {
    let positive = Quantity::new(f64::MAX, DIMENSIONLESS);
    let negative = Quantity::new(-f64::MAX, DIMENSIONLESS);
    assert_eq!(
        positive.is_close(&negative, 1.0, Quantity::new(0.0, DIMENSIONLESS)),
        Ok(false)
    );
    assert_eq!(
        positive.is_close(&negative, 0.75, Quantity::new(f64::MAX, DIMENSIONLESS)),
        Ok(false)
    );
    assert_eq!(
        positive.is_close(&negative, 1.0, Quantity::new(f64::MAX, DIMENSIONLESS)),
        Ok(true)
    );
    assert_eq!(
        positive.is_close(&positive, 0.0, Quantity::new(0.0, DIMENSIONLESS)),
        Ok(true)
    );
    assert_eq!(
        Quantity::new(0.0, DIMENSIONLESS).is_close(
            &Quantity::new(-0.0, DIMENSIONLESS),
            0.0,
            Quantity::new(0.0, DIMENSIONLESS)
        ),
        Ok(true)
    );
    let subnormal = f64::from_bits(1);
    assert_eq!(
        Quantity::new(subnormal, DIMENSIONLESS).is_close(
            &Quantity::new(0.0, DIMENSIONLESS),
            0.0,
            Quantity::new(subnormal, DIMENSIONLESS)
        ),
        Ok(true)
    );
    assert_eq!(
        Quantity::new(1.0, NANOMETER).is_close(
            &Quantity::new(10.0, ANGSTROM),
            1e-12,
            Quantity::new(0.0, NANOMETER)
        ),
        Ok(true)
    );
}

#[test]
fn bar_is_the_canonical_pressure_and_pressure_volume_work_is_molar_energy() {
    use kekule::units::constants::AVOGADRO;
    use kekule::units::{BAR, CANONICAL_PRESSURE_UNIT, CUBIC_NANOMETER, KILOJOULE_PER_MOLE};

    assert_eq!(CANONICAL_PRESSURE_UNIT, BAR);
    assert_eq!(BAR.symbol(), Some("bar"));
    let pascal = unit(BAR.dimension(), 1.0);
    assert_eq!(Quantity::new(1.0e5, pascal).value_in(BAR), Ok(1.0));
    // 1 bar nm^3 per molecule is 1e-22 J, or 0.060 221 407 6 kJ/mol.
    let work = Quantity::new(1.0, BAR)
        .try_mul(Quantity::new(1.0, CUBIC_NANOMETER))
        .and_then(|work| work.try_mul(AVOGADRO))
        .unwrap()
        .value_in(KILOJOULE_PER_MOLE)
        .unwrap();
    assert!((work - 0.060_221_407_6).abs() < 1e-15, "{work}");
}

#[test]
fn atomic_energy_units_are_molecular_and_reach_molar_units_through_avogadro() {
    use kekule::units::constants::AVOGADRO;
    use kekule::units::{ELECTRONVOLT, HARTREE, JOULE, KILOCALORIE_PER_MOLE, KILOJOULE_PER_MOLE};

    for unit in [HARTREE, ELECTRONVOLT] {
        assert!(unit.is_compatible(JOULE));
        assert!(matches!(
            Quantity::new(1.0, unit).value_in(KILOJOULE_PER_MOLE),
            Err(UnitError::IncompatibleUnits { .. })
        ));
    }
    // CODATA 2018 (Tiesinga et al., Rev. Mod. Phys. 2021, 93, 025010): the
    // Hartree energy in eV, 27.211 386 245 988(53).
    let hartree = Quantity::new(1.0, HARTREE).value_in(ELECTRONVOLT).unwrap();
    assert!((hartree - 27.211_386_245_988).abs() < 5.3e-11, "{hartree}");
    let molar = |unit, target| {
        Quantity::new(1.0, unit)
            .try_mul(AVOGADRO)
            .and_then(|energy| energy.value_in(target))
            .unwrap()
    };
    // 1 eV per particle is the Faraday constant in kJ/mol, exactly
    // 96.485 332 123 310 0184 in the 2019 SI (e times the Avogadro constant).
    let faraday = molar(ELECTRONVOLT, KILOJOULE_PER_MOLE);
    assert!((faraday - 96.485_332_123_310_02).abs() < 1e-12, "{faraday}");
    // The product of the CODATA 2018 Hartree energy and Avogadro constant.
    let joules = molar(HARTREE, KILOJOULE_PER_MOLE);
    assert!((joules - 2_625.499_639_479_9).abs() < 1e-8, "{joules}");
    let calories = molar(HARTREE, KILOCALORIE_PER_MOLE);
    assert!((calories - 627.509_474_063).abs() < 1e-8, "{calories}");
}

#[test]
fn a_debye_measures_charge_times_length() {
    use kekule::units::{BOHR, COULOMB, DEBYE, ELEMENTARY_CHARGE};

    // The debye is 1e-18 statC cm, or 3.335 640 951 98e-30 C m.
    let coulomb_meter = COULOMB.try_mul(METER).unwrap();
    let debye = Quantity::new(1.0, DEBYE).value_in(coulomb_meter).unwrap();
    assert!((debye / 3.335_640_951_98e-30 - 1.0).abs() < 1e-11);
    // CODATA 2018: the atomic unit of electric dipole moment, e times the
    // bohr radius, is 8.478 353 6255(13)e-30 C m.
    let atomic = ELEMENTARY_CHARGE.try_mul(BOHR).unwrap();
    let moment = Quantity::new(1.0, atomic);
    let si = moment.value_in(coulomb_meter).unwrap();
    assert!((si / 8.478_353_625_5e-30 - 1.0).abs() < 2e-10);
    let debyes = moment.value_in(DEBYE).unwrap();
    assert!((debyes - 2.541_746_473).abs() < 1e-9, "{debyes}");
    assert!(DEBYE.conversion_factor_to(ELEMENTARY_CHARGE).is_err());
}

#[test]
fn atomic_unit_symbols_name_their_units() {
    use kekule::units::{DEBYE, ELECTRONVOLT, HARTREE};

    assert_eq!(HARTREE.symbol(), Some("hartree"));
    assert_eq!(ELECTRONVOLT.symbol(), Some("eV"));
    assert_eq!(DEBYE.symbol(), Some("D"));
}
