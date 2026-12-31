//! Rejection of hostile structure set files, kind 4: every stored time and
//! geometry value is checked, and no truncation or corruption panics.

use kekule_core::diagnostics::{DiagnosticKind, Format, FormatError};
use kekule_core::math::Point3;
use kekule_core::properties::{PropertyKey, PropertyUnit, PropertyValue};
use kekule_core::structure::{Geometry, Positions, StructureSet};
use kekule_core::units::Time;
use kekule_native::native::{self, NativeObject, NativeReadOptions, NativeWriteOptions};

use super::native_versions::resealed;

/// Steps that mark where the geometries' steps are stored.
const STEPS: [u64; 3] = [
    0x1111_2222_3333_4444,
    0x1111_2222_3333_4445,
    0x1111_2222_3333_4446,
];
const X: [f64; 3] = [0.111_111, 0.222_222, 0.333_333];
/// Values that mark where the geometries' times or own reals are stored.
const VALUES: [f64; 3] = [0.5, 1.5, 2.5];

/// What the three geometries of [`geometries`] carry beside positions.
#[derive(Debug, Clone, Copy)]
enum Carried {
    /// [`VALUES`] as times in ps and [`STEPS`] as steps.
    TimeAndStep,
    /// [`VALUES`] as the own real `angle` in degrees.
    Property,
}

/// Three one-atom geometries at [`X`] nm carrying `carried`.
fn geometries(carried: Carried) -> StructureSet {
    let topology = kekule_chem::smiles::read("O", &Default::default())
        .unwrap()
        .topology;
    let geometries = (0..3).map(|index| {
        let mut geometry =
            Geometry::new(Positions::from_nm([Point3::new(X[index], 0.0, 0.0)]).unwrap());
        match carried {
            Carried::TimeAndStep => {
                geometry
                    .set_time(Some(Time::from_ps(VALUES[index])))
                    .unwrap();
                geometry.set_step(Some(STEPS[index]));
            }
            Carried::Property => {
                geometry
                    .properties_mut()
                    .owner_mut()
                    .insert(
                        PropertyKey::new("angle").unwrap(),
                        PropertyValue::Real {
                            value: VALUES[index],
                            unit: PropertyUnit::Degree,
                        },
                    )
                    .unwrap();
            }
        }
        geometry
    });
    StructureSet::from_geometries(topology, geometries).unwrap()
}

fn find(bytes: &[u8], needle: &[u8]) -> usize {
    bytes
        .windows(needle.len())
        .position(|window| window == needle)
        .expect("the needle is in the encoding")
}

fn read(bytes: &[u8]) -> Result<NativeObject, FormatError> {
    native::read(bytes, NativeReadOptions::default())
}

/// `bytes` with `patch` at `offset`, resealed.
fn patched(bytes: &[u8], offset: usize, patch: &[u8]) -> Vec<u8> {
    let mut corrupted = bytes.to_vec();
    corrupted[offset..offset + patch.len()].copy_from_slice(patch);
    resealed(corrupted)
}

/// Asserts that `bytes` fail to read as an invalid value whose message
/// contains `message`.
fn assert_invalid(bytes: &[u8], message: &str, case: &str) {
    let error = read(bytes).unwrap_err();
    assert_eq!(error.format(), Format::Native, "{case}: {error}");
    assert_eq!(
        error.kind(),
        DiagnosticKind::InvalidValue,
        "{case}: {error}"
    );
    assert!(error.to_string().contains(message), "{case}: {error}");
}

#[test]
fn stored_geometry_times_values_and_positions_are_finite() {
    for (carried, message) in [
        (Carried::TimeAndStep, "The stored structure is not valid."),
        (Carried::Property, "A stored property value is not valid."),
    ] {
        let set = geometries(carried);
        let case = format!("{carried:?}");
        let case = case.as_str();
        let bytes = native::write(&set, NativeWriteOptions::default())
            .unwrap()
            .0;
        let value = find(&bytes, &VALUES[1].to_le_bytes());
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_invalid(&patched(&bytes, value, &bad.to_le_bytes()), message, case);
        }
        let position = find(&bytes, &X[1].to_le_bytes());
        assert_invalid(
            &patched(&bytes, position, &f64::NAN.to_le_bytes()),
            "positions are not valid",
            case,
        );
    }
}

/// Every prefix of `bytes` fails, and no single-byte corruption panics,
/// with or without a valid checksum.
fn sweep(bytes: &[u8]) {
    for len in 0..bytes.len() {
        let error = read(&bytes[..len]).unwrap_err();
        assert_eq!(error.format(), Format::Native);
    }
    for index in 0..bytes.len() {
        for flip in [0x01, 0x80, 0xFF] {
            let mut corrupted = bytes.to_vec();
            corrupted[index] ^= flip;
            assert!(
                read(&corrupted).is_err(),
                "corrupting byte {index} with {flip:#04x} went unnoticed"
            );
            let _ = read(&resealed(corrupted));
        }
    }
}

#[test]
fn every_truncation_and_corruption_of_a_structure_set_fails_cleanly() {
    for carried in [Carried::TimeAndStep, Carried::Property] {
        sweep(
            &native::write(&geometries(carried), NativeWriteOptions::default())
                .unwrap()
                .0,
        );
    }
}
