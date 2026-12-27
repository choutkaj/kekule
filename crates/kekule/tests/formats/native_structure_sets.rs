//! Rejection of hostile structure set files, kind 4: every stored order value
//! is checked, and no truncation or corruption panics.

use kekule::diagnostics::{DiagnosticKind, Format, FormatError};
use kekule::math::Point3;
use kekule::native::{self, NativeObject, NativeReadOptions, NativeWriteOptions};
use kekule::structure::{
    Geometry, Order, Positions, StructureSet, StructureSetDescription, TimeAxis,
};
use kekule::units::{Quantity, DEGREE, NANOMETER, PICOSECOND};

use super::native_versions::resealed;

/// Steps that mark where the order is stored.
const STEPS: [u64; 3] = [
    0x1111_2222_3333_4444,
    0x1111_2222_3333_4445,
    0x1111_2222_3333_4446,
];
const X: [f64; 3] = [0.111_111, 0.222_222, 0.333_333];
/// Three one-atom geometries at [`X`] nm in `order`.
fn geometries(order: Order) -> StructureSet {
    let topology = kekule::smiles::to_topology("O").unwrap();
    let geometries = X.map(|x| {
        Geometry::new(Positions::new(Quantity::new([Point3::new(x, 0.0, 0.0)], NANOMETER)).unwrap())
    });
    let mut set = StructureSet::from_geometries(topology, geometries).unwrap();
    set.set_order(Some(order)).unwrap();
    set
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
fn stored_order_values_and_positions_are_finite() {
    let times = [0.5, 1.5, 2.5];
    let timed = geometries(Order::Time(
        TimeAxis::new(Some(Quantity::new(times.to_vec(), PICOSECOND)), None).unwrap(),
    ));
    let scan = geometries(Order::Coordinate {
        unit: DEGREE,
        values: times.to_vec(),
    });
    for (set, case) in [(timed, "time"), (scan, "coordinate")] {
        let bytes = native::write(&set, NativeWriteOptions::default())
            .unwrap()
            .0;
        let value = find(&bytes, &times[1].to_le_bytes());
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_invalid(
                &patched(&bytes, value, &bad.to_le_bytes()),
                "The stored structure is not valid.",
                case,
            );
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
    let set = geometries(Order::Step(STEPS.to_vec()));
    sweep(
        &native::write(&set, NativeWriteOptions::default())
            .unwrap()
            .0,
    );
    sweep(
        &native::write(
            &StructureSetDescription::of(&set),
            NativeWriteOptions::default(),
        )
        .unwrap()
        .0,
    );
}
