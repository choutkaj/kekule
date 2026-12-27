//! Rejection of hostile structure set files, kind 4: every stored order value
//! and tag is checked, and no truncation or corruption panics.

use super::provenance::{find, parts, provenance, read, resealed};
use crate::diagnostics::{DiagnosticKind, Format};
use crate::math::Point3;
use crate::native::{self, NativeSource, NativeWriteOptions};
use crate::structure::{
    Geometry, Order, Positions, StructureSet, StructureSetDescription, TimeAxis,
};
use crate::units::{Quantity, DEGREE, NANOMETER, PICOSECOND};

/// Steps that mark where the order is stored.
const STEPS: [u64; 3] = [
    0x1111_2222_3333_4444,
    0x1111_2222_3333_4445,
    0x1111_2222_3333_4446,
];
const X: [f64; 3] = [0.111_111, 0.222_222, 0.333_333];
/// Three one-atom geometries at [`X`] nm in `order`.
fn geometries(order: Order) -> StructureSet {
    let topology = crate::smiles::to_topology("O").unwrap();
    let geometries = X.map(|x| {
        Geometry::new(Positions::new(Quantity::new([Point3::new(x, 0.0, 0.0)], NANOMETER)).unwrap())
    });
    let mut set = StructureSet::from_geometries(topology, geometries).unwrap();
    set.set_order(Some(order)).unwrap();
    set
}

/// `bytes` with `patch` at `offset`, resealed.
fn patched(bytes: &[u8], offset: usize, patch: &[u8]) -> Vec<u8> {
    let mut corrupted = bytes.to_vec();
    corrupted[offset..offset + patch.len()].copy_from_slice(patch);
    resealed(corrupted)
}

/// `bytes` cut at `offset`, with the trailer, resealed.
fn cut(bytes: &[u8], offset: usize) -> Vec<u8> {
    let mut cut = bytes[..offset].to_vec();
    cut.extend_from_slice(&bytes[bytes.len() - 8..]);
    resealed(cut)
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

#[test]
fn sourced_structure_sets_store_their_geometries_and_one_provenance_each() {
    let (_, mut set) = parts();
    set.set_order(Some(Order::Step(STEPS[..2].to_vec())))
        .unwrap();
    assert_eq!(set.len(), 2);
    assert_eq!(set.order(), Some(&Order::Step(STEPS[..2].to_vec())));
    let provenances = vec![provenance(false), provenance(false)];
    let bytes = native::write(
        NativeSource::sourced_structure_set(&set, &provenances),
        NativeWriteOptions::default(),
    )
    .unwrap()
    .0;
    assert_eq!(bytes[8..12], 1u32.to_le_bytes(), "format version 1");
    assert_eq!(bytes[12], 4);
    let plain = native::write(&set, NativeWriteOptions::default())
        .unwrap()
        .0;
    assert_eq!(plain[12], 4);

    // An empty column table follows the two steps, the provenance flag ends
    // the set record, and the set chunk ends. The first geometry's chunk
    // follows, its positions first.
    let steps = find(&bytes, &STEPS[0].to_le_bytes());
    assert_eq!(bytes[steps + 8..steps + 16], STEPS[1].to_le_bytes());
    assert_eq!(bytes[steps + 16..steps + 20], 2u32.to_le_bytes(), "rows");
    assert_eq!(bytes[steps + 20..steps + 24], 0u32.to_le_bytes(), "columns");
    assert_eq!((bytes[steps + 24], plain[steps + 24]), (1, 0), "provenance");
    assert_eq!(bytes[steps + 25..steps + 29], 0u32.to_le_bytes(), "the end");
    let flag = steps + 24;
    assert_eq!(bytes[..flag], plain[..flag]);
    assert_eq!(
        bytes[flag + 1..plain.len() - 8],
        plain[flag + 1..plain.len() - 8]
    );
    let geometry = steps + 29;
    assert_eq!(&bytes[geometry..geometry + 4], b"GEOM");
    let first = set.get(0).unwrap().positions().values().value()[0];
    let stored = [first.x, first.y, first.z]
        .iter()
        .flat_map(|value| value.to_le_bytes())
        .collect::<Vec<_>>();
    assert_eq!(bytes[geometry + 8..geometry + 32], stored);
    // A description has no provenance.
    let error = read(&patched(&bytes, geometry, b"GEXT")).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue, "{error}");
    assert!(
        error
            .to_string()
            .contains("A structure set description states provenance."),
        "{error}"
    );
    // A plain set does not take provenance.
    let mut unflagged = bytes.clone();
    unflagged[flag] = 0;
    let error = read(&resealed(unflagged)).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Syntax, "{error}");

    // A record fewer or more than the geometries.
    let stored_provenance = &bytes[plain.len() - 8..bytes.len() - 8];
    let one = &stored_provenance[..stored_provenance.len() / 2];
    assert_eq!(one, &stored_provenance[one.len()..]);
    let short = cut(&bytes, bytes.len() - 8 - one.len());
    assert_eq!(read(&short).unwrap_err().format(), Format::Native);
    let mut extra = bytes[..bytes.len() - 8].to_vec();
    extra.extend_from_slice(one);
    extra.extend_from_slice(&bytes[bytes.len() - 8..]);
    assert_eq!(read(&resealed(extra)).unwrap_err().format(), Format::Native);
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

/// [`geometries`] in a step order of [`STEPS`], whose geometries 0 and 1
/// hold the owner value `replica` as `first` and `second`, past the set's
/// checks.
fn with_owner_values(
    first: crate::properties::PropertyValue,
    second: crate::properties::PropertyValue,
) -> StructureSet {
    let mut set = geometries(Order::Step(STEPS.to_vec()));
    let key = crate::properties::PropertyKey::new("replica").unwrap();
    let crate::structure::Storage::Memory(stored) = set.storage_mut() else {
        unreachable!("the set is in memory")
    };
    for (geometry, value) in stored.iter_mut().zip([first, second]) {
        geometry
            .properties_mut()
            .owner_mut()
            .insert(key.clone(), value)
            .unwrap();
    }
    set
}

#[test]
fn a_set_geometry_with_values_of_its_own_fails_to_read() {
    use crate::properties::PropertyValue;
    let set = with_owner_values(PropertyValue::Int(4), PropertyValue::Int(5));
    let bytes = native::write(&set, NativeWriteOptions::default())
        .unwrap()
        .0;
    assert_invalid(
        &bytes,
        "A geometry of the structure set has values of its own. The set's columns hold them.",
        "values of a geometry",
    );
}
