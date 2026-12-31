//! Rejection of hostile structure set files, kind 3: stored provenance is
//! checked.

use super::provenance::{find, parts, provenance, read, resealed};
use crate::native::{self, NativeSource, NativeWriteOptions};
use kekule_core::diagnostics::{DiagnosticKind, Format};

/// Steps that mark where the geometries' steps are stored.
const STEPS: [u64; 2] = [0x1111_2222_3333_4444, 0x1111_2222_3333_4445];

/// `bytes` cut at `offset`, with the trailer, resealed.
fn cut(bytes: &[u8], offset: usize) -> Vec<u8> {
    let mut cut = bytes[..offset].to_vec();
    cut.extend_from_slice(&bytes[bytes.len() - 8..]);
    resealed(cut)
}

#[test]
fn sourced_structure_sets_store_their_geometries_and_one_provenance_each() {
    let (_, mut set) = parts();
    assert_eq!(set.len(), 2);
    for (index, step) in STEPS.into_iter().enumerate() {
        set.get_mut(index).unwrap().set_step(Some(step));
    }
    let provenances = vec![provenance(false), provenance(false)];
    let bytes = native::write(
        NativeSource::sourced_structure_set(&set, &provenances),
        NativeWriteOptions::default(),
    )
    .unwrap()
    .0;
    assert_eq!(bytes[8..12], 3u32.to_le_bytes(), "format version 3");
    assert_eq!(bytes[12], 3);
    let plain = native::write(&set, NativeWriteOptions::default())
        .unwrap()
        .0;
    assert_eq!(plain[12], 3);

    // The set record holds no owner values, the two geometries, and the
    // provenance flag, and the set chunk ends. The first geometry's chunk
    // follows, its positions first.
    let record = find(&bytes, b"SSET") + 8;
    assert_eq!(bytes[record - 4..record], 9u32.to_le_bytes(), "the block");
    assert_eq!(
        bytes[record..record + 4],
        0u32.to_le_bytes(),
        "owner values"
    );
    assert_eq!(
        bytes[record + 4..record + 8],
        2u32.to_le_bytes(),
        "geometries"
    );
    assert_eq!((bytes[record + 8], plain[record + 8]), (1, 0), "provenance");
    assert_eq!(
        bytes[record + 9..record + 13],
        0u32.to_le_bytes(),
        "the end"
    );
    let flag = record + 8;
    assert_eq!(bytes[..flag], plain[..flag]);
    assert_eq!(
        bytes[flag + 1..plain.len() - 8],
        plain[flag + 1..plain.len() - 8]
    );
    let geometry = record + 13;
    assert_eq!(&bytes[geometry..geometry + 4], b"GEOM");
    let first = set.get(0).unwrap().positions().values()[0];
    let stored = [first.x, first.y, first.z]
        .iter()
        .flat_map(|value| value.to_le_bytes())
        .collect::<Vec<_>>();
    assert_eq!(bytes[geometry + 8..geometry + 32], stored);
    // Each geometry's step follows its absent time, and ends its record
    // without a cell origin.
    for step in STEPS {
        let at = find(&bytes, &step.to_le_bytes());
        assert_eq!(bytes[at - 2..at], [0, 1], "no time, then a step");
        assert_eq!(bytes[at + 8..at + 12], 0u32.to_le_bytes(), "the end");
    }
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
