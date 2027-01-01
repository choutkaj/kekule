//! Provenance in the native format.

use kekule_core::diagnostics::{DiagnosticKind, Format};
use kekule_core::math::{Matrix3, Vector3};
use kekule_core::structure::StructureSet;
use kekule_io::provenance::{SourcedStructureSet, StructureProvenance};
use kekule_native::native;
use kekule_native::native::NativeSource;

use crate::support::provenance::{newest_generation, parts, provenance};

/// The x coordinate of each atom of each geometry of `set`, in Å.
fn x_angstroms(set: &StructureSet) -> Vec<Vec<f64>> {
    set.iter()
        .map(|geometry| {
            geometry
                .positions()
                .values()
                .iter()
                .map(|position| position.x * 10.0)
                .collect()
        })
        .collect()
}

pub(super) fn read(
    bytes: &[u8],
) -> Result<kekule_native::native::NativeObject, kekule_core::diagnostics::FormatError> {
    native::read(bytes)
}

#[test]
fn every_provenance_field_round_trips() {
    let (structure, set) = parts();
    // Model 1 has its two waters at x = 0 and 3 Å, model 2 at 0.1 and 3.1 Å,
    // all at y = z = 0.
    assert_eq!(set.len(), 2);
    assert_eq!(set.topology().atom_count(), 2);
    assert!(set
        .iter()
        .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
    for (actual, expected) in x_angstroms(&set).iter().zip([[0.0, 3.0], [0.1, 3.1]]) {
        for (actual, expected) in actual.iter().zip(expected) {
            assert!((actual - expected).abs() <= 1e-12, "{actual} != {expected}");
        }
    }
    assert!(set.iter().all(|geometry| geometry
        .positions()
        .values()
        .iter()
        .all(|position| position.y == 0.0 && position.z == 0.0)));
    let provenance = provenance(false);
    let bytes = native::write(NativeSource::sourced_structure(&structure, &provenance))
        .unwrap()
        .0;
    let decoded = read(&bytes).unwrap().into_sourced_structure().unwrap();
    assert_eq!(decoded.provenance(), &provenance);
    assert_eq!(decoded.structure().positions(), structure.positions());
    let again = native::write(&decoded).unwrap().0;
    assert!(
        again == bytes,
        "re-encoding decoded provenance changed its bytes"
    );
    let provenances = vec![provenance, self::provenance(true)];
    let bytes = native::write(NativeSource::sourced_structure_set(&set, &provenances))
        .unwrap()
        .0;
    assert_eq!(bytes[12], 3, "a structure set");
    let decoded = read(&bytes).unwrap().into_sourced_structure_set().unwrap();
    assert_eq!(decoded.provenance(), provenances.as_slice());
    let decoded_set = decoded.structure_set();
    assert_eq!(decoded_set.len(), 2);
    assert_eq!(decoded_set.topology(), set.topology());
    assert_eq!(decoded_set.properties(), set.properties());
    for (decoded, original) in decoded_set.iter().zip(set.iter()) {
        assert_eq!(decoded.geometry(), original.geometry());
        assert_eq!(
            (decoded.time(), decoded.step()),
            (original.time(), original.step())
        );
    }
    let again = native::write(&decoded).unwrap().0;
    assert!(
        again == bytes,
        "re-encoding decoded provenance changed its bytes"
    );
}

/// CRC-32 (IEEE), the native trailer's checksum.
fn crc32(bytes: &[u8]) -> u32 {
    let mut crc = u32::MAX;
    for &byte in bytes {
        crc ^= u32::from(byte);
        for _ in 0..8 {
            crc = if crc & 1 == 1 {
                (crc >> 1) ^ 0xEDB8_8320
            } else {
                crc >> 1
            };
        }
    }
    !crc
}

/// `bytes` with its checksum recomputed, so that only the decoder's
/// validation can reject a corruption.
pub(super) fn resealed(mut bytes: Vec<u8>) -> Vec<u8> {
    let end = bytes.len() - 4;
    let crc = crc32(&bytes[..end]);
    bytes[end..].copy_from_slice(&crc.to_le_bytes());
    bytes
}

pub(super) fn find(bytes: &[u8], needle: &[u8]) -> usize {
    bytes
        .windows(needle.len())
        .position(|window| window == needle)
        .expect("the needle is in the encoding")
}

#[test]
fn decoded_assembly_operations_are_rigid() {
    let (structure, _) = parts();
    let mut provenance = provenance(false);
    // A mirror, as no reader would have read it.
    provenance.assemblies[0].generators[0].operations[1].rotation = Matrix3::from_columns(
        Vector3::new(-1.0, 0.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
    );
    let bytes = native::write(NativeSource::sourced_structure(&structure, &provenance))
        .unwrap()
        .0;
    let error = read(&bytes).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue, "{error}");
    assert!(
        error
            .to_string()
            .contains("Assembly operation \"2-61\" is not a rotation and a translation."),
        "{error}"
    );
}

#[test]
fn corrupt_provenance_fails_cleanly() {
    let (structure, _) = parts();
    let provenance = provenance(true);
    let plain = native::write(&structure).unwrap().0;
    let bytes = native::write(NativeSource::sourced_structure(&structure, &provenance))
        .unwrap()
        .0;
    // The provenance's chunk follows the structure's, before the end marker.
    let start = plain.len() - 8;
    assert_eq!((plain[12], bytes[12]), (2, 2));
    assert_eq!(bytes[..start], plain[..start]);
    assert_eq!(&bytes[start..start + 4], b"PROV");

    for len in start..bytes.len() {
        let error = read(&bytes[..len]).unwrap_err();
        assert_eq!(error.format(), Format::Native);
    }
    for index in start..bytes.len() - 8 {
        for flip in [0x01, 0xFF] {
            let mut corrupted = bytes.clone();
            corrupted[index] ^= flip;
            // Any outcome but a panic: a flipped byte inside a string still
            // decodes.
            let _ = read(&resealed(corrupted));
        }
    }

    let cases = [
        // The block name's length, after the tag and the block length,
        // marks an absent string.
        (
            start + 8,
            u32::MAX.to_le_bytes().to_vec(),
            "A required string is absent.",
        ),
        // The width of the author component identifiers' indices, after
        // their table of "WAT".
        (
            find(&bytes, b"WAT") + 3,
            vec![3],
            "The integer width 3 is not 1, 2, 4, or 8 bytes.",
        ),
        // The author component identifier index of the first atom.
        (
            find(&bytes, b"WAT") + 4,
            vec![5],
            "The string index 5 is out of range.",
        ),
    ];
    for (offset, patch, message) in cases {
        let mut corrupted = bytes.clone();
        corrupted[offset..offset + patch.len()].copy_from_slice(&patch);
        let error = read(&resealed(corrupted)).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::InvalidValue, "{error}");
        assert!(error.to_string().contains(message), "{error}");
    }
}

#[test]
fn trailing_bytes_of_an_entry_are_skipped() {
    let (structure, _) = parts();
    let provenance = provenance(true);
    let bytes = native::write(NativeSource::sourced_structure(&structure, &provenance))
        .unwrap()
        .0;
    // An assembly's entry is its length, then its identifier "1", then its
    // details, each string after its length.
    let entry = find(&bytes, b"complete icosahedral") - 4 - 5;
    let length = u32::from_le_bytes(bytes[entry - 4..entry].try_into().unwrap()) as usize;
    // Three more bytes in the entry, the block, and the chunk.
    let mut longer = bytes[..entry + length].to_vec();
    longer.extend_from_slice(b"new");
    longer.extend_from_slice(&bytes[entry + length..]);
    longer[entry - 4..entry].copy_from_slice(&(length as u32 + 3).to_le_bytes());
    let start = find(&bytes, b"PROV") + 4;
    let block = u32::from_le_bytes(bytes[start..start + 4].try_into().unwrap());
    longer[start..start + 4].copy_from_slice(&(block + 3).to_le_bytes());
    let decoded = read(&resealed(longer))
        .unwrap()
        .into_sourced_structure()
        .unwrap();
    assert_eq!(decoded.provenance(), &provenance);
}

#[test]
fn sourced_structure_sets_need_one_provenance_per_geometry() {
    let (_, set) = parts();
    let provenances = vec![provenance(false)];
    let error = native::write(NativeSource::sourced_structure_set(&set, &provenances)).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert_eq!(
        error.to_string(),
        "Cannot write the native output. The structure set has 2 geometries and 1 provenance \
         record. Give one record per geometry."
    );
    let sourced = SourcedStructureSet {
        set,
        provenance: Vec::new(),
    };
    assert!(native::write(&sourced).is_err());
}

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
    let bytes = native::write(NativeSource::sourced_structure_set(&set, &provenances))
        .unwrap()
        .0;
    assert_eq!(bytes[8..12], 3u32.to_le_bytes(), "format version 3");
    assert_eq!(bytes[12], 3);
    let plain = native::write(&set).unwrap().0;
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

/// The provenance of the fixture `sourced_structure_every_code`: that of
/// `provenance(false)` with a source order past one byte.
fn every_code_provenance() -> StructureProvenance {
    let mut provenance = provenance(false);
    if let Some(atom) = &mut provenance.atoms[0] {
        atom.source_order = 300;
    }
    provenance
}

const EVERY_CODE: &str = "sourced_structure_every_code";

/// Writes the fixture `sourced_structure_every_code` into the newest
/// generation, and the same file as a seed of the `native` fuzz target.
#[test]
#[ignore = "records a file of the newest fixture generation"]
fn record_every_code() {
    let directory = newest_generation();
    assert!(
        !directory.join("RELEASED").is_file(),
        "a released generation is frozen; record native_versions first"
    );
    let (structure, _) = parts();
    let provenance = every_code_provenance();
    let bytes = native::write(NativeSource::sourced_structure(&structure, &provenance))
        .unwrap()
        .0;
    let generation = directory.file_name().unwrap().to_str().unwrap().to_owned();
    let seeds =
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../fuzz/corpus/native");
    for path in [
        directory.join(format!("{EVERY_CODE}.kekule")),
        seeds.join(format!("{generation}_{EVERY_CODE}.kekule")),
    ] {
        std::fs::write(path, &bytes).unwrap();
    }
}

#[test]
fn every_code_reads_from_its_file() {
    let path = newest_generation().join(format!("{EVERY_CODE}.kekule"));
    let bytes = std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    let decoded = read(&bytes).unwrap().into_sourced_structure().unwrap();
    assert_eq!(decoded.provenance(), &every_code_provenance());
    assert_eq!(decoded.structure().positions(), parts().0.positions());
}
