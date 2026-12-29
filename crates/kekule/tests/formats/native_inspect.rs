//! Inspection of native files: header, chunks, and checksum, also of files
//! the reader refuses.

use std::path::PathBuf;

use kekule::diagnostics::DiagnosticKind;
use kekule::native::{
    self, NativeInspection, NativeInspectionEnd, NativeKind, NativeReadOptions, NativeSource,
    NativeWriteOptions, NATIVE_FILE_EXTENSION, NATIVE_FORMAT_VERSION,
};
use kekule::smiles;
use kekule::structure::StructureSet;

use super::native_versions::{directory, generations, newest, resealed};

fn path(name: &str) -> PathBuf {
    directory(newest()).join(format!("{name}.{NATIVE_FILE_EXTENSION}"))
}

fn bytes(name: &str) -> Vec<u8> {
    std::fs::read(path(name)).unwrap()
}

fn inspected(bytes: &[u8]) -> NativeInspection {
    native::inspect(bytes).unwrap()
}

fn tags(inspection: &NativeInspection) -> Vec<String> {
    inspection
        .chunks()
        .iter()
        .map(|chunk| chunk.name())
        .collect()
}

#[test]
fn every_fixture_the_reader_reads_inspects_intact_as_its_kind() {
    let mut inspected_files = 0;
    let files = generations().into_iter().flat_map(|generation| {
        std::fs::read_dir(directory(generation))
            .unwrap()
            .map(move |entry| (generation, entry.unwrap().path()))
    });
    for (generation, path) in files {
        if path
            .extension()
            .is_none_or(|extension| extension != NATIVE_FILE_EXTENSION)
        {
            continue;
        }
        let bytes = std::fs::read(&path).unwrap();
        let Ok(object) = native::read(bytes.as_slice(), NativeReadOptions::default()) else {
            continue;
        };
        let inspection = inspected(&bytes);
        let label = path.display();
        assert!(inspection.is_intact(), "{label}: {inspection}");
        assert_eq!(inspection.version(), generation.0, "{label}");
        let stated = match object.kind() {
            NativeKind::SourcedStructure => NativeKind::Structure,
            NativeKind::SourcedStructureSet => NativeKind::StructureSet,
            kind => kind,
        };
        assert_eq!(inspection.kind(), Some(stated), "{label}");
        assert_eq!(inspection.bytes(), bytes.len() as u64, "{label}");
        let unknown_expected = label.to_string().contains("unknown_ancillary");
        assert_eq!(
            inspection.chunks().iter().any(|chunk| !chunk.is_known()),
            unknown_expected,
            "{label}"
        );
        inspected_files += 1;
    }
    // Every readable fixture of the newest generation, at least.
    assert!(inspected_files >= 18, "{inspected_files} files inspected");
}

#[test]
fn a_sourced_set_of_no_geometries_is_a_structure_set_by_its_header() {
    let topology = smiles::to_topology("O").unwrap();
    let set = StructureSet::from_geometries(topology, Vec::new()).unwrap();
    let written = native::write(
        NativeSource::sourced_structure_set(&set, &[]),
        NativeWriteOptions::default(),
    )
    .unwrap()
    .0;
    let read = native::read(written.as_slice(), NativeReadOptions::default()).unwrap();
    assert_eq!(read.kind(), NativeKind::SourcedStructureSet);
    let inspection = inspected(&written);
    assert_eq!(inspection.kind(), Some(NativeKind::StructureSet));
    assert!(!tags(&inspection).contains(&"PROV".to_owned()));
}

#[test]
fn chunk_summaries_count_every_chunk_of_a_tag() {
    let bytes = bytes("structure_set");
    let inspection = inspected(&bytes);
    let set = native::read(bytes.as_slice(), NativeReadOptions::default())
        .unwrap()
        .into_structure_set()
        .unwrap();
    let geometries = inspection
        .chunks()
        .iter()
        .find(|chunk| chunk.tag() == *b"GEOM")
        .unwrap();
    assert_eq!(geometries.count(), set.len() as u64);
    assert!(geometries.is_critical());
    assert!(geometries.payload_bytes() > 0);
    let tags = tags(&inspection);
    assert_eq!(tags.iter().filter(|tag| *tag == "GEOM").count(), 1);
    let first = |tag: &str| {
        inspection
            .chunks()
            .iter()
            .find(|chunk| chunk.name() == tag)
            .unwrap()
            .first_offset()
    };
    assert_eq!(first("MOLE"), 13, "the first chunk follows the header");
    assert!(first("MOLE") < first("TOPO") && first("TOPO") < first("SSET"));
}

#[test]
fn unknown_chunks_are_listed_with_their_class() {
    let inspection = inspected(&bytes("unknown_critical_chunk"));
    assert!(inspection.is_intact());
    let unknown = inspection
        .chunks()
        .iter()
        .find(|chunk| !chunk.is_known())
        .unwrap();
    assert!(unknown.is_critical());
    assert!(
        inspection.to_string().contains("critical, unknown"),
        "{inspection}"
    );

    let inspection = inspected(&bytes("unknown_ancillary_chunks"));
    assert!(inspection.is_intact());
    assert!(inspection
        .chunks()
        .iter()
        .any(|chunk| !chunk.is_known() && !chunk.is_critical()));
}

#[test]
fn a_newer_version_and_an_unknown_kind_are_inspected() {
    let mut newer = bytes("molecule");
    newer[8..12].copy_from_slice(&(NATIVE_FORMAT_VERSION + 1).to_le_bytes());
    newer[12] = 200;
    let newer = resealed(newer);
    assert!(native::read(newer.as_slice(), NativeReadOptions::default()).is_err());
    let inspection = inspected(&newer);
    assert!(inspection.is_intact());
    assert_eq!(inspection.version(), NATIVE_FORMAT_VERSION + 1);
    assert_eq!(inspection.kind_code(), 200);
    assert_eq!(inspection.kind(), None);
    assert!(
        inspection.to_string().contains("an unknown kind 200"),
        "{inspection}"
    );
}

#[test]
fn a_changed_byte_is_a_checksum_mismatch() {
    let mut damaged = bytes("molecule");
    let middle = damaged.len() / 2;
    damaged[middle] ^= 0x01;
    let inspection = inspected(&damaged);
    assert!(!inspection.is_intact());
    assert!(matches!(
        inspection.end(),
        NativeInspectionEnd::ChecksumMismatch { stored, computed } if stored != computed
    ));
    assert!(
        inspection.to_string().contains("does not match"),
        "{inspection}"
    );
}

#[test]
fn truncated_input_lists_the_chunks_before_the_damage() {
    let whole = bytes("structure");
    let cut = &whole[..whole.len() - 10];
    let inspection = inspected(cut);
    let NativeInspectionEnd::Damaged { offset, message } = inspection.end() else {
        panic!("{inspection}");
    };
    assert!(*offset < cut.len() as u64);
    assert_eq!(*offset, inspection.bytes());
    assert_eq!(message, "The input ends before its end marker.");
    assert_eq!(inspection.kind(), Some(NativeKind::Structure));
    assert!(tags(&inspection).contains(&"TOPO".to_owned()));
}

#[test]
fn a_tag_that_is_not_letters_is_damage_at_its_offset() {
    let mut damaged = bytes("molecule");
    damaged[13] = b'1';
    let inspection = inspected(&damaged);
    assert_eq!(
        inspection.end(),
        &NativeInspectionEnd::Damaged {
            offset: 13,
            message: "A chunk tag is not four ASCII letters.".into(),
        }
    );
    assert!(inspection.chunks().is_empty());
}

#[test]
fn input_not_in_the_format_is_refused() {
    let error = native::inspect(bytes("pre_release").as_slice()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert_eq!(
        error.format_detail::<kekule::native::NativeReadErrorKind>(),
        Some(&kekule::native::NativeReadErrorKind::PreRelease)
    );

    let error = native::inspect(b"data_1ake\n_entry.id 1AKE\n".as_slice()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Syntax);
    assert_eq!(
        error.format_detail::<kekule::native::NativeReadErrorKind>(),
        Some(&kekule::native::NativeReadErrorKind::Magic)
    );

    let error = native::inspect(&bytes("molecule")[..10]).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Syntax);
    assert!(
        error.to_string().ends_with("The input ends early."),
        "{error}"
    );
}

#[test]
fn the_display_names_the_header_chunks_and_checksum() {
    let text = inspected(&bytes("structure")).to_string();
    let lines = text.lines().collect::<Vec<_>>();
    assert!(
        lines[0].starts_with("Kekule native format version 1, a structure (kind 3), "),
        "{text}"
    );
    assert!(
        lines.iter().any(|line| line.starts_with("TOPO  critical ")),
        "{text}"
    );
    assert!(
        lines.iter().any(|line| line.starts_with("MOLE  critical ")),
        "{text}"
    );
    let last = lines.last().unwrap();
    assert!(
        last.starts_with("The checksum ") && last.ends_with(" matches."),
        "{text}"
    );
}

#[test]
fn inspection_reads_exactly_one_object() {
    let one = bytes("molecule");
    let mut two = one.clone();
    two.extend_from_slice(&bytes("topology"));
    let mut reader = two.as_slice();
    let first = native::inspect(&mut reader).unwrap();
    assert_eq!(first.bytes(), one.len() as u64);
    let second = native::inspect(&mut reader).unwrap();
    assert_eq!(second.kind(), Some(NativeKind::Topology));
    assert!(reader.is_empty());
}
