//! Reading and writing a structure file by its name.

use std::path::PathBuf;

use kekule_io::formats::StructureFormat;
use kekule_native::files::{read_structure, write_structure, StructureFileErrorKind};

use crate::support::fixture;

/// A fresh directory for one test's files.
fn scratch(test: &str) -> PathBuf {
    let directory = std::env::temp_dir().join(format!(
        "kekule-structure-files-{}-{test}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&directory);
    std::fs::create_dir_all(&directory).unwrap();
    directory
}

#[test]
fn structures_read_in_the_format_their_file_shows() {
    let entry = read_structure(fixture("mmcif/1CRN.cif")).unwrap();
    let text = std::fs::read_to_string(fixture("mmcif/1CRN.cif")).unwrap();
    assert_eq!(entry, kekule_io::mmcif::read(&text).unwrap());
    // Content decides when the name shows no format.
    let directory = scratch("content");
    let unnamed = directory.join("crambin");
    std::fs::write(&unnamed, &text).unwrap();
    assert_eq!(read_structure(&unnamed).unwrap(), entry);
}

#[test]
fn structures_write_in_the_format_their_name_names_and_read_back() {
    let structure = read_structure(fixture("mmcif/1CRN.cif")).unwrap();
    let directory = scratch("round-trip");
    for name in [
        "crambin.pdb",
        "crambin.cif",
        "crambin.xyz",
        "crambin.kekule",
    ] {
        let path = directory.join(name);
        write_structure(&path, &structure).unwrap_or_else(|error| panic!("{name}: {error}"));
        let back = read_structure(&path).unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(back.atom_count(), structure.atom_count(), "{name}");
    }
    let native = read_structure(directory.join("crambin.kekule")).unwrap();
    assert_eq!(native, structure);
}

#[test]
fn files_without_a_structure_fail_with_their_reason() {
    let directory = scratch("failures");
    let missing = read_structure(directory.join("absent.pdb")).unwrap_err();
    assert_eq!(missing.kind(), StructureFileErrorKind::Io);
    assert!(std::error::Error::source(&missing).is_some());

    let notes = directory.join("notes.txt");
    std::fs::write(&notes, "Hello, world.").unwrap();
    let unknown = read_structure(&notes).unwrap_err();
    assert_eq!(unknown.kind(), StructureFileErrorKind::UnknownFormat);
    assert!(unknown.to_string().contains("notes.txt"), "{unknown}");

    let smiles = directory.join("ethanol.smi");
    std::fs::write(&smiles, "CCO ethanol\n").unwrap();
    assert_eq!(
        read_structure(&smiles).unwrap_err().kind(),
        StructureFileErrorKind::Unsupported(StructureFormat::Smiles)
    );

    let broken = directory.join("broken.pdb");
    std::fs::write(&broken, "ATOM      1  N\n").unwrap();
    let error = read_structure(&broken).unwrap_err();
    assert_eq!(
        error.kind(),
        StructureFileErrorKind::Format(StructureFormat::Pdb)
    );
    assert!(error.format_error().is_some());

    let structure = read_structure(fixture("mmcif/1CRN.cif")).unwrap();
    let nowhere = directory.join("crambin.txt");
    assert_eq!(
        write_structure(&nowhere, &structure).unwrap_err().kind(),
        StructureFileErrorKind::UnknownFormat
    );
    assert!(!nowhere.exists());
}
