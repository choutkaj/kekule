//! Native serialization acceptance: every curated benchmark input that Kekule
//! interprets round-trips through the native format exactly.
//!
//! Small molecules (Molfile, SDF, SMILES) and macromolecular entries (mmCIF,
//! as structures and, for several coordinate models, structure sets)
//! are checked for topology equality, a fresh layout, properties,
//! classifications, perception (not stored, and derived again equal), and
//! bitwise-identical coordinates. Inputs Kekule does not interpret are the
//! benchmark's business, not this test's, and are skipped.

use std::io::Read;
use std::path::{Path, PathBuf};

use kekule::math::Point3;
use kekule::native::{self, NativeObject, NativeReadOptions, NativeSource, NativeWriteOptions};
use kekule::perception::Perception;
use kekule::structure::{Structure, StructureSet};
use kekule::topology::Topology;
use kekule::{mmcif, molfile, sdf, smiles};

fn dataset(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../datasets")
        .join(name)
        .join("curated")
}

fn files(root: &Path) -> Vec<PathBuf> {
    let mut found = Vec::new();
    let mut pending = vec![root.to_path_buf()];
    while let Some(directory) = pending.pop() {
        for entry in std::fs::read_dir(&directory).expect("readable dataset directory") {
            let path = entry.expect("dataset entry").path();
            if path.is_dir() {
                pending.push(path);
            } else {
                found.push(path);
            }
        }
    }
    found.sort();
    found
}

/// Encodes, decodes, and checks that the decoded object encodes to the same
/// bytes.
fn round_trip<'a>(source: impl Into<NativeSource<'a>>) -> NativeObject {
    let bytes = native::write(source, NativeWriteOptions::default())
        .expect("encodes")
        .0;
    let decoded = native::read(bytes.as_slice(), NativeReadOptions::default()).expect("decodes");
    let again = match &decoded {
        NativeObject::Topology(value) => {
            native::write(value.as_ref(), NativeWriteOptions::default())
        }
        NativeObject::Structure(value) => {
            native::write(value.as_ref(), NativeWriteOptions::default())
        }
        NativeObject::StructureSet(value) => {
            native::write(value.as_ref(), NativeWriteOptions::default())
        }
        other => panic!("unexpected {:?}", other.kind()),
    }
    .expect("re-encodes")
    .0;
    assert!(again == bytes, "re-encoding changed the bytes");
    decoded
}

/// The format stores no perception: the decoded topology has none, and
/// perceiving it again gives the source's.
fn assert_same_perception(decoded: &Topology, source: &Topology) {
    assert_eq!(decoded.perception(), &Perception::default());
    if source.perception() != &Perception::default() {
        let perceived = decoded.perceived().expect("the source was perceived");
        assert_eq!(perceived.perception(), source.perception());
    }
}

fn assert_same_topology(decoded: &Topology, source: &Topology) {
    assert_eq!(decoded, source);
    assert!(!decoded.shares_layout(source));
    assert_eq!(decoded.properties(), source.properties());
    assert_same_perception(decoded, source);
    assert_eq!(decoded.molecule_count(), source.molecule_count());
    for (left, right) in decoded.molecules().zip(source.molecules()) {
        assert_eq!(left.class(), right.class());
    }
    assert_eq!(decoded.residue_count(), source.residue_count());
    for (left, right) in decoded.residues().zip(source.residues()) {
        assert_eq!(left.class(), right.class());
        assert_eq!(
            (left.name(), left.author_seq_id(), left.insertion_code()),
            (right.name(), right.author_seq_id(), right.insertion_code())
        );
        assert_eq!(left.chain().author_id(), right.chain().author_id());
    }
}

fn coordinate_bits(points: &[Point3]) -> Vec<[u64; 3]> {
    points
        .iter()
        .map(|point| [point.x.to_bits(), point.y.to_bits(), point.z.to_bits()])
        .collect()
}

fn assert_same_structure(decoded: &Structure, source: &Structure) {
    assert_same_topology(decoded.topology(), source.topology());
    assert_eq!(
        coordinate_bits(decoded.positions().values()),
        coordinate_bits(source.positions().values())
    );
    assert_eq!(decoded.cell(), source.cell());
    assert_eq!(decoded.occupancies(), source.occupancies());
    assert_eq!(decoded.b_factors(), source.b_factors());
    assert_eq!(decoded.properties(), source.properties());
}

fn assert_same_structure_set(decoded: &StructureSet, source: &StructureSet) {
    assert_same_topology(decoded.topology(), source.topology());
    assert_eq!(decoded.len(), source.len());
    assert_eq!(decoded.properties(), source.properties());
    for (left, right) in decoded.iter().zip(source.iter()) {
        assert_eq!(left.payload(), right.payload());
        assert_eq!(
            coordinate_bits(left.payload().positions().values()),
            coordinate_bits(right.payload().positions().values())
        );
    }
}

/// Checks a structure with and without perception, so perception is checked
/// to be left out and derived again wherever Kekule can perceive the input.
fn check_structure(mut structure: Structure) {
    let decoded = round_trip(&structure)
        .into_structure()
        .expect("a structure");
    assert_same_structure(&decoded, &structure);
    if structure.perceive().is_ok() {
        let decoded = round_trip(&structure)
            .into_structure()
            .expect("a structure");
        assert_same_structure(&decoded, &structure);
    }
}

#[test]
fn curated_small_molecules_round_trip_exactly() {
    let mut checked = 0;
    for path in files(&dataset("small")) {
        let Some(extension) = path.extension().and_then(|extension| extension.to_str()) else {
            continue;
        };
        let Ok(text) = std::fs::read_to_string(&path) else {
            continue;
        };
        match extension {
            // ChEMBL Molfiles carry SDF data fields without a final record
            // delimiter, so both read as SDF records; an input that still does
            // not falls back to the Molfile reader.
            "mol" | "sdf" => {
                let mut record_text = text.clone();
                if !text.trim_end().ends_with("$$$$") {
                    record_text.push_str(
                        "
$$$$
",
                    );
                }
                if let Ok(document) = sdf::parse_str(&record_text, Default::default()) {
                    for record in document.records() {
                        if let Ok(interpretation) = record.interpret(Default::default()) {
                            check_structure(interpretation.structure().clone());
                            checked += 1;
                        }
                    }
                } else if let Ok(interpretation) = molfile::parse_str(&text, Default::default())
                    .and_then(|document| document.interpret(Default::default()))
                {
                    check_structure(interpretation.into_structure());
                    checked += 1;
                }
            }
            "smi" => {
                let line = text.lines().next().unwrap_or_default();
                let Ok(mut topology) =
                    smiles::to_topology(line.split_whitespace().next().unwrap_or(""))
                else {
                    continue;
                };
                let _ = topology.perceive();
                let decoded = round_trip(&topology).into_topology().expect("a topology");
                assert_same_topology(&decoded, &topology);
                checked += 1;
            }
            _ => {}
        }
    }
    assert!(
        checked > 600,
        "only {checked} small-molecule inputs were checked"
    );
}

#[test]
fn curated_biomolecules_round_trip_exactly() {
    let mut checked = 0;
    for path in files(&dataset("bio")) {
        if !path.to_string_lossy().ends_with(".cif.gz") {
            continue;
        }
        let mut text = String::new();
        flate2::read::GzDecoder::new(std::fs::File::open(&path).expect("dataset file"))
            .read_to_string(&mut text)
            .expect("gzip mmCIF");
        let Ok(document) = mmcif::parse_str(&text, Default::default()) else {
            continue;
        };
        if let Ok(interpretation) = document.interpret(Default::default()) {
            check_structure(interpretation.into_structure());
            checked += 1;
        }
        if let Ok(interpretation) = document.interpret_structure_set(Default::default()) {
            let set = interpretation.into_structure_set();
            if set.len() > 1 {
                let decoded = round_trip(&set)
                    .into_structure_set()
                    .expect("a structure set");
                assert_same_structure_set(&decoded, &set);
            }
        }
    }
    assert!(
        checked >= 15,
        "only {checked} macromolecular entries were checked"
    );
}
