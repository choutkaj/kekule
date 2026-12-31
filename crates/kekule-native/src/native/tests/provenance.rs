//! Native round trips of provenance that holds every variant of every field,
//! and rejection of corrupt provenance.

use crate::native::{self, NativeReadOptions, NativeSource, NativeWriteOptions};
use kekule_core::crystal::{Crystal, SpaceGroup, SymmetryCopy, SymmetryOperation};
use kekule_core::diagnostics::{DiagnosticKind, Format};
use kekule_core::math::{Matrix3, PeriodicCell, Point3, Vector3};
use kekule_core::structure::{Structure, StructureSet};
use kekule_core::topology::{AtomIndex, ChainIndex, ResidueIndex};
use kekule_io::assembly::{Assembly, AssemblyGenerator, AssemblyOperation};
use kekule_io::provenance::{
    AtomProvenance, EntityKind, EntityMonomer, EntityPolymerType, PolymerEntity,
    PolymerEntityInstance, SequencePosition, SequenceSource, SourcedStructureSet,
    StructureProvenance, SymmetryLink,
};
use kekule_io::sequence::{CodeOrigin, ResidueCode};

const MODELS: &str = "data_demo
loop_
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
O O HOH A 1 0.0 0.0 0.0 1
O O HOH B 2 3.0 0.0 0.0 1
O O HOH A 1 0.1 0.0 0.0 2
O O HOH B 2 3.1 0.0 0.0 2
";

fn atom(index: u32) -> AtomIndex {
    AtomIndex::new(index)
}

fn strings(values: &[&str]) -> Vec<String> {
    values.iter().map(|value| (*value).to_owned()).collect()
}

fn atom_provenance(order: usize, full: bool) -> AtomProvenance {
    let text = |value: &str| full.then(|| value.to_owned());
    AtomProvenance {
        type_symbol: "O".into(),
        source_line: 1_000_000 + order,
        source_order: order,
        atom_site_id: text(&format!("{}", order + 1)),
        atom_name: "O".into(),
        label_component_id: text("HOH"),
        component_id: "HOH".into(),
        auth_component_id: text("WAT"),
        label_asym_id: text("A"),
        asym_id: "A".into(),
        auth_asym_id: text("Z"),
        entity_id: text("1"),
        entity_kind: if full {
            EntityKind::Water
        } else {
            EntityKind::Other("macrolide".into())
        },
        residue_key: format!("{order}"),
        label_sequence_id: full.then_some(-7),
        author_sequence_id: text("12"),
        insertion_code: text("B"),
        occurrence: (!full).then_some(u32::MAX as usize + 3),
        selected_alternate_location: text("A"),
    }
}

/// A crystal whose cell is off the coordinate origin and whose operations
/// are in another order than the table's.
fn crystal() -> Crystal {
    let cell = PeriodicCell::new(
        [
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 2.0, 0.0),
            Vector3::new(0.0, 0.0, 3.0),
        ],
        [true; 3],
    )
    .unwrap()
    .with_origin(Point3::new(-0.25, 0.0, 0.5))
    .unwrap();
    let operations = [
        "x,y,z",
        "x+1/2,-y+1/2,-z",
        "-x,y+1/2,-z+1/2",
        "-x+1/2,-y,z+1/2",
    ]
    .map(|operation| operation.parse::<SymmetryOperation>().unwrap());
    Crystal::new(cell, SpaceGroup::from_operations(operations).unwrap()).unwrap()
}

/// Provenance with every field, polymer type, and code origin, of both
/// atoms of the structure, or with `foreign` of its second atom alone.
pub(super) fn provenance(foreign: bool) -> StructureProvenance {
    let atoms = if foreign {
        vec![None, Some(atom_provenance(2, true))]
    } else {
        vec![
            Some(atom_provenance(0, true)),
            Some(atom_provenance(1, false)),
        ]
    };
    let code = |code: &str, origin, parents: &[&str]| ResidueCode {
        code: code.into(),
        origin,
        parents: parents.iter().map(|parent| (*parent).into()).collect(),
    };
    let monomers = vec![
        EntityMonomer {
            number: 1,
            component_id: "MSE".into(),
            alternatives: Vec::new(),
            code: code("M", CodeOrigin::Parent, &["MET"]),
        },
        EntityMonomer {
            number: 2,
            component_id: "GLY".into(),
            alternatives: strings(&["ALA"]),
            code: code("G", CodeOrigin::Component, &[]),
        },
        EntityMonomer {
            number: 3,
            component_id: "CRO".into(),
            alternatives: Vec::new(),
            code: code("TYG", CodeOrigin::Sequence, &["THR", "TYR", "GLY"]),
        },
        EntityMonomer {
            number: 4,
            component_id: "UNK".into(),
            alternatives: Vec::new(),
            code: code("X", CodeOrigin::Unknown, &[]),
        },
    ];
    let positions = vec![
        SequencePosition {
            residue: Some(ResidueIndex::new(0)),
            author_seq_id: Some("1".into()),
            insertion_code: None,
        },
        SequencePosition::default(),
        SequencePosition {
            residue: None,
            author_seq_id: Some("3".into()),
            insertion_code: Some("A".into()),
        },
        SequencePosition::default(),
    ];
    let polymer_types = [
        Some(EntityPolymerType::PolypeptideL),
        Some(EntityPolymerType::PolypeptideD),
        Some(EntityPolymerType::Polydeoxyribonucleotide),
        Some(EntityPolymerType::Polyribonucleotide),
        Some(EntityPolymerType::NucleotideHybrid),
        Some(EntityPolymerType::PeptideNucleicAcid),
        Some(EntityPolymerType::CyclicPseudoPeptide),
        Some(EntityPolymerType::PolysaccharideD),
        Some(EntityPolymerType::PolysaccharideL),
        Some(EntityPolymerType::Other("other".into())),
        None,
    ];
    let polymer_entities = polymer_types
        .into_iter()
        .enumerate()
        .map(|(index, polymer_type)| PolymerEntity {
            id: format!("{}", index + 1),
            polymer_type,
            monomers: monomers.clone(),
            monomers_source: SequenceSource::Stated,
            sequence: "MGTYGX".into(),
            sequence_source: if index % 2 == 0 {
                SequenceSource::Derived
            } else {
                SequenceSource::Stated
            },
            instances: vec![
                PolymerEntityInstance {
                    asym_id: "A".into(),
                    author_chain_id: Some("Z".into()),
                    chain: Some(ChainIndex::new(0)),
                    positions: positions.clone(),
                },
                PolymerEntityInstance {
                    asym_id: "B".into(),
                    author_chain_id: None,
                    chain: None,
                    positions: vec![SequencePosition::default(); monomers.len()],
                },
            ],
        })
        .collect();
    StructureProvenance {
        block_name: "demo".into(),
        entity_definitions: 2,
        coordinate_models: 3,
        selected_model: Some("1".into()),
        ignored_coordinate_models: strings(&["2", "3"]),
        space_group: Some("P 21 21 21".into()),
        crystal: Some(crystal()),
        symmetry_links: vec![
            SymmetryLink {
                atoms: [atom(0), atom(1)],
                copies: [
                    SymmetryCopy::new(0, [0; 3]),
                    SymmetryCopy::new(3, [1, 0, -1]),
                ],
                connection_id: Some("disulf1".into()),
                connection_type: "disulf".into(),
                source_line: Some(78),
            },
            SymmetryLink {
                atoms: [atom(1), atom(0)],
                copies: [
                    SymmetryCopy::new(1, [-12, 0, 3]),
                    SymmetryCopy::new(0, [0; 3]),
                ],
                connection_id: None,
                connection_type: "LINK".into(),
                source_line: None,
            },
        ],
        atoms,
        coordination: vec![[atom(0), atom(1)], [atom(1), atom(0)]],
        polymer_entities,
        assemblies: vec![
            Assembly {
                id: "1".into(),
                details: Some("complete icosahedral assembly".into()),
                oligomeric_details: Some("60-meric".into()),
                oligomeric_count: Some(60),
                generators: vec![
                    AssemblyGenerator {
                        chains: strings(&["A", "B"]),
                        operations: vec![
                            AssemblyOperation {
                                operators: strings(&["1"]),
                                rotation: Matrix3::identity(),
                                translation: Vector3::zero(),
                            },
                            AssemblyOperation {
                                operators: strings(&["2", "61"]),
                                rotation: Matrix3::from_columns(
                                    Vector3::new(0.0, 1.0, 0.0),
                                    Vector3::new(-1.0, 0.0, 0.0),
                                    Vector3::new(0.0, 0.0, 1.0),
                                ),
                                translation: Vector3::new(-0.1, 1.0 / 3.0, f64::MIN_POSITIVE),
                            },
                        ],
                    },
                    AssemblyGenerator {
                        chains: strings(&["C"]),
                        operations: Vec::new(),
                    },
                ],
            },
            Assembly {
                id: "2".into(),
                details: None,
                oligomeric_details: None,
                oligomeric_count: None,
                generators: Vec::new(),
            },
        ],
    }
}

/// The first coordinate model of [`MODELS`] and the set of both models.
pub(super) fn parts() -> (Structure, StructureSet) {
    let document = kekule_io::mmcif::parse_str(MODELS, Default::default()).unwrap();
    let structure = document
        .interpret(kekule_io::formats::StructureInterpretOptions {
            model_selection: kekule_io::formats::ModelSelection::First,
            ..Default::default()
        })
        .unwrap()
        .into_structure();
    let set = document
        .interpret_structure_set(Default::default())
        .unwrap()
        .into_structure_set();
    (structure, set)
}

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
) -> Result<crate::native::NativeObject, kekule_core::diagnostics::FormatError> {
    native::read(bytes, NativeReadOptions::default())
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
    let bytes = native::write(
        NativeSource::sourced_structure(&structure, &provenance),
        NativeWriteOptions::default(),
    )
    .unwrap()
    .0;
    let decoded = read(&bytes).unwrap().into_sourced_structure().unwrap();
    assert_eq!(decoded.provenance(), &provenance);
    assert_eq!(decoded.structure().positions(), structure.positions());
    let again = native::write(&decoded, NativeWriteOptions::default())
        .unwrap()
        .0;
    assert!(
        again == bytes,
        "re-encoding decoded provenance changed its bytes"
    );
    let provenances = vec![provenance, self::provenance(true)];
    let bytes = native::write(
        NativeSource::sourced_structure_set(&set, &provenances),
        NativeWriteOptions::default(),
    )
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
        assert_eq!(decoded.payload(), original.payload());
        assert_eq!(
            (decoded.time(), decoded.step()),
            (original.time(), original.step())
        );
    }
    let again = native::write(&decoded, NativeWriteOptions::default())
        .unwrap()
        .0;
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
    let bytes = native::write(
        NativeSource::sourced_structure(&structure, &provenance),
        NativeWriteOptions::default(),
    )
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
    let plain = native::write(&structure, NativeWriteOptions::default())
        .unwrap()
        .0;
    let bytes = native::write(
        NativeSource::sourced_structure(&structure, &provenance),
        NativeWriteOptions::default(),
    )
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
fn stored_indices_outside_the_structure_fail() {
    let (structure, set) = parts();
    let bad = |change: fn(&mut StructureProvenance)| {
        let mut provenance = provenance(false);
        change(&mut provenance);
        provenance
    };
    let cases: [(StructureProvenance, &str); 6] = [
        (
            bad(|p| p.coordination[1][0] = atom(2)),
            "The provenance names atom 2.",
        ),
        (
            bad(|p| p.symmetry_links[0].atoms[1] = atom(2)),
            "The provenance names atom 2.",
        ),
        (
            bad(|p| p.symmetry_links[1].copies[0] = SymmetryCopy::new(4, [0; 3])),
            "symmetry operation 4.",
        ),
        (bad(|p| p.crystal = None), "symmetry operation 0."),
        (
            bad(|p| p.polymer_entities[0].instances[0].chain = Some(ChainIndex::new(2))),
            "The provenance names chain 2.",
        ),
        (
            bad(|p| {
                p.polymer_entities[3].instances[0].positions[1].residue =
                    Some(ResidueIndex::new(2));
            }),
            "The provenance names residue 2.",
        ),
    ];
    // The writer refuses such provenance, and the reader rejects the bytes
    // that encoding it anyway gives.
    let rejected = |source: NativeSource<'_>, message: &str| {
        let error = native::write(source, NativeWriteOptions::default()).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::Inconsistent, "{error}");
        let chain = crate::test_fixtures::error_chain(&error);
        assert!(chain.contains(message), "{chain}");

        let mut bytes = Vec::new();
        crate::native::encode::encode(&mut bytes, source).unwrap();
        let error = read(&bytes).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::Inconsistent, "{error}");
        let chain = crate::test_fixtures::error_chain(&error);
        assert!(chain.contains(message), "{chain}");
    };
    for (provenance, message) in cases {
        rejected(
            NativeSource::sourced_structure(&structure, &provenance),
            message,
        );
        let provenances = vec![self::provenance(false), provenance];
        rejected(
            NativeSource::sourced_structure_set(&set, &provenances),
            message,
        );
    }
}

#[test]
fn trailing_bytes_of_an_entry_are_skipped() {
    let (structure, _) = parts();
    let provenance = provenance(true);
    let bytes = native::write(
        NativeSource::sourced_structure(&structure, &provenance),
        NativeWriteOptions::default(),
    )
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
    let error = native::write(
        NativeSource::sourced_structure_set(&set, &provenances),
        NativeWriteOptions::default(),
    )
    .unwrap_err();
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
    assert!(native::write(&sourced, NativeWriteOptions::default()).is_err());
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

/// The folder of the newest native fixture generation: `v2`, then `v2-2`,
/// and so on.
pub(super) fn newest_generation() -> std::path::PathBuf {
    let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../kekule/tests/fixtures/native");
    let generation = |name: &str| {
        let rest = name.strip_prefix('v')?;
        let (version, number) = rest.split_once('-').unwrap_or((rest, "1"));
        Some((version.parse::<u32>().ok()?, number.parse::<u32>().ok()?))
    };
    let newest = std::fs::read_dir(&root)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .max_by_key(|name| generation(name))
        .expect("a fixture generation exists");
    root.join(newest)
}

const EVERY_CODE: &str = "sourced_structure_every_code";

#[test]
fn every_code_reads_from_its_file() {
    let path = newest_generation().join(format!("{EVERY_CODE}.kekule"));
    let bytes = std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    let decoded = read(&bytes).unwrap().into_sourced_structure().unwrap();
    assert_eq!(decoded.provenance(), &every_code_provenance());
    assert_eq!(decoded.structure().positions(), parts().0.positions());
}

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
    let bytes = native::write(
        NativeSource::sourced_structure(&structure, &provenance),
        NativeWriteOptions::default(),
    )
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
