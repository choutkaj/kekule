//! Native fixture files of every generation.
//!
//! `tests/fixtures/native/<generation>/` holds the files of one fixture
//! generation: `v3/`, then `v3-2/`, `v3-3/`, and so on. A builder here gives
//! the object of each file. Builders built by hand must keep giving the
//! newest files; builders that run interpretation serve only to record files.
//!
//! A generation whose folder holds a `RELEASED` file is frozen: its files
//! are never written again. Until a generation is released, a layout change
//! or a new or edited fixture rewrites its files and their fuzz seeds:
//! `cargo test -p kekule-native --test formats native_versions::record -- --ignored`,
//! then the same command with `record_every_code`. Once the newest generation
//! is released, the same commands record the next one.
//!
//! A file states the Kekule version that wrote it, so a release writes other
//! bytes for the same object. Comparisons leave that statement out
//! ([`content`]).

use kekule_core::topology::ResidueLabels;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use kekule_chem::smiles;
use kekule_core::diagnostics::DiagnosticKind;
use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens};
use kekule_core::properties::PropertyValue;
use kekule_core::stereo::{
    AxisOrientation, AxisStereo, StereoCarrier, StereoElement, StereoElementKind, StereoGroup,
    StereoGroupKind,
};
use kekule_core::structure::{
    Forces, Geometry, MultiTopologySet, Positions, Structure, StructureSet, Velocities,
};
use kekule_core::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use kekule_core::units::{Area, Time};
use kekule_io::pdb;
use kekule_native::native::{
    self, NativeKind, NativeObject, NativeSource, NATIVE_FORMAT_OLDEST, NATIVE_FORMAT_VERSION,
};

use super::support::fixture;

/// One fixture file: its name, the kind, how its bytes are built, and what
/// reading them gives.
struct Fixture {
    name: &'static str,
    kind: NativeKind,
    build: Build,
    reads: Reads,
}

/// How a fixture's bytes are built.
enum Build {
    /// By hand: the builder keeps giving the newest file.
    Stable(fn() -> Vec<u8>),
    /// By interpretation, whose output may change: the builder only records
    /// new files.
    Recorded(fn() -> Vec<u8>),
    /// By the test `native_provenance::record_every_code`.
    Apart,
}

/// What reading a fixture's file gives.
enum Reads {
    /// An object that encodes to the newest file of this fixture.
    Itself,
    /// An object that encodes to the newest file of the named fixture.
    Same(&'static str),
    /// An `Unsupported` error whose message contains the text.
    Refused(&'static str),
}

const fn stable(name: &'static str, kind: NativeKind, build: fn() -> Vec<u8>) -> Fixture {
    Fixture {
        name,
        kind,
        build: Build::Stable(build),
        reads: Reads::Itself,
    }
}

const fn recorded(name: &'static str, kind: NativeKind, build: fn() -> Vec<u8>) -> Fixture {
    Fixture {
        name,
        kind,
        build: Build::Recorded(build),
        reads: Reads::Itself,
    }
}

const FIXTURES: &[Fixture] = &[
    stable("topology", NativeKind::Topology, || write(&topology())),
    stable("topology_codes", NativeKind::Topology, || {
        write(&coded_topology())
    }),
    stable("topology_rewired", NativeKind::Topology, || {
        write(&rewired_topology())
    }),
    stable("topology_long_string", NativeKind::Topology, || {
        write(&long_string_topology())
    }),
    stable("topology_cumulenes", NativeKind::Topology, || {
        write(&cumulene_topology())
    }),
    stable("structure", NativeKind::Structure, || write(&structure())),
    recorded("sourced_structure", NativeKind::SourcedStructure, || {
        let interpretation = pdb_entry(false).interpret().unwrap();
        write(&interpretation)
    }),
    recorded(
        "sourced_structure_assemblies",
        NativeKind::SourcedStructure,
        || {
            let interpretation = pdb_assemblies_and_alternates().interpret().unwrap();
            assert!(!interpretation.provenance().assemblies().is_empty());
            assert!(!interpretation.report().alternate_locations.is_empty());
            write(&interpretation)
        },
    ),
    Fixture {
        name: "sourced_structure_every_code",
        kind: NativeKind::SourcedStructure,
        build: Build::Apart,
        reads: Reads::Itself,
    },
    stable("structure_set", NativeKind::StructureSet, || {
        write(&structure_set())
    }),
    stable(
        "structure_set_geometry_values",
        NativeKind::StructureSet,
        || write(&structure_set_geometry_values()),
    ),
    recorded(
        "sourced_structure_set",
        NativeKind::SourcedStructureSet,
        || {
            let interpretation = pdb_entry(true).interpret_structure_set().unwrap();
            write(&interpretation)
        },
    ),
    stable("multi_topology_set", NativeKind::MultiTopologySet, || {
        write(&multi_topology_set())
    }),
    Fixture {
        reads: Reads::Same("structure"),
        ..stable("unknown_ancillary_chunks", NativeKind::Structure, || {
            with_unknown_chunks(*b"xtra")
        })
    },
    Fixture {
        reads: Reads::Refused("The input holds a \"Xtra\" chunk written by a newer Kekule."),
        ..stable("unknown_critical_chunk", NativeKind::Structure, || {
            with_unknown_chunks(*b"Xtra")
        })
    },
    Fixture {
        reads: Reads::Same("topology"),
        ..stable("trailing_bytes", NativeKind::Topology, with_trailing_bytes)
    },
    Fixture {
        reads: Reads::Refused("The input is in an early pre-release Kekule format"),
        ..stable("pre_release", NativeKind::Topology, pre_release)
    },
];

fn write<'a>(source: impl Into<NativeSource<'a>>) -> Vec<u8> {
    native::write(source).unwrap()
}

/// Encodes a decoded object again with the current writer.
fn encode(object: &NativeObject) -> Vec<u8> {
    match object {
        NativeObject::Topology(value) => write(value.as_ref()),
        NativeObject::Structure(value) => write(value.as_ref()),
        NativeObject::SourcedStructure(value) => write(value.as_ref()),
        NativeObject::StructureSet(value) => write(value.as_ref()),
        NativeObject::SourcedStructureSet(value) => write(value.as_ref()),
        NativeObject::MultiTopologySet(value) => write(value.as_ref()),
    }
}

/// A fixture generation: the format version and the generation's number
/// within it, from 1.
pub(super) type Generation = (u32, u32);

fn generation_name((version, number): Generation) -> String {
    if number == 1 {
        format!("v{version}")
    } else {
        format!("v{version}-{number}")
    }
}

fn parse_generation(name: &str) -> Option<Generation> {
    let rest = name.strip_prefix('v')?;
    let (version, number) = match rest.split_once('-') {
        Some((version, number)) => (version, number.parse().ok().filter(|&number| number > 1)?),
        None => (rest, 1),
    };
    Some((version.parse().ok()?, number))
}

fn root() -> PathBuf {
    fixture("native")
}

/// Every generation, oldest first.
pub(super) fn generations() -> Vec<Generation> {
    let mut generations = std::fs::read_dir(root())
        .unwrap()
        .map(|entry| {
            let name = entry.unwrap().file_name().into_string().unwrap();
            parse_generation(&name)
                .unwrap_or_else(|| panic!("native/{name} is no fixture generation"))
        })
        .collect::<Vec<_>>();
    generations.sort_unstable();
    generations
}

pub(super) fn newest() -> Generation {
    *generations().last().expect("a fixture generation exists")
}

pub(super) fn directory(generation: Generation) -> PathBuf {
    root().join(generation_name(generation))
}

fn path(generation: Generation, name: &str) -> PathBuf {
    directory(generation).join(format!("{name}.kekule"))
}

fn read(generation: Generation, name: &str) -> Vec<u8> {
    let path = path(generation, name);
    std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

fn released(generation: Generation) -> bool {
    directory(generation).join("RELEASED").is_file()
}

fn named(name: &str) -> &'static Fixture {
    FIXTURES
        .iter()
        .find(|fixture| fixture.name == name)
        .unwrap_or_else(|| panic!("{name} is no fixture"))
}

/// Decodes `bytes` of `fixture`, checking the header's version and kind.
fn decode(bytes: &[u8], fixture: &Fixture, label: &str) -> NativeObject {
    let decoded = native::read(bytes).unwrap_or_else(|error| panic!("{label}: {error}"));
    assert_eq!(decoded.kind(), fixture.kind, "{label}");
    decoded
}

#[test]
fn generations_are_of_readable_versions() {
    for generation in generations() {
        assert!(
            (NATIVE_FORMAT_OLDEST..=NATIVE_FORMAT_VERSION).contains(&generation.0),
            "native/{} is outside the readable versions",
            generation_name(generation)
        );
    }
}

#[test]
fn the_newest_generation_has_every_fixture_and_no_other_file() {
    let generation = newest();
    assert_eq!(generation.0, NATIVE_FORMAT_VERSION);
    for fixture in FIXTURES {
        let path = path(generation, fixture.name);
        assert!(path.is_file(), "{} is missing", path.display());
    }
    for entry in std::fs::read_dir(directory(generation)).unwrap() {
        let file = entry.unwrap().file_name().into_string().unwrap();
        assert!(
            file == "RELEASED"
                || FIXTURES
                    .iter()
                    .any(|fixture| file == format!("{}.kekule", fixture.name)),
            "{}/{file} is no fixture",
            generation_name(generation)
        );
    }
}

#[test]
fn files_of_every_generation_read_as_the_newest_files() {
    let newest = newest();
    let mut mismatches = Vec::new();
    for generation in generations() {
        for entry in std::fs::read_dir(directory(generation)).unwrap() {
            let file = entry.unwrap().file_name().into_string().unwrap();
            let Some(name) = file.strip_suffix(".kekule") else {
                continue;
            };
            let label = format!("{}/{name}", generation_name(generation));
            let fixture = named(name);
            let bytes = read(generation, name);
            let expected = match fixture.reads {
                Reads::Itself => fixture,
                Reads::Same(other) => named(other),
                Reads::Refused(message) => {
                    let error = native::read(bytes.as_slice()).expect_err(&label);
                    assert_eq!(error.kind(), DiagnosticKind::Unsupported, "{label}");
                    assert!(error.to_string().contains(message), "{label}: {error}");
                    continue;
                }
            };
            let encoded = encode(&decode(&bytes, fixture, &label));
            if content(&encoded) != content(&read(newest, expected.name)) {
                mismatches.push(format!(
                    "{label} does not encode to {}/{}",
                    generation_name(newest),
                    expected.name
                ));
            }
        }
    }
    assert!(mismatches.is_empty(), "{}", mismatches.join("\n"));
}

#[test]
fn stable_builders_build_the_newest_files() {
    let generation = newest();
    for fixture in FIXTURES {
        if let Build::Stable(build) = fixture.build {
            assert!(
                content(&build()) == content(&read(generation, fixture.name)),
                "the {} builder no longer builds its file (run native_versions::record)",
                fixture.name
            );
        }
    }
}

#[test]
fn the_newest_generation_covers_every_object_kind() {
    let kinds = FIXTURES
        .iter()
        .map(|fixture| fixture.kind)
        .collect::<Vec<_>>();
    for kind in [
        NativeKind::Topology,
        NativeKind::Structure,
        NativeKind::SourcedStructure,
        NativeKind::StructureSet,
        NativeKind::SourcedStructureSet,
        NativeKind::MultiTopologySet,
    ] {
        assert!(kinds.contains(&kind), "no fixture of kind {kind}");
    }
}

/// The newest files that the writer wrote, as they are.
fn written_files() -> Vec<(&'static str, Vec<u8>)> {
    let generation = newest();
    FIXTURES
        .iter()
        .filter(|fixture| matches!(fixture.reads, Reads::Itself))
        .map(|fixture| (fixture.name, read(generation, fixture.name)))
        .collect()
}

#[test]
fn the_newest_generation_holds_every_chunk() {
    let tags = written_files()
        .iter()
        .flat_map(|(_, bytes)| chunks(bytes))
        .map(|chunk| chunk.tag)
        .collect::<Vec<_>>();
    for tag in [
        b"TOPO", b"GEOM", b"SSET", b"MSET", b"PROV", b"kver", b"KEND",
    ] {
        assert!(
            tags.contains(tag),
            "no fixture holds a \"{}\" chunk",
            String::from_utf8_lossy(tag)
        );
    }
}

#[test]
fn the_writer_fills_every_block_but_a_chunks_last() {
    let mut split = false;
    for (name, bytes) in written_files() {
        for chunk in chunks(&bytes) {
            let tag = String::from_utf8_lossy(&chunk.tag);
            let Some((last, full)) = chunk.blocks.split_last() else {
                continue;
            };
            assert!(
                full.iter().all(|&length| length == BLOCK_BYTES),
                "{name}: a \"{tag}\" block is short of {BLOCK_BYTES} bytes: {:?}",
                chunk.blocks
            );
            assert!(*last <= BLOCK_BYTES, "{name}: \"{tag}\"");
            split |= !full.is_empty();
        }
    }
    assert!(split, "no fixture holds a chunk of several blocks");
}

/// The generation `record` writes: the newest, or after a release or a
/// version change the next one.
fn recording() -> Generation {
    let generations = generations();
    match generations.last().copied() {
        None => (NATIVE_FORMAT_VERSION, 1),
        Some((version, _)) if version < NATIVE_FORMAT_VERSION => (NATIVE_FORMAT_VERSION, 1),
        Some(generation) if released(generation) => (generation.0, generation.1 + 1),
        Some(generation) => generation,
    }
}

/// Writes every file of the newest unreleased generation, and the same files
/// as seeds of the `native` fuzz target. A recorded fixture that the
/// previous generation holds is that file encoded by the current writer.
#[test]
#[ignore = "records the files of the newest fixture generation"]
fn record() {
    let generation = recording();
    assert!(!released(generation), "a released generation is frozen");
    let previous = generations().into_iter().rfind(|&other| other < generation);
    let seeds = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../fuzz/corpus/native");
    std::fs::create_dir_all(directory(generation)).unwrap();
    std::fs::create_dir_all(&seeds).unwrap();
    for fixture in FIXTURES {
        let bytes = match fixture.build {
            Build::Apart => continue,
            Build::Stable(build) => build(),
            Build::Recorded(build) => match previous {
                Some(previous) if path(previous, fixture.name).is_file() => {
                    let bytes = read(previous, fixture.name);
                    let label = format!("{}/{}", generation_name(previous), fixture.name);
                    encode(&decode(&bytes, fixture, &label))
                }
                _ => build(),
            },
        };
        record_file(&seeds, generation, fixture.name, &bytes);
    }
}

fn record_file(seeds: &Path, generation: Generation, name: &str, bytes: &[u8]) {
    let seed = seeds.join(format!("{}_{name}.kekule", generation_name(generation)));
    for path in [path(generation, name), seed] {
        std::fs::write(&path, bytes).unwrap();
    }
}

// Hand-built files.

/// CRC-32 (IEEE), the end marker's checksum.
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

/// `bytes` with its checksum recomputed.
pub(super) fn resealed(mut bytes: Vec<u8>) -> Vec<u8> {
    let end = bytes.len() - 4;
    let crc = crc32(&bytes[..end]);
    bytes[end..].copy_from_slice(&crc.to_le_bytes());
    bytes
}

/// The largest block of a chunk.
const BLOCK_BYTES: usize = 65_536;

/// One chunk of a native file: its tag, its offset, and its blocks' lengths.
/// The end marker has no blocks.
struct Chunk {
    tag: [u8; 4],
    offset: usize,
    blocks: Vec<usize>,
}

/// The chunks of a native file of the current header, its end marker last.
fn chunks(bytes: &[u8]) -> Vec<Chunk> {
    let length = |at: usize| u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap()) as usize;
    let mut chunks = Vec::new();
    let mut at = 13;
    loop {
        let offset = at;
        let tag: [u8; 4] = bytes[at..at + 4].try_into().unwrap();
        at += 4;
        let mut blocks = Vec::new();
        if &tag == b"KEND" {
            assert_eq!(at + 4, bytes.len(), "the checksum ends the file");
            chunks.push(Chunk {
                tag,
                offset,
                blocks,
            });
            return chunks;
        }
        loop {
            let block = length(at);
            at += 4;
            if block == 0 {
                break;
            }
            blocks.push(block);
            at += block;
        }
        chunks.push(Chunk {
            tag,
            offset,
            blocks,
        });
    }
}

/// The offset of the first chunk tagged `tag` in a native file.
pub(super) fn chunk(bytes: &[u8], tag: &[u8; 4]) -> usize {
    chunks(bytes)
        .iter()
        .find(|chunk| &chunk.tag == tag)
        .expect("the file holds the chunk")
        .offset
}

/// What a file states about its object: its bytes without the chunk naming
/// the Kekule version that wrote it, and without the checksum over both. A
/// pre-release file, whose header differs, is returned whole.
fn content(bytes: &[u8]) -> Vec<u8> {
    if bytes[0] != 0x8B {
        return bytes.to_vec();
    }
    let chunks = chunks(bytes);
    let mut content = bytes[..bytes.len() - 4].to_vec();
    for pair in chunks.windows(2).rev() {
        if &pair[0].tag == b"kver" {
            content.drain(pair[0].offset..pair[1].offset);
        }
    }
    content
}

/// One chunk tagged `tag` of two blocks.
fn unknown_chunk(tag: [u8; 4]) -> Vec<u8> {
    let mut chunk = tag.to_vec();
    for block in [&b"a newer"[..], b" field"] {
        chunk.extend_from_slice(&(block.len() as u32).to_le_bytes());
        chunk.extend_from_slice(block);
    }
    chunk.extend_from_slice(&0u32.to_le_bytes());
    chunk
}

/// The `structure` file with a chunk tagged `tag` before its first chunk,
/// between its chunks, and before its end marker.
fn with_unknown_chunks(tag: [u8; 4]) -> Vec<u8> {
    let bytes = write(&structure());
    let unknown = unknown_chunk(tag);
    let mut places = [13, chunk(&bytes, b"GEOM"), bytes.len() - 8];
    places.sort_unstable();
    let mut file = Vec::new();
    let mut start = 0;
    for place in places {
        file.extend_from_slice(&bytes[start..place]);
        file.extend_from_slice(&unknown);
        start = place;
    }
    file.extend_from_slice(&bytes[start..]);
    resealed(file)
}

/// The `topology` file with bytes a newer Kekule might write after the
/// fields of its `TOPO` chunk, in a block of their own.
fn with_trailing_bytes() -> Vec<u8> {
    let bytes = write(&topology());
    // The `TOPO` chunk ends with a zero length before the end marker.
    let end = chunk(&bytes, b"KEND") - 4;
    let mut file = bytes[..end].to_vec();
    let trailing = b"trailing";
    file.extend_from_slice(&(trailing.len() as u32).to_le_bytes());
    file.extend_from_slice(trailing);
    file.extend_from_slice(&bytes[end..]);
    resealed(file)
}

/// The start of a file of the pre-release format, which a reader refuses
/// by its magic.
fn pre_release() -> Vec<u8> {
    let mut file = vec![0x89, b'K', b'E', b'K', 0x0D, 0x0A, 0x1A, 0x0A];
    file.extend_from_slice(&10u32.to_le_bytes());
    file.extend_from_slice(&[1, 0, 0, 0]);
    // A reader stops at the magic, so the rest stays the same in every release.
    file.extend_from_slice(&content(&write(&topology()))[13..]);
    file
}

#[test]
fn hand_built_files_read_as_stated() {
    let structure = write(&structure());
    let read = |bytes: &[u8]| native::read(bytes);
    for tag in [*b"xtra", *b"xTRA", *b"xxxx"] {
        let decoded = read(&with_unknown_chunks(tag)).unwrap();
        assert!(encode(&decoded) == structure);
    }
    let decoded = read(&with_trailing_bytes()).unwrap();
    assert!(encode(&decoded) == write(&topology()));
    let error = read(&with_unknown_chunks(*b"Xtra")).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert_eq!(
        error.format_detail::<kekule_native::native::NativeReadErrorKind>(),
        Some(&kekule_native::native::NativeReadErrorKind::Chunk { tag: *b"Xtra" })
    );
    assert_eq!(
        error.to_string(),
        "Cannot parse the native input at byte 17. The input holds a \"Xtra\" chunk written by \
         a newer Kekule. Update Kekule to read it."
    );
    let error = read(&pre_release()).unwrap_err();
    assert_eq!(
        error.format_detail::<kekule_native::native::NativeReadErrorKind>(),
        Some(&kekule_native::native::NativeReadErrorKind::PreRelease)
    );
    assert_eq!(
        error.to_string(),
        "Cannot parse the native input at byte 8. The input is in an early pre-release Kekule \
         format that is no longer read."
    );
}

// The objects the files hold.

/// Hydrogen cyanide, its isomer, which no geometry belongs to, and its ions,
/// with properties of the set and of a topology, and a time per geometry.
fn multi_topology_set() -> MultiTopologySet {
    // Hydrogen, carbon, nitrogen in each, as the set requires.
    let mut topologies =
        ["[H]C#N", "[H]1.[C-]#[N+]1", "[H+].[C-]#N"].map(|text| smiles::read(text).unwrap());
    topologies[1]
        .properties_mut()
        .owner_mut()
        .insert("name", PropertyValue::String("isocyanide".into()))
        .unwrap();
    let geometries = [0.0, 0.05, 0.1].map(|x| {
        let points = [
            Point3::new(x, 0.1, 0.0),
            Point3::origin(),
            Point3::new(0.115, 0.0, 0.0),
        ];
        let mut geometry = Geometry::new(Positions::from_nm(points).unwrap());
        geometry.set_time(Some(Time::from_ps(x))).unwrap();
        geometry
    });
    let mut set = MultiTopologySet::from_parts(topologies, geometries, [0, 2, 0]).unwrap();
    set.properties_mut()
        .insert("method", PropertyValue::String("DFT".into()))
        .unwrap();
    set
}

/// Two waters and an acetate, in an interleaved atom order, with chains,
/// residues, both atom names, and properties at every topology scope.
fn topology() -> Topology {
    let water = smiles::read("O").unwrap();
    let acetate = smiles::read("CC(=O)[O-]").unwrap();
    let oxygen = AtomIndex::new(0);
    let mut editor = TopologyEditor::new();
    let first = editor.append(&water).unwrap().atom(oxygen).unwrap();
    let ligand = editor.append(&acetate).unwrap();
    let second = editor.append(&water).unwrap().atom(oxygen).unwrap();
    let chain = editor.add_chain("B", Some("A".into())).unwrap();
    let residue = editor
        .add_residue(
            chain,
            ResidueLabels::new("ACT")
                .with_label_seq_id(1)
                .with_author_seq_id("101")
                .with_insertion_code("A"),
        )
        .unwrap();
    editor
        .set_residue_component_ids(residue, Some("ACT".into()), Some("LIG".into()))
        .unwrap();
    let solvent = editor.add_chain("W", None).unwrap();
    let number = |number: u32| Some(number.to_string());
    // The later water's residue comes first in its chain.
    let late = editor
        .add_residue(
            solvent,
            ResidueLabels {
                author_seq_id: number(201).map(Into::into),
                ..ResidueLabels::new("HOH")
            },
        )
        .unwrap();
    let early = editor
        .add_residue_after(
            late,
            ResidueLabels {
                author_seq_id: number(200).map(Into::into),
                ..ResidueLabels::new("HOH")
            },
        )
        .unwrap();
    for index in 0..4 {
        let atom = ligand.atom(AtomIndex::new(index)).unwrap();
        editor.set_atom_residue(atom, Some(residue)).unwrap();
        editor
            .set_label_atom_name(atom, Some(&format!("C{index}")))
            .unwrap();
        editor
            .set_author_atom_name(atom, Some(&format!("X{index}")))
            .unwrap();
    }
    for (residue, atom) in [(late, second), (early, first)] {
        editor.set_atom_residue(atom, Some(residue)).unwrap();
        editor.set_label_atom_name(atom, Some("O")).unwrap();
    }
    let (mut topology, _) = editor.finish().unwrap();
    let residue = topology.residue_of(AtomIndex::new(1)).unwrap();
    let (chain, residue) = (residue.chain().index(), residue.index());
    let mut properties = topology.properties_mut();
    properties
        .owner_mut()
        .insert("title", PropertyValue::String("fixture".into()))
        .unwrap();
    properties
        .owner_mut()
        .insert("mass", PropertyValue::real(95.07).unwrap())
        .unwrap();
    properties
        .atoms_mut()
        .set_value(
            "charge",
            AtomIndex::new(4),
            Some(PropertyValue::real(-0.5).unwrap()),
        )
        .unwrap();
    properties
        .bonds_mut()
        .set_value(
            "rotatable",
            BondIndex::new(0),
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    properties
        .chains_mut()
        .set_value("tag", chain, Some(PropertyValue::Int(7)))
        .unwrap();
    properties
        .residues_mut()
        .set_value("score", residue, Some(PropertyValue::real(2.0).unwrap()))
        .unwrap();
    topology
}

fn water_topology() -> Arc<Topology> {
    Arc::new(smiles::read("O.O").unwrap())
}

fn positions(seed: f64) -> Positions {
    Positions::from_nm(vec![
        Point3::new(seed, -0.0, 1e-300),
        Point3::new(1.0 / 3.0, seed, -2.5),
    ])
    .unwrap()
}

fn cell() -> PeriodicCell {
    PeriodicCell::new(
        [
            Vector3::new(3.0, 0.0, 0.0),
            Vector3::new(0.1, 3.0, 0.0),
            Vector3::new(0.0, 0.0, 3.0),
        ],
        [true, true, false],
    )
    .unwrap()
}

/// A water geometry with every per-geometry field: a cell, occupancies, B
/// factors, properties, velocities, and forces.
fn rich_geometry(seed: f64) -> Geometry {
    let mut geometry = Geometry::new(positions(seed)).with_cell(cell());
    geometry
        .set_occupancies(Some(vec![Some(0.5), None]))
        .unwrap();
    geometry
        .set_b_factors(Some(
            vec![None, Some(-0.0)]
                .into_iter()
                .map(|b| b.map(|b| Area::from_angstrom2(b).as_nm2()))
                .collect(),
        ))
        .unwrap();
    geometry
        .properties_mut()
        .owner_mut()
        .insert("replica", PropertyValue::Int(4))
        .unwrap();
    geometry
        .set_velocities(Some(
            Velocities::new(vec![Vector3::new(1.0, -2.0, 3.0); 2]).unwrap(),
        ))
        .unwrap();
    geometry
        .set_forces(Some(
            Forces::new(vec![Vector3::new(-1.0, 0.5, 1e-300); 2]).unwrap(),
        ))
        .unwrap();
    geometry
}

fn structure() -> Structure {
    Structure::from_parts(water_topology(), rich_geometry(0.25)).unwrap()
}

/// Three water geometries, the first with every field, with times and steps,
/// and set properties.
fn structure_set() -> StructureSet {
    let geometries = [
        rich_geometry(0.5),
        Geometry::new(positions(1.0)),
        Geometry::new(positions(f64::MIN_POSITIVE)),
    ]
    .into_iter()
    .zip([(0.0, 0), (0.002, 1), (0.004, u64::MAX)])
    .map(|(mut geometry, (time, step))| {
        geometry.set_time(Some(Time::from_ps(time))).unwrap();
        geometry.set_step(Some(step));
        geometry
    });
    let mut set = StructureSet::from_geometries(water_topology(), geometries).unwrap();
    set.properties_mut()
        .insert("method", PropertyValue::String("REMD".into()))
        .unwrap();
    set
}

/// Three water geometries, each with or without a time and a step, and with
/// own values of every type, each missing on one geometry.
fn structure_set_geometry_values() -> StructureSet {
    let times = [Some(-0.0), None, Some(1.0)];
    let steps = [Some(u64::MAX), Some(0), None];
    let values = [
        [
            ("bias", Some(PropertyValue::real(-0.0).unwrap())),
            ("replica", None),
            ("accepted", Some(PropertyValue::Bool(true))),
            ("stage", Some(PropertyValue::String("nvt".into()))),
        ],
        [
            ("bias", None),
            ("replica", Some(PropertyValue::Int(i64::MIN))),
            ("accepted", None),
            ("stage", Some(PropertyValue::String("npt".into()))),
        ],
        [
            ("bias", Some(PropertyValue::real(1e-300).unwrap())),
            ("replica", Some(PropertyValue::Int(3))),
            ("accepted", Some(PropertyValue::Bool(false))),
            ("stage", None),
        ],
    ];
    let geometries = [0.75, -1.0, 2.0]
        .into_iter()
        .enumerate()
        .map(|(index, seed)| {
            let mut geometry = Geometry::new(positions(seed));
            geometry.set_time(times[index].map(Time::from_ps)).unwrap();
            geometry.set_step(steps[index]);
            for (name, value) in values[index].clone() {
                if let Some(value) = value {
                    geometry
                        .properties_mut()
                        .owner_mut()
                        .insert(name, value)
                        .unwrap();
                }
            }
            geometry
        });
    StructureSet::from_geometries(water_topology(), geometries).unwrap()
}

/// A peptide of two glycines and a water, in one model or in two.
fn pdb_entry(two_models: bool) -> pdb::PdbDocument {
    let atoms = [
        ("ATOM", " N  ", "GLY", 1, -1.195, 0.661, "N"),
        ("ATOM", " CA ", "GLY", 1, 0.0, 1.493, "C"),
        ("ATOM", " C  ", "GLY", 1, 1.29, 0.698, "C"),
        ("ATOM", " O  ", "GLY", 1, 1.29, -0.531, "O"),
        ("ATOM", " N  ", "GLY", 2, 2.43, 1.38, "N"),
        ("ATOM", " CA ", "GLY", 2, 3.72, 0.7, "C"),
        ("ATOM", " C  ", "GLY", 2, 4.9, 1.65, "C"),
        ("ATOM", " O  ", "GLY", 2, 4.7, 2.87, "O"),
        ("ATOM", " OXT", "GLY", 2, 6.05, 1.18, "O"),
        ("HETATM", " O  ", "HOH", 101, 0.0, 5.0, "O"),
    ];
    let mut text = String::from("HEADER    TEST\n");
    let models: &[f64] = if two_models { &[0.0, 0.1] } else { &[0.0] };
    for (model, shift) in models.iter().enumerate() {
        if two_models {
            text.push_str(&format!("MODEL     {:>4}\n", model + 1));
        }
        for (serial, (record, name, residue, number, x, y, element)) in atoms.iter().enumerate() {
            text.push_str(&format!(
                "{record:<6}{:>5} {name} {residue} A{number:>4}    {:>8.3}{y:>8.3}{:>8.3}  1.00 10.00          {element:>2}\n",
                serial + 1,
                x + shift,
                0.0,
            ));
        }
        if two_models {
            text.push_str("ENDMDL\n");
        }
    }
    text.push_str("END\n");
    pdb::parse(&text).unwrap()
}

/// Two glycines in chains A and B, one with two locations of its alpha
/// carbon, and a biomolecule that copies chain B.
fn pdb_assemblies_and_alternates() -> pdb::PdbDocument {
    let mut text = String::from(
        "\
HEADER    TEST
REMARK 350 BIOMOLECULE: 1
REMARK 350 AUTHOR DETERMINED BIOLOGICAL UNIT: DIMERIC
REMARK 350 APPLY THE FOLLOWING TO CHAINS: A, B
REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000
REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
REMARK 350 IN ADDITION APPLY THE FOLLOWING TO CHAINS: B
REMARK 350   BIOMT1   2  1.000000  0.000000  0.000000       10.00000
REMARK 350   BIOMT2   2  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   2  0.000000  0.000000  1.000000        0.00000
",
    );
    let atoms = [
        (" N  ", ' ', 'A', -1.195, 0.661, 1.0, "N"),
        (" CA ", 'A', 'A', 0.0, 1.493, 0.6, "C"),
        (" CA ", 'B', 'A', 0.1, 1.593, 0.4, "C"),
        (" C  ", ' ', 'A', 1.29, 0.698, 1.0, "C"),
        (" O  ", ' ', 'A', 1.29, -0.531, 1.0, "O"),
        (" N  ", ' ', 'B', 3.805, 0.661, 1.0, "N"),
        (" CA ", ' ', 'B', 5.0, 1.493, 1.0, "C"),
        (" C  ", ' ', 'B', 6.29, 0.698, 1.0, "C"),
        (" O  ", ' ', 'B', 6.29, -0.531, 1.0, "O"),
    ];
    for (serial, (name, alternate, chain, x, y, occupancy, element)) in atoms.iter().enumerate() {
        text.push_str(&format!(
            "ATOM  {:>5} {name}{alternate}GLY {chain}   1    {x:>8.3}{y:>8.3}{:>8.3}{occupancy:>6.2} 10.00          {element:>2}\n",
            serial + 1,
            0.0,
        ));
    }
    text.push_str("END\n");
    pdb::parse(&text).unwrap()
}

/// A topology with every code of represented chemistry: every bond order,
/// stereo element kind, carrier, orientation, and group kind, a radical with
/// and without a spin, charges, an isotope, fixed hydrogens, and an atom
/// map.
fn coded_topology() -> Topology {
    let skeleton = smiles::read(
        "F/C=C/C=C\\C[C@H](Cl)[C@@H](Br)[C@](F)(I)C[S@@](=O)C/C=C/C/C=C\\[13CH2:4]CCCCC#N",
    )
    .unwrap();
    let carbon = Element::from_symbol("C").unwrap();
    let other_neighbor = |atom: AtomIndex, except: AtomIndex| {
        skeleton
            .neighbors(atom)
            .unwrap()
            .find(|&neighbor| neighbor != except)
    };
    // The tail's last four single bonds between carbons that both have a
    // further neighbor become axes.
    let axes = skeleton
        .bonds()
        .filter(|(_, bond)| bond.order() == BondOrder::Single)
        .filter(|(_, bond)| {
            [bond.a(), bond.b()]
                .iter()
                .all(|&atom| skeleton.atom(atom).unwrap().element() == carbon)
        })
        .filter_map(|(id, bond)| {
            let left = other_neighbor(bond.a(), bond.b())?;
            let right = other_neighbor(bond.b(), bond.a())?;
            Some((id, [left, right]))
        })
        .collect::<Vec<_>>();
    let axes = &axes[axes.len() - 4..];
    let mut editor = skeleton.clone().into_editor();
    let orientations = [
        None,
        Some(AxisOrientation::Clockwise),
        Some(AxisOrientation::CounterClockwise),
        Some(AxisOrientation::Clockwise),
    ];
    for (&(axis, [left, right]), orientation) in axes.iter().zip(orientations) {
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::Axis(
                AxisStereo::new(
                    axis,
                    [StereoCarrier::Atom(left), StereoCarrier::Atom(right)],
                    orientation,
                ),
            )))
            .unwrap();
    }
    // One tetrahedral center and one double bond lose their orientation.
    let elements = editor
        .stereo_elements()
        .map(|(id, element)| (id, element.clone()))
        .collect::<Vec<_>>();
    let tetrahedral = elements
        .iter()
        .filter(|(_, element)| matches!(element.kind, StereoElementKind::Tetrahedral(_)))
        .map(|(id, _)| *id)
        .collect::<Vec<_>>();
    let double = elements
        .iter()
        .filter(|(_, element)| matches!(element.kind, StereoElementKind::DoubleBond(_)))
        .map(|(id, _)| *id)
        .collect::<Vec<_>>();
    let axial = elements
        .iter()
        .filter(|(_, element)| matches!(element.kind, StereoElementKind::Axis(_)))
        .map(|(id, _)| *id)
        .collect::<Vec<_>>();
    assert_eq!((tetrahedral.len(), double.len(), axial.len()), (4, 4, 4));
    for id in [tetrahedral[2], double[3]] {
        let mut element = editor.stereo_element(id).unwrap().clone();
        match &mut element.kind {
            StereoElementKind::Tetrahedral(stereo) => stereo.orientation = None,
            StereoElementKind::DoubleBond(stereo) => stereo.orientation = None,
            _ => unreachable!("a tetrahedral center or a double bond"),
        }
        editor.replace_stereo_element(id, element).unwrap();
    }
    for (kind, members) in [
        (StereoGroupKind::Absolute, vec![tetrahedral[0]]),
        (StereoGroupKind::Relative, vec![tetrahedral[1]]),
        (StereoGroupKind::Racemic, vec![tetrahedral[3], double[0]]),
        (StereoGroupKind::And, vec![double[1], axial[0]]),
        (StereoGroupKind::Or, vec![axial[1]]),
    ] {
        editor
            .add_stereo_group(StereoGroup::new(kind, members))
            .unwrap();
    }
    // Zero, quadruple, and dative bonds, charges, and radicals.
    let rhenium = || Atom::new(Element::from_symbol("Re").unwrap());
    let last = AtomIndex::new(u32::try_from(skeleton.atom_count()).unwrap() - 1);
    let first_metal = editor.add_atom(rhenium().with_formal_charge(-1)).unwrap();
    editor.add_bond(last, first_metal, BondOrder::Zero).unwrap();
    let second_metal = editor.add_atom(rhenium()).unwrap();
    editor
        .add_bond(first_metal, second_metal, BondOrder::Quadruple)
        .unwrap();
    let donor = editor
        .add_atom(
            Atom::new(Element::from_symbol("N").unwrap())
                .with_formal_charge(1)
                .with_hydrogens(ImplicitHydrogens::Fixed(3)),
        )
        .unwrap();
    editor
        .add_bond(donor, second_metal, BondOrder::Dative)
        .unwrap();
    for radical in [AtomRadical::new(1, Some(2)), AtomRadical::new(2, None)] {
        let atom = editor
            .add_atom(
                Atom::new(carbon)
                    .with_radical(radical)
                    .with_hydrogens(ImplicitHydrogens::Fixed(2)),
            )
            .unwrap();
        editor
            .add_bond(second_metal, atom, BondOrder::Single)
            .unwrap();
    }
    let (mut topology, _) = editor.finish().unwrap();
    let codes = topology
        .stereo_elements()
        .map(|(_, element)| match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                format!("{:?} {:?}", stereo.orientation, stereo.carriers)
            }
            StereoElementKind::DoubleBond(stereo) => format!("{:?}", stereo.orientation),
            StereoElementKind::Axis(stereo) => format!("{:?}", stereo.orientation),
            _ => String::new(),
        })
        .collect::<Vec<_>>()
        .join(" ");
    for code in [
        "Clockwise",
        "CounterClockwise",
        "Together",
        "Opposite",
        "ImplicitHydrogen",
        "ImplicitLonePair",
    ] {
        assert!(
            codes.contains(code),
            "no stereo element has {code}: {codes}"
        );
    }
    assert_eq!(topology.stereo_groups().count(), 5);
    let mut properties = topology.properties_mut();
    properties
        .owner_mut()
        .insert("checked", PropertyValue::Bool(false))
        .unwrap();
    properties
        .atoms_mut()
        .set_value(
            "rank",
            AtomIndex::new(2),
            Some(PropertyValue::Int(i64::MIN)),
        )
        .unwrap();
    topology
}

/// Butane with its first bond moved to the third carbon, so its bonds are
/// not in atom order, and real properties in bohr and picometres.
fn rewired_topology() -> Topology {
    let mut editor = smiles::read("CCCC").unwrap().into_editor();
    editor
        .set_bond_endpoints(BondIndex::new(0), AtomIndex::new(0), AtomIndex::new(2))
        .unwrap();
    let (mut topology, _) = editor.finish().unwrap();
    let bond = topology.bond(BondIndex::new(0)).unwrap();
    assert_eq!((bond.a(), bond.b()), (AtomIndex::new(0), AtomIndex::new(2)));
    let mut properties = topology.properties_mut();
    properties
        .owner_mut()
        .insert("spacing", PropertyValue::real(1.5).unwrap())
        .unwrap();
    properties
        .atoms_mut()
        .set_value(
            "reach",
            AtomIndex::new(2),
            Some(PropertyValue::real(0.5).unwrap()),
        )
        .unwrap();
    topology
}

/// Two allenes, one with an unknown configuration, and a hexatriene's
/// cis/trans on its middle bond.
fn cumulene_topology() -> Topology {
    let mut editor = smiles::read("CC=[C@]=CC/C=C=C=C/CC=[C@@]=C(F)C")
        .unwrap()
        .into_editor();
    let (id, mut element) = editor
        .stereo_elements()
        .filter(|(_, element)| matches!(element.kind, StereoElementKind::Allene(_)))
        .map(|(id, element)| (id, element.clone()))
        .next_back()
        .unwrap();
    let StereoElementKind::Allene(stereo) = &mut element.kind else {
        unreachable!("an allene");
    };
    stereo.orientation = None;
    editor.replace_stereo_element(id, element).unwrap();
    let (topology, _) = editor.finish().unwrap();
    assert_eq!(topology.stereo_elements().count(), 3);
    topology
}

/// Methane with a string property longer than a block.
fn long_string_topology() -> Topology {
    let mut topology = smiles::read("C").unwrap();
    let text = "0123456789abcdef".repeat(4_200);
    topology
        .properties_mut()
        .owner_mut()
        .insert("notes", PropertyValue::String(text))
        .unwrap();
    topology
}
