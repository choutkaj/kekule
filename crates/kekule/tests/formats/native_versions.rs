//! Native fixture files of every generation.
//!
//! `tests/fixtures/native/<generation>/` holds the files of one fixture
//! generation: `v1/`, then `v1-2/`, `v1-3/`, and so on. A builder here gives
//! the object of each file. Builders built by hand must keep giving the
//! newest files; builders that run perception or interpretation serve only
//! to record files.
//!
//! A generation whose folder holds a `RELEASED` file is frozen: its files
//! are never written again. Until a generation is released, a layout change
//! or a new or edited fixture rewrites its files and their fuzz seeds:
//! `cargo test -p kekule --test formats native_versions::record -- --ignored`,
//! then `cargo test -p kekule --lib record_every_issue -- --ignored`. Once
//! the newest generation is released, the same commands record the next one.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use kekule::clustering::Clustering;
use kekule::diagnostics::{DiagnosticKind, FormatErrorDetail};
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::molecule::{
    Atom, AtomId, AtomRadical, BondId, BondOrder, Element, ImplicitHydrogens, Molecule,
};
use kekule::native::{
    self, NativeKind, NativeObject, NativeReadOptions, NativeSource, NativeWriteOptions,
    StructureSetDescription, NATIVE_FORMAT_OLDEST, NATIVE_FORMAT_VERSION,
};
use kekule::pdb;
use kekule::perception::aromaticity::AromaticityModel;
use kekule::perception::rings::{RingBasisModel, RingBasisState, RingMembership, RingSet};
use kekule::perception::valence::{ValenceModel, ValenceValidation};
use kekule::perception::Perception;
use kekule::properties::{PropertyColumn, PropertyKey, PropertyTable, PropertyValue};
use kekule::smiles;
use kekule::statistics::Weights;
use kekule::stereo::{
    AxisOrientation, AxisStereo, StereoCarrier, StereoDescriptor, StereoElement, StereoElementKind,
    StereoGroup, StereoGroupKind,
};
use kekule::structure::{
    Forces, Geometry, GeometryIndex, Order, Positions, Sampling, Structure, StructureSet,
    ThermodynamicState, TimeAxis, Velocities,
};
use kekule::topology::{
    AtomSiteMetadata, InstanceAtomId, MoleculeClass, ResidueClass, Topology, TopologyBuilder,
};
use kekule::units::{
    Quantity, Unit, ANGSTROM, BAR, DALTON, DEGREE, ELEMENTARY_CHARGE, KELVIN, KILOJOULE_PER_MOLE,
    KILOJOULE_PER_MOLE_PER_NANOMETER, NANOMETER, NANOMETER_PER_PICOSECOND, PICOSECOND,
    SQUARE_ANGSTROM,
};

use super::support::fixture;

/// One fixture file: its name, the kind, whether it stores perception, how
/// its bytes are built, and what reading them gives.
struct Fixture {
    name: &'static str,
    kind: NativeKind,
    perception: bool,
    build: Build,
    reads: Reads,
}

/// How a fixture's bytes are built.
enum Build {
    /// By hand: the builder keeps giving the newest file.
    Stable(fn() -> Vec<u8>),
    /// By perception or interpretation, whose output may change: the builder
    /// only records new files.
    Recorded(fn() -> Vec<u8>),
    /// By the unit test `record_every_issue`, from a report that only the
    /// crate can build.
    Unit,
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
        perception: true,
        build: Build::Stable(build),
        reads: Reads::Itself,
    }
}

const fn recorded(name: &'static str, kind: NativeKind, build: fn() -> Vec<u8>) -> Fixture {
    Fixture {
        name,
        kind,
        perception: true,
        build: Build::Recorded(build),
        reads: Reads::Itself,
    }
}

const FIXTURES: &[Fixture] = &[
    stable("molecule", NativeKind::Molecule, || {
        write(&perceived_molecule(), true)
    }),
    Fixture {
        perception: false,
        ..stable("molecule_plain", NativeKind::Molecule, || {
            write(&plain_molecule(), false)
        })
    },
    recorded("molecule_perceived", NativeKind::Molecule, || {
        write(&fully_perceived_molecule(), true)
    }),
    stable("molecule_codes", NativeKind::Molecule, || {
        write(&coded_molecule(), true)
    }),
    stable("molecule_rewired", NativeKind::Molecule, || {
        write(&rewired_molecule(), true)
    }),
    stable("molecule_long_string", NativeKind::Molecule, || {
        write(&long_string_molecule(), true)
    }),
    stable("molecule_cumulenes", NativeKind::Molecule, || {
        write(&cumulene_molecule(), true)
    }),
    stable("topology", NativeKind::Topology, || {
        write(&topology(), true)
    }),
    stable("topology_classes", NativeKind::Topology, || {
        write(&classified_topology(), true)
    }),
    stable("structure", NativeKind::Structure, || {
        write(&structure(), true)
    }),
    recorded(
        "interpreted_structure",
        NativeKind::StructureInterpretation,
        || {
            let interpretation = pdb_entry(false).interpret(Default::default()).unwrap();
            write(&interpretation, true)
        },
    ),
    recorded(
        "interpreted_structure_assemblies",
        NativeKind::StructureInterpretation,
        || {
            let interpretation = pdb_assemblies_and_alternates()
                .interpret(Default::default())
                .unwrap();
            let report = interpretation.report();
            assert!(!report.assemblies().is_empty());
            assert!(!report.alternate_locations().is_empty());
            write(&interpretation, true)
        },
    ),
    Fixture {
        name: "interpreted_structure_every_issue",
        kind: NativeKind::StructureInterpretation,
        perception: true,
        build: Build::Unit,
        reads: Reads::Itself,
    },
    stable("structure_set", NativeKind::StructureSet, || {
        write(&structure_set(), true)
    }),
    stable("structure_set_times", NativeKind::StructureSet, || {
        write(&structure_set_times(), true)
    }),
    stable("structure_set_time_steps", NativeKind::StructureSet, || {
        write(&structure_set_time_steps(), true)
    }),
    stable("structure_set_steps", NativeKind::StructureSet, || {
        write(&structure_set_steps(), true)
    }),
    stable("structure_set_columns", NativeKind::StructureSet, || {
        write(&structure_set_columns(), true)
    }),
    stable("structure_set_sampling", NativeKind::StructureSet, || {
        write(&structure_set_sampling(), true)
    }),
    recorded(
        "interpreted_structure_set",
        NativeKind::StructureSetInterpretation,
        || {
            let interpretation = pdb_entry(true)
                .interpret_structure_set(Default::default())
                .unwrap();
            write(&interpretation, true)
        },
    ),
    stable(
        "structure_set_description",
        NativeKind::StructureSet,
        || write(&structure_set_description(), true),
    ),
    stable(
        "structure_set_description_columns",
        NativeKind::StructureSet,
        || write(&structure_set_description_columns(), true),
    ),
    stable("weights", NativeKind::Weights, || {
        write(&given_weights(), true)
    }),
    stable("weights_equal", NativeKind::Weights, || {
        write(&Weights::equal(3), true)
    }),
    stable("weights_untempered", NativeKind::Weights, || {
        write(&untempered_weights(), true)
    }),
    stable("weights_boltzmann", NativeKind::Weights, || {
        write(&boltzmann_weights(), true)
    }),
    stable("weights_bias", NativeKind::Weights, || {
        write(&bias_weights(), true)
    }),
    stable("clustering", NativeKind::Clustering, || {
        write(&clustering(), true)
    }),
    Fixture {
        reads: Reads::Same("molecule"),
        ..stable("unknown_ancillary_chunks", NativeKind::Molecule, || {
            with_unknown_chunks(*b"xtra")
        })
    },
    Fixture {
        reads: Reads::Refused("The input holds a \"Xtra\" chunk written by a newer Kekule."),
        ..stable("unknown_critical_chunk", NativeKind::Molecule, || {
            with_unknown_chunks(*b"Xtra")
        })
    },
    Fixture {
        reads: Reads::Same("molecule"),
        ..stable("trailing_bytes", NativeKind::Molecule, with_trailing_bytes)
    },
    Fixture {
        reads: Reads::Refused("The input is in an early pre-release Kekule format"),
        ..stable("pre_release", NativeKind::Molecule, pre_release)
    },
];

fn write<'a>(source: impl Into<NativeSource<'a>>, perception: bool) -> Vec<u8> {
    native::write(
        source,
        NativeWriteOptions::default().with_perception(perception),
    )
    .unwrap()
}

/// Encodes a decoded object again with the current writer.
fn encode(object: &NativeObject, perception: bool) -> Vec<u8> {
    match object {
        NativeObject::Molecule(value) => write(value.as_ref(), perception),
        NativeObject::Topology(value) => write(value, perception),
        NativeObject::Structure(value) => write(value, perception),
        NativeObject::StructureInterpretation(value) => write(value.as_ref(), perception),
        NativeObject::StructureSet(value) => write(value, perception),
        NativeObject::StructureSetInterpretation(value) => write(value.as_ref(), perception),
        NativeObject::StructureSetDescription(value) => write(value.as_ref(), perception),
        NativeObject::Weights(value) => write(value.as_ref(), perception),
        NativeObject::Clustering(value) => write(value.as_ref(), perception),
        _ => unreachable!("every kind is listed"),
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
    let decoded = native::read(bytes, NativeReadOptions::default())
        .unwrap_or_else(|error| panic!("{label}: {error}"));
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

/// Frozen files that hold older content than the newest file of their
/// fixture, from before their generation froze: `interpreted_structure_every_issue`
/// without the issue kinds added since, and molecules with descriptors of CIP
/// revision 1. Each reads, and its object encodes and decodes unchanged.
/// A fixture whose content changes after its generation froze is a new
/// fixture, so this list does not grow.
const OLDER_CONTENT: &[(&str, &str)] = &[
    ("v1", "interpreted_structure_every_issue"),
    ("v1", "molecule_codes"),
    ("v1", "molecule_perceived"),
    ("v1-2", "molecule_codes"),
    ("v1-2", "molecule_perceived"),
];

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
                    let error = native::read(bytes.as_slice(), NativeReadOptions::default())
                        .expect_err(&label);
                    assert_eq!(error.kind(), DiagnosticKind::Unsupported, "{label}");
                    assert!(error.to_string().contains(message), "{label}: {error}");
                    continue;
                }
            };
            let encoded = encode(&decode(&bytes, fixture, &label), fixture.perception);
            if OLDER_CONTENT.contains(&(generation_name(generation).as_str(), name)) {
                let again = encode(&decode(&encoded, fixture, &label), fixture.perception);
                assert!(again == encoded, "{label} does not encode stably");
                continue;
            }
            if encoded != read(newest, expected.name) {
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
                build() == read(generation, fixture.name),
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
        NativeKind::Molecule,
        NativeKind::Topology,
        NativeKind::Structure,
        NativeKind::StructureInterpretation,
        NativeKind::StructureSet,
        NativeKind::StructureSetInterpretation,
        NativeKind::Weights,
        NativeKind::Clustering,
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
        b"MOLE", b"pval", b"prng", b"paro", b"pcnj", b"pres", b"pcip", b"TOPO", b"GEOM", b"SSET",
        b"GEXT", b"REPT", b"WGHT", b"CLST", b"KEND",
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
/// previous generation holds is that file encoded by the current writer,
/// unless the file holds older content.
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
            Build::Unit => continue,
            Build::Stable(build) => build(),
            Build::Recorded(build) => match previous {
                Some(previous)
                    if path(previous, fixture.name).is_file()
                        && !OLDER_CONTENT
                            .contains(&(generation_name(previous).as_str(), fixture.name)) =>
                {
                    let bytes = read(previous, fixture.name);
                    let label = format!("{}/{}", generation_name(previous), fixture.name);
                    encode(&decode(&bytes, fixture, &label), fixture.perception)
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
fn chunk(bytes: &[u8], tag: &[u8; 4]) -> usize {
    chunks(bytes)
        .iter()
        .find(|chunk| &chunk.tag == tag)
        .expect("the file holds the chunk")
        .offset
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

/// The `molecule` file with a chunk tagged `tag` before its first chunk,
/// between its chunks, and before its end marker.
fn with_unknown_chunks(tag: [u8; 4]) -> Vec<u8> {
    let bytes = write(&perceived_molecule(), true);
    let unknown = unknown_chunk(tag);
    let mut places = [13, chunk(&bytes, b"pval"), bytes.len() - 8];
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

/// The `molecule` file with bytes a newer Kekule might write after the
/// fields of its `MOLE` chunk, in a block of their own.
fn with_trailing_bytes() -> Vec<u8> {
    let bytes = write(&perceived_molecule(), true);
    // The `MOLE` chunk ends with a zero length before the `pval` chunk.
    let end = chunk(&bytes, b"pval") - 4;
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
    file.extend_from_slice(&write(&perceived_molecule(), true)[13..]);
    file
}

#[test]
fn hand_built_files_read_as_stated() {
    let molecule = write(&perceived_molecule(), true);
    let read = |bytes: &[u8]| native::read(bytes, NativeReadOptions::default());
    for tag in [*b"xtra", *b"xTRA", *b"xxxx"] {
        let decoded = read(&with_unknown_chunks(tag)).unwrap();
        assert!(encode(&decoded, true) == molecule);
    }
    let error = read(&with_unknown_chunks(*b"Xtra")).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert_eq!(
        error.detail(),
        Some(&FormatErrorDetail::NativeChunk { tag: *b"Xtra" })
    );
    assert_eq!(
        error.to_string(),
        "Cannot parse the native input at byte 17. The input holds a \"Xtra\" chunk written by \
         a newer Kekule. Update Kekule to read it."
    );
    let error = read(&pre_release()).unwrap_err();
    assert_eq!(error.detail(), Some(&FormatErrorDetail::NativePreRelease));
    assert_eq!(
        error.to_string(),
        "Cannot parse the native input at byte 8. The input is in an early pre-release Kekule \
         format that is no longer read."
    );
}

// The objects the files hold.

fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}

/// Phenol with valence, ring, and aromaticity perception installed as
/// stated, and properties at every molecule scope.
fn perceived_molecule() -> Molecule {
    let mut molecule = smiles::to_molecules("OC1=CC=CC=C1").unwrap().remove(0);
    let ring = (1..7).map(AtomId::new).collect::<Vec<_>>();
    let ring_bonds = (1..7).map(BondId::new).collect::<Vec<_>>();
    let hydrogens = [(0, 1), (1, 0), (2, 1), (3, 1), (4, 1), (5, 1), (6, 1)]
        .map(|(atom, count)| (AtomId::new(atom), count));
    let mut flags = vec![true; 7];
    flags[0] = false;
    let perception = Perception::builder()
        .with_valence(
            ValenceModel::RdkitLike,
            ValenceValidation::Strict,
            hydrogens.to_vec(),
        )
        .unwrap()
        .with_rings(RingMembership::from_flags(flags.clone(), flags), None)
        .with_aromaticity(AromaticityModel::RdkitLike, ring, ring_bonds)
        .unwrap()
        .build();
    molecule.install_perception(perception).unwrap();
    let mut properties = molecule.properties_mut();
    properties
        .owner_mut()
        .insert(key("mass"), PropertyValue::real(94.11, DALTON).unwrap())
        .unwrap();
    properties
        .owner_mut()
        .insert(key("name"), PropertyValue::String("phenol".into()))
        .unwrap();
    properties
        .atoms_mut()
        .set_value(
            key("charge"),
            AtomId::new(0),
            Some(PropertyValue::real(-0.5, ELEMENTARY_CHARGE).unwrap()),
        )
        .unwrap();
    properties
        .bonds_mut()
        .set_value(
            key("rotatable"),
            BondId::new(0),
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    molecule
}

/// Zwitterionic alanine with a stereocenter, an isotope, and an atom map,
/// stored without perception.
fn plain_molecule() -> Molecule {
    let mut molecule = smiles::to_molecules("[13CH3:5][C@H]([NH3+])C(=O)[O-]")
        .unwrap()
        .remove(0);
    molecule
        .properties_mut()
        .owner_mut()
        .insert(key("index"), PropertyValue::Int(-3))
        .unwrap();
    molecule
}

/// A phenylalanine-like zwitterion with two stereo groups and every
/// perception section: valence, rings with their basis, aromaticity,
/// conjugation, resonance, and CIP descriptors.
fn fully_perceived_molecule() -> Molecule {
    let mut molecule = smiles::to_molecules("N[C@@H](Cc1ccccc1)[C@@H](C)C(=O)[O-] |&1:1,o1:9|")
        .unwrap()
        .remove(0);
    molecule.perceive().unwrap();
    kekule::stereo::cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
    assert_eq!(molecule.stereo_groups().count(), 2);
    let perception = molecule.perception();
    assert!(perception.rings().and_then(|rings| rings.basis()).is_some());
    assert!(perception.conjugation().is_some());
    assert!(perception.resonance().is_some());
    assert!(perception.cip().is_some());
    molecule
}

/// Two waters of one definition and an acetate, in an interleaved atom order,
/// with a chain, residues, atom sites, explicit classes, and properties.
fn topology() -> Topology {
    let water = smiles::to_molecules("O").unwrap().remove(0);
    let acetate = smiles::to_molecules("CC(=O)[O-]").unwrap().remove(0);
    let mut builder = TopologyBuilder::new();
    let water_definition = builder.add_molecule_definition(water).unwrap();
    let first = builder.add_instance(water_definition).unwrap();
    let ligand = builder.add_molecule(acetate).unwrap();
    let second = builder.add_instance(water_definition).unwrap();
    builder
        .set_molecule_class(
            kekule::topology::MoleculeDefinitionId::new(1),
            kekule::topology::MoleculeClass::Other,
        )
        .unwrap();
    let atom = |instance, atom| InstanceAtomId::new(instance, AtomId::new(atom));
    let mut order = vec![atom(ligand, 0), atom(second, 0), atom(first, 0)];
    order.extend((1..4).map(|index| atom(ligand, index)));
    builder.set_atom_order(order).unwrap();
    let hierarchy = builder.hierarchy_mut();
    let chain = hierarchy.add_chain("B", Some("A".into())).unwrap();
    let residue = hierarchy
        .add_residue(chain, "ACT", Some(1), Some("101".into()), Some("A".into()))
        .unwrap();
    hierarchy
        .set_residue_class(residue, kekule::topology::ResidueClass::Other)
        .unwrap();
    for index in 0..4 {
        hierarchy
            .add_atom_site(
                residue,
                atom(ligand, index),
                AtomSiteMetadata::default()
                    .with_label_atom_id(Some(format!("C{index}")))
                    .with_type_symbol(Some("C".into())),
            )
            .unwrap();
    }
    let solvent = hierarchy.add_chain("W", None).unwrap();
    for (number, instance) in [(201, second), (200, first)] {
        let residue = hierarchy
            .add_residue(solvent, "HOH", None, Some(number.to_string()), None)
            .unwrap();
        hierarchy
            .add_atom_site(
                residue,
                atom(instance, 0),
                AtomSiteMetadata::default().with_label_atom_id(Some("O".into())),
            )
            .unwrap();
    }
    let mut topology = builder.build().unwrap();
    let mut properties = topology.properties_mut();
    properties
        .owner_mut()
        .insert(key("title"), PropertyValue::String("fixture".into()))
        .unwrap();
    properties
        .molecule_instances_mut()
        .set_value(key("tag"), first, Some(PropertyValue::Int(7)))
        .unwrap();
    properties
        .residues_mut()
        .set_value(
            key("score"),
            residue,
            Some(PropertyValue::real(2.0, ANGSTROM).unwrap()),
        )
        .unwrap();
    topology
}

fn water_topology() -> Arc<Topology> {
    Arc::new(Topology::from_molecules(smiles::to_molecules("O.O").unwrap()).unwrap())
}

fn positions(seed: f64) -> Positions {
    Positions::new(Quantity::new(
        vec![
            Point3::new(seed, -0.0, 1e-300),
            Point3::new(1.0 / 3.0, seed, -2.5),
        ],
        NANOMETER,
    ))
    .unwrap()
}

fn cell() -> PeriodicCell {
    PeriodicCell::new(
        Quantity::new(
            [
                Vector3::new(3.0, 0.0, 0.0),
                Vector3::new(0.1, 3.0, 0.0),
                Vector3::new(0.0, 0.0, 3.0),
            ],
            NANOMETER,
        ),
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
        .set_b_factors(Some(Quantity::new(vec![None, Some(-0.0)], SQUARE_ANGSTROM)))
        .unwrap();
    geometry
        .properties_mut()
        .owner_mut()
        .insert(key("replica"), PropertyValue::Int(4))
        .unwrap();
    geometry
        .set_velocities(Some(
            Velocities::from_vec(Quantity::new(
                vec![Vector3::new(1.0, -2.0, 3.0); 2],
                NANOMETER_PER_PICOSECOND,
            ))
            .unwrap(),
        ))
        .unwrap();
    geometry
        .set_forces(Some(
            Forces::from_vec(Quantity::new(
                vec![Vector3::new(-1.0, 0.5, 1e-300); 2],
                KILOJOULE_PER_MOLE_PER_NANOMETER,
            ))
            .unwrap(),
        ))
        .unwrap();
    geometry
}

fn structure() -> Structure {
    Structure::from_parts(water_topology(), rich_geometry(0.25)).unwrap()
}

/// Three water geometries, the first with every field, in a time order with
/// times and steps, and set properties.
fn structure_set() -> StructureSet {
    let geometries = vec![
        rich_geometry(0.5),
        Geometry::new(positions(1.0)),
        Geometry::new(positions(f64::MIN_POSITIVE)),
    ];
    let mut set = StructureSet::from_geometries(water_topology(), geometries).unwrap();
    set.properties_mut()
        .insert(key("method"), PropertyValue::String("REMD".into()))
        .unwrap();
    let times = Quantity::new(vec![0.0, 0.002, 0.004], PICOSECOND);
    set.set_order(Some(Order::Time(
        TimeAxis::new(Some(times), Some(vec![0, 1, u64::MAX])).unwrap(),
    )))
    .unwrap();
    set
}

/// Three water geometries in a step order.
fn structure_set_steps() -> StructureSet {
    let geometries = [0.75, -1.0, 2.0].map(|seed| Geometry::new(positions(seed)));
    let mut set = StructureSet::from_geometries(water_topology(), Vec::from(geometries)).unwrap();
    set.set_order(Some(Order::Step(vec![u64::MAX, 0, 7])))
        .unwrap();
    set
}

/// Four geometries kept elsewhere, in a coordinate order.
fn structure_set_description() -> StructureSetDescription {
    StructureSetDescription::new(water_topology(), 4)
        .with_properties({
            let mut properties = kekule::properties::OwnerProperties::new();
            properties
                .insert(key("source"), PropertyValue::String("scan.xtc".into()))
                .unwrap();
            properties
        })
        .with_order(Some(Order::Coordinate {
            unit: DEGREE,
            values: vec![-0.0, 30.0, 60.0, 90.0],
        }))
        .unwrap()
}

/// A column of every type, each with a missing cell, for three geometries.
fn columns_table() -> PropertyTable<GeometryIndex> {
    let mut set = StructureSet::from_geometries(
        water_topology(),
        [0.0, 1.0, 2.0].map(|seed| Geometry::new(positions(seed))),
    )
    .unwrap();
    let mut columns = set.columns_mut();
    for (name, column) in [
        (
            "bias",
            PropertyColumn::Real {
                unit: KILOJOULE_PER_MOLE,
                values: vec![Some(-0.0), None, Some(1e-300)],
            },
        ),
        (
            "replica",
            PropertyColumn::Int(vec![None, Some(i64::MIN), Some(3)]),
        ),
        (
            "accepted",
            PropertyColumn::Bool(vec![Some(true), None, Some(false)]),
        ),
        (
            "stage",
            PropertyColumn::String(vec![Some("nvt".into()), Some("npt".into()), None]),
        ),
    ] {
        columns.insert(key(name), column).unwrap();
    }
    set.columns().clone()
}

/// Three water geometries in a step order, with columns.
fn structure_set_columns() -> StructureSet {
    let mut set = structure_set_steps();
    let mut columns = set.columns_mut();
    for (key, column) in columns_table().iter() {
        columns.insert(key.clone(), column.clone()).unwrap();
    }
    set
}

/// The set with columns and a sampling record in the isothermal-isobaric
/// ensemble, which names columns without values.
fn structure_set_sampling() -> StructureSet {
    let mut set = structure_set_columns();
    let state = ThermodynamicState::isothermal_isobaric(
        Quantity::new(298.15, KELVIN),
        Quantity::new(1.01325, BAR),
    )
    .unwrap();
    let sampling = Sampling::new(state)
        .with_from_step(7)
        .with_method("GaMD dual boost")
        .with_potential_energy(key("potential_energy"))
        .unwrap()
        .with_bias([key("bias"), key("bias.dihedral")])
        .unwrap();
    set.set_sampling(Some(sampling)).unwrap();
    set
}

/// Three geometries kept elsewhere, in a step order, with columns.
fn structure_set_description_columns() -> StructureSetDescription {
    StructureSetDescription::new(water_topology(), 3)
        .with_order(Some(Order::Step(vec![10, 20, 30])))
        .unwrap()
        .with_columns(columns_table())
        .unwrap()
}

/// Log weights of four of five geometries kept elsewhere, of either sign, at
/// a temperature.
fn given_weights() -> Weights {
    Weights::given(
        vec![Some(-0.5), None, Some(0.0), Some(1.25), Some(-41.0)],
        Some(Quantity::new(298.15, KELVIN)),
    )
    .unwrap()
}

/// Four geometries with Boltzmann weights of their energy column at 310 K,
/// one without an energy.
fn boltzmann_weights() -> Weights {
    let geometries = [0.5, 1.0, 1.5, 2.0].map(|seed| Geometry::new(positions(seed)));
    let mut set = StructureSet::from_geometries(water_topology(), Vec::from(geometries)).unwrap();
    set.columns_mut()
        .insert(
            key("energy"),
            PropertyColumn::Real {
                unit: KILOJOULE_PER_MOLE,
                values: vec![Some(0.0), Some(2.5), None, Some(-1.25)],
            },
        )
        .unwrap();
    Weights::boltzmann(&set, &key("energy"), Quantity::new(310.0, KELVIN)).unwrap()
}

/// Four geometries of a biased run in the canonical ensemble,
/// sampled from step 500 on, weighted by their boost.
fn bias_weights() -> Weights {
    let geometries = [0.5, 1.0, 1.5, 2.0].map(|seed| Geometry::new(positions(seed)));
    let mut set = StructureSet::from_geometries(water_topology(), Vec::from(geometries)).unwrap();
    set.set_order(Some(Order::Step(vec![0, 500, 1_000, 1_500])))
        .unwrap();
    set.columns_mut()
        .insert(
            key("boost"),
            PropertyColumn::Real {
                unit: KILOJOULE_PER_MOLE,
                values: [3.0, 1.25, 0.5, 2.75].map(Some).to_vec(),
            },
        )
        .unwrap();
    let state = ThermodynamicState::canonical(Quantity::new(300.0, KELVIN)).unwrap();
    let sampling = Sampling::new(state)
        .with_from_step(500)
        .with_bias([key("boost")])
        .unwrap();
    set.set_sampling(Some(sampling)).unwrap();
    Weights::from_bias(&set).unwrap().into_weights()
}

/// Five geometries in two clusters, one geometry in none.
fn clustering() -> Clustering {
    Clustering::new(vec![Some(1), Some(0), None, Some(1), Some(0)], vec![4, 3]).unwrap()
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
    pdb::parse_str(&text, Default::default()).unwrap()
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
    pdb::parse_str(&text, Default::default()).unwrap()
}

/// A molecule with every code of represented chemistry: every bond order,
/// stereo element kind, carrier, orientation, and group kind, a radical with
/// and without a spin, charges, an isotope, fixed hydrogens, and an atom
/// map. Every CIP descriptor and the valence, ring, and aromaticity models
/// the other files lack are installed by hand.
fn coded_molecule() -> Molecule {
    let skeleton = smiles::to_molecules(
        "F/C=C/C=C\\C[C@H](Cl)[C@@H](Br)[C@](F)(I)C[S@@](=O)C/C=C/C/C=C\\[13CH2:4]CCCCC#N",
    )
    .unwrap()
    .remove(0);
    let carbon = Element::from_symbol("C").unwrap();
    let other_neighbor = |atom: AtomId, except: AtomId| {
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
            .add_stereo_element(StereoElement::new(StereoElementKind::Axis(AxisStereo {
                axis,
                carriers: [StereoCarrier::Atom(left), StereoCarrier::Atom(right)],
                orientation,
            })))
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
            .add_stereo_group(StereoGroup { kind, members })
            .unwrap();
    }
    // Zero, quadruple, and dative bonds, charges, and radicals.
    let rhenium = || Atom::new(Element::from_symbol("Re").unwrap());
    let last = AtomId::new(skeleton.atom_count() as u32 - 1);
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
    let mut molecule = editor.finish().unwrap();
    let codes = molecule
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

    let descriptors = [
        (tetrahedral[0], StereoDescriptor::R),
        (tetrahedral[1], StereoDescriptor::S),
        (tetrahedral[2], StereoDescriptor::LowerR),
        (tetrahedral[3], StereoDescriptor::LowerS),
        (double[0], StereoDescriptor::E),
        (double[1], StereoDescriptor::Z),
        (double[2], StereoDescriptor::SeqCis),
        (double[3], StereoDescriptor::SeqTrans),
        (axial[0], StereoDescriptor::M),
        (axial[1], StereoDescriptor::P),
        (axial[2], StereoDescriptor::LowerM),
        (axial[3], StereoDescriptor::LowerP),
    ];
    let atoms = molecule.atom_count();
    let bonds = molecule.bond_count();
    let perception = Perception::builder()
        .with_valence(
            ValenceModel::RdkitLike,
            ValenceValidation::Permissive,
            (0..atoms as u32)
                .map(|atom| (AtomId::new(atom), 0))
                .collect(),
        )
        .unwrap()
        .with_rings(
            RingMembership::from_flags(vec![false; atoms], vec![false; bonds]),
            Some(RingBasisState::with_depth_first_fallback(
                RingBasisModel::FiguerasSssrLike,
                RingSet::from_rings(Vec::new()),
            )),
        )
        .with_aromaticity(AromaticityModel::Mdl, Vec::new(), Vec::new())
        .unwrap()
        .with_cip_descriptors(descriptors.to_vec())
        .unwrap()
        .build();
    molecule.install_perception(perception).unwrap();
    let mut properties = molecule.properties_mut();
    properties
        .owner_mut()
        .insert(key("checked"), PropertyValue::Bool(false))
        .unwrap();
    properties
        .atoms_mut()
        .set_value(
            key("rank"),
            AtomId::new(2),
            Some(PropertyValue::Int(i64::MIN)),
        )
        .unwrap();
    molecule
}

/// Butane with its first bond moved to the third carbon, so that carbon's
/// bonds are not in ascending order, and real properties in units without
/// a symbol and with a symbol the reader does not restore.
fn rewired_molecule() -> Molecule {
    let mut editor = smiles::to_molecules("CCCC")
        .unwrap()
        .remove(0)
        .into_editor();
    editor
        .set_bond_endpoints(BondId::new(0), AtomId::new(0), AtomId::new(2))
        .unwrap();
    let mut molecule = editor.finish().unwrap();
    let neighbors = molecule
        .neighbors(AtomId::new(2))
        .unwrap()
        .collect::<Vec<_>>();
    assert_eq!(neighbors, [1, 3, 0].map(AtomId::new));
    let dimension = ANGSTROM.dimension();
    let unnamed = Unit::new(dimension, 2.0 * ANGSTROM.scale(), None).unwrap();
    let foreign = Unit::new(dimension, 3.0 * ANGSTROM.scale(), Some("3A")).unwrap();
    let mut properties = molecule.properties_mut();
    properties
        .owner_mut()
        .insert(key("spacing"), PropertyValue::real(1.5, unnamed).unwrap())
        .unwrap();
    properties
        .atoms_mut()
        .set_value(
            key("reach"),
            AtomId::new(2),
            Some(PropertyValue::real(0.5, foreign).unwrap()),
        )
        .unwrap();
    molecule
}

/// Two allenes, one with an unknown configuration, and a hexatriene's
/// cis/trans on its middle bond.
fn cumulene_molecule() -> Molecule {
    let molecule = smiles::to_molecules("CC=[C@]=CC/C=C=C=C/CC=[C@@]=C(F)C")
        .unwrap()
        .remove(0);
    let mut editor = molecule.into_editor();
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
    let molecule = editor.finish().unwrap();
    assert_eq!(molecule.stereo_elements().count(), 3);
    molecule
}

/// Methane with a string property longer than a block.
fn long_string_molecule() -> Molecule {
    let mut molecule = smiles::to_molecules("C").unwrap().remove(0);
    let text = "0123456789abcdef".repeat(4_200);
    molecule
        .properties_mut()
        .owner_mut()
        .insert(key("notes"), PropertyValue::String(text))
        .unwrap();
    molecule
}

/// A topology of nine one-atom molecules, eight with each molecule class set
/// explicitly, and of a chain whose residues have each residue class, all
/// but one set explicitly.
fn classified_topology() -> Topology {
    let mut builder = TopologyBuilder::new();
    let classes = [
        MoleculeClass::Protein,
        MoleculeClass::Dna,
        MoleculeClass::Rna,
        MoleculeClass::Carbohydrate,
        MoleculeClass::Water,
        MoleculeClass::Ion,
        MoleculeClass::SmallMolecule,
        MoleculeClass::Other,
    ];
    for (index, symbol) in ["C", "N", "O", "S", "P", "F", "Cl", "Br", "I"]
        .into_iter()
        .enumerate()
    {
        let molecule = smiles::to_molecules(symbol).unwrap().remove(0);
        builder.add_molecule(molecule).unwrap();
        if let Some(&class) = classes.get(index) {
            builder
                .set_molecule_class(
                    kekule::topology::MoleculeDefinitionId::new(index as u32),
                    class,
                )
                .unwrap();
        }
    }
    let hierarchy = builder.hierarchy_mut();
    let chain = hierarchy.add_chain("A", None).unwrap();
    let classes = [
        Some(ResidueClass::AminoAcid),
        Some(ResidueClass::DnaNucleotide),
        Some(ResidueClass::RnaNucleotide),
        Some(ResidueClass::Carbohydrate),
        Some(ResidueClass::Water),
        Some(ResidueClass::Ion),
        Some(ResidueClass::Other),
        None,
    ];
    for (number, class) in classes.into_iter().enumerate() {
        let residue = hierarchy
            .add_residue(chain, "UNK", Some(number as i32 + 1), None, None)
            .unwrap();
        if let Some(class) = class {
            hierarchy.set_residue_class(residue, class).unwrap();
        }
    }
    builder.build().unwrap()
}

/// Two water geometries in a time order with times only, and a sampling
/// record in the canonical ensemble without named columns.
fn structure_set_times() -> StructureSet {
    let geometries = [0.25, 0.5].map(|seed| Geometry::new(positions(seed)));
    let mut set = StructureSet::from_geometries(water_topology(), Vec::from(geometries)).unwrap();
    let times = Quantity::new(vec![0.0, 1.0], PICOSECOND);
    set.set_order(Some(Order::Time(TimeAxis::new(Some(times), None).unwrap())))
        .unwrap();
    let state = ThermodynamicState::canonical(Quantity::new(300.0, KELVIN)).unwrap();
    set.set_sampling(Some(Sampling::new(state))).unwrap();
    set
}

/// Two water geometries in a time order with steps only.
fn structure_set_time_steps() -> StructureSet {
    let geometries = [0.25, 0.5].map(|seed| Geometry::new(positions(seed)));
    let mut set = StructureSet::from_geometries(water_topology(), Vec::from(geometries)).unwrap();
    set.set_order(Some(Order::Time(
        TimeAxis::new(None, Some(vec![5, 10])).unwrap(),
    )))
    .unwrap();
    set
}

/// Log weights of one of two geometries, without a temperature.
fn untempered_weights() -> Weights {
    Weights::given(vec![Some(0.5), None], None).unwrap()
}
