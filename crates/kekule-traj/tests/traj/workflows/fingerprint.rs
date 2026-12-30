//! Version 1 of the trajectory fingerprint: fixed inputs give the fixed
//! bytes of `tests/fixtures/traj/fingerprint-v1.tsv`, which an independent
//! implementation of `docs/trajectory-fingerprint.md` computed. Neither the
//! inputs below nor the fixture change; a new version gets its own fixture.

use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, UNIX_EPOCH};

use kekule_traj::io::TrajectoryFileFingerprint;

/// The modification time of every input file, in whole seconds after the
/// Unix epoch, which every file system stores exactly.
const MODIFIED_SECONDS: u64 = 1_700_000_000;

/// A scratch directory removed on drop.
struct Directory(PathBuf);

impl Directory {
    fn new() -> Self {
        static SEQUENCE: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "kekule-fingerprint-{}-{}",
            std::process::id(),
            SEQUENCE.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for Directory {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

/// `length` bytes of xorshift64 from `seed`: bits 32 to 39 of each state.
fn pattern(length: usize, seed: u64) -> Vec<u8> {
    let mut state = seed;
    (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 32) as u8
        })
        .collect()
}

/// A file of `length` bytes that starts with a DCD header record's marker
/// and `CORD`, then the pattern of `seed`.
fn dcd(marker: [u8; 4], length: usize, seed: u64) -> Vec<u8> {
    let mut bytes = marker.to_vec();
    bytes.extend_from_slice(b"CORD");
    bytes.extend(pattern(length - 8, seed));
    bytes
}

/// Every input of the fixture, by its case name.
fn inputs() -> Vec<(&'static str, Vec<u8>)> {
    let mut inputs = vec![
        ("empty", Vec::new()),
        ("one byte", vec![0x2a]),
        ("whole at the limit", pattern(262_144, 1)),
        ("first sampled size", pattern(262_145, 2)),
        ("sampled", pattern(3_000_017, 3)),
        (
            "dcd little-endian sampled",
            dcd([0x54, 0, 0, 0], 300_000, 4),
        ),
        ("dcd big-endian whole", dcd([0, 0, 0, 0x54], 100, 5)),
        ("dcd too short to mask", b"\x54\x00\x00\x00COR".to_vec()),
    ];
    for name in [
        "mdanalysis-2.9.0-three-atoms.dcd",
        "mdanalysis-2.9.0-three-atoms.trr",
        "mdanalysis-2.9.0-twelve-atoms.xtc",
        "ase-3.26.0-water.xyz",
    ] {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/traj")
            .join(name);
        inputs.push((name, fs::read(path).unwrap()));
    }
    inputs
}

/// One line of the fixture.
struct Expected {
    size: u64,
    content_hash: u64,
    text: String,
}

/// The fixture's lines by case name, in file order.
fn expected() -> Vec<(String, Expected)> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/traj/fingerprint-v1.tsv");
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let [name, size, hash, text] = line
                .trim_end_matches('\r')
                .split('\t')
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            let expected = Expected {
                size: size.parse().unwrap(),
                content_hash: u64::from_str_radix(hash, 16).unwrap(),
                text: text.to_owned(),
            };
            (name.to_owned(), expected)
        })
        .collect()
}

fn fingerprint_of(directory: &Directory, name: &str, bytes: &[u8]) -> TrajectoryFileFingerprint {
    let path = directory.0.join(name);
    fs::write(&path, bytes).unwrap();
    File::options()
        .write(true)
        .open(&path)
        .unwrap()
        .set_modified(UNIX_EPOCH + Duration::from_secs(MODIFIED_SECONDS))
        .unwrap();
    TrajectoryFileFingerprint::of_path(&path).unwrap()
}

#[test]
fn fixed_inputs_give_the_frozen_fingerprints() {
    let directory = Directory::new();
    let expected = expected();
    let inputs = inputs();
    for (name, bytes) in &inputs {
        let (_, expected) = expected
            .iter()
            .find(|(case, _)| case == name)
            .unwrap_or_else(|| panic!("the fixture has no case {name:?}"));
        let fingerprint = fingerprint_of(&directory, name, bytes);
        assert_eq!(fingerprint.byte_count(), expected.size, "{name}");
        assert_eq!(fingerprint.content_hash(), expected.content_hash, "{name}");
        assert_eq!(
            fingerprint.modified(),
            Some(UNIX_EPOCH + Duration::from_secs(MODIFIED_SECONDS)),
            "{name}"
        );
        assert_eq!(fingerprint.to_string(), expected.text, "{name}");
        assert_eq!(
            expected.text.parse::<TrajectoryFileFingerprint>().unwrap(),
            fingerprint,
            "{name}"
        );
    }
    // Two more cases are encodings alone.
    assert_eq!(expected.len(), inputs.len() + 2);
}

#[test]
fn frozen_encodings_decode_to_their_fields() {
    let expected = expected();
    let decoded = |name: &str| {
        let (_, expected) = expected.iter().find(|(case, _)| case == name).unwrap();
        let fingerprint = expected.text.parse::<TrajectoryFileFingerprint>().unwrap();
        assert_eq!(fingerprint.to_string(), expected.text);
        assert_eq!(
            hex(&fingerprint.to_bytes()),
            expected.text,
            "the text is the bytes"
        );
        assert_eq!(fingerprint.byte_count(), expected.size);
        assert_eq!(fingerprint.content_hash(), expected.content_hash);
        fingerprint
    };
    assert_eq!(decoded("no modification time").modified(), None);
    assert_eq!(
        decoded("before the epoch").modified(),
        Some(UNIX_EPOCH - Duration::from_nanos(1_500_000_000_123))
    );
}

#[test]
fn dcd_frame_counts_are_not_content() {
    let directory = Directory::new();
    let original = dcd([0x54, 0, 0, 0], 300_000, 4);
    let recorded = fingerprint_of(&directory, "original.dcd", &original);
    let mut counted = original.clone();
    counted[8..12].copy_from_slice(&7_u32.to_le_bytes());
    counted[20..24].copy_from_slice(&700_u32.to_le_bytes());
    let recounted = fingerprint_of(&directory, "counted.dcd", &counted);
    assert_eq!(recounted, recorded);
    // The bytes between the two fields are content.
    let mut changed = original;
    changed[12] ^= 1;
    let changed = fingerprint_of(&directory, "changed.dcd", &changed);
    assert!(!changed.same_content(&recorded));
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}
