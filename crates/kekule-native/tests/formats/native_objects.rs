//! Streams of several native objects, and the Kekule version a file states.

use std::io::{Error, Read};

use kekule_chem::smiles;
use kekule_core::diagnostics::DiagnosticKind;
use kekule_core::structure::{Positions, Structure};
use kekule_native::native::{self, NativeKind, NativeReadErrorKind, NativeReadOptions};

use super::native_versions::{chunk, resealed};

fn structure() -> Structure {
    Structure::new(smiles::read("O").unwrap(), Positions::zeros(1)).unwrap()
}

/// A topology and a structure, and the offset of the second.
fn stream() -> (Vec<u8>, usize) {
    let mut stream = native::write(&smiles::read("CCO").unwrap()).unwrap();
    let second = stream.len();
    native::write_to(&mut stream, &structure()).unwrap();
    (stream, second)
}

#[test]
fn a_stream_gives_its_objects_and_ends() {
    let (stream, _) = stream();
    let mut objects = native::objects(stream.as_slice());
    let first = objects.next().unwrap().unwrap();
    assert_eq!(first.into_topology().unwrap().atom_count(), 3);
    let second = objects.next().unwrap().unwrap();
    assert_eq!(second.into_structure().unwrap(), structure());
    assert!(objects.next().is_none());
    assert!(objects.next().is_none());

    assert!(native::objects(&b""[..]).next().is_none());
}

#[test]
fn input_cut_inside_an_object_is_an_error_located_in_the_stream() {
    let (stream, second) = stream();
    for len in second + 1..stream.len() {
        let mut objects = native::objects(&stream[..len]);
        assert!(objects.next().unwrap().is_ok());
        let error = objects.next().unwrap().unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::Syntax, "{error}");
        assert!(error.byte_offset().unwrap() >= second as u64, "{error}");
        assert!(objects.next().is_none(), "an error ends the stream");
    }

    let mut trailing = stream[..second].to_vec();
    trailing.extend_from_slice(b"no object");
    let error = native::objects(trailing.as_slice())
        .nth(1)
        .unwrap()
        .unwrap_err();
    assert_eq!(
        error.format_detail::<NativeReadErrorKind>(),
        Some(&NativeReadErrorKind::Magic)
    );
    assert_eq!(error.byte_offset(), Some(second as u64 + 8));
}

#[test]
fn limits_hold_for_each_object() {
    let (stream, second) = stream();
    let options = |max_input_bytes| NativeReadOptions {
        max_input_bytes,
        ..Default::default()
    };
    let longest = second.max(stream.len() - second);
    let read =
        |max| native::objects_with(stream.as_slice(), &options(max)).collect::<Result<Vec<_>, _>>();
    assert_eq!(read(longest).unwrap().len(), 2);
    assert_eq!(read(longest - 1).unwrap_err().kind(), DiagnosticKind::Limit);

    let mut none = native::objects_with(&b""[..], &options(0));
    assert_eq!(
        none.next().unwrap().unwrap_err().kind(),
        DiagnosticKind::Limit
    );
    assert!(none.next().is_none());
}

#[test]
fn a_failing_reader_ends_the_stream() {
    struct Failing;
    impl Read for Failing {
        fn read(&mut self, _: &mut [u8]) -> std::io::Result<usize> {
            Err(Error::other("unplugged"))
        }
    }
    let one = native::write(&structure()).unwrap();
    let mut objects = native::objects(one.as_slice().chain(Failing));
    assert!(objects.next().unwrap().is_ok());
    let error = objects.next().unwrap().unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Io);
    assert_eq!(error.byte_offset(), Some(one.len() as u64));
    assert!(objects.next().is_none());
}

#[test]
fn a_file_states_the_kekule_version_that_wrote_it() {
    let version = env!("CARGO_PKG_VERSION");
    let bytes = native::write(&structure()).unwrap();
    let inspection = native::inspect(bytes.as_slice()).unwrap();
    assert_eq!(inspection.writer_version.as_deref(), Some(version));
    let text = inspection.to_string();
    let first = text.lines().next().unwrap();
    assert!(
        first.ends_with(&format!(", written by Kekule {version}.")),
        "{text}"
    );

    // Inspection names the writer of a format version the reader refuses.
    let mut newer = bytes.clone();
    newer[8] = 99;
    let newer = resealed(newer);
    assert!(native::read(newer.as_slice()).is_err());
    let inspection = native::inspect(newer.as_slice()).unwrap();
    assert_eq!(inspection.writer_version.as_deref(), Some(version));
}

#[test]
fn reading_does_not_depend_on_the_stated_kekule_version() {
    let bytes = native::write(&structure()).unwrap();
    let start = chunk(&bytes, b"kver");
    let end = chunk(&bytes, b"TOPO");
    let with = |payload: &[u8]| {
        let mut file = bytes[..start].to_vec();
        file.extend_from_slice(b"kver");
        if !payload.is_empty() {
            file.extend_from_slice(&(payload.len() as u32).to_le_bytes());
            file.extend_from_slice(payload);
        }
        file.extend_from_slice(&[0; 4]);
        file.extend_from_slice(&bytes[end..]);
        resealed(file)
    };
    let stated = |text: &[u8]| [&(text.len() as u32).to_le_bytes(), text].concat();
    let long = [b'9'; 65];
    for (payload, version) in [
        (stated(b"9.8.7-rc.1"), Some("9.8.7-rc.1")),
        // A later field after the version.
        ([stated(b"9.8.7"), vec![0; 100]].concat(), Some("9.8.7")),
        (
            stated(&long[..64]),
            Some(std::str::from_utf8(&long[..64]).unwrap()),
        ),
        (stated(&long), None),
        (stated(b""), None),
        (stated(b"1.0\n\x1b[2J"), None),
        (vec![255; 4], None),
        (vec![5, 0], None),
        (Vec::new(), None),
    ] {
        let file = with(&payload);
        let object = native::read(file.as_slice()).unwrap();
        assert_eq!(object.kind(), NativeKind::Structure);
        assert_eq!(object.into_structure().unwrap(), structure());
        let inspection = native::inspect(file.as_slice()).unwrap();
        assert!(inspection.is_intact());
        assert_eq!(inspection.writer_version.as_deref(), version);
    }

    let without = resealed([&bytes[..start], &bytes[end..]].concat());
    assert!(native::read(without.as_slice()).is_ok());
    let inspection = native::inspect(without.as_slice()).unwrap();
    assert_eq!(inspection.writer_version, None);
}
