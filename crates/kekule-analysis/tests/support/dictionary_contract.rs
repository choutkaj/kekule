//! What every component dictionary file must keep to, however damaged.
//! Shared by deterministic regressions and the `component_dictionary` fuzz
//! target.

use std::io::Cursor;

use kekule_io::components::{ComponentDictionary, ComponentDictionaryWriter};

const HEADER_BYTES: usize = 12;
const TRAILER_BYTES: usize = 24;

fn crc32(parts: &[&[u8]]) -> u32 {
    let mut crc = u32::MAX;
    for &byte in parts.iter().copied().flatten() {
        crc ^= u32::from(byte);
        for _ in 0..8 {
            crc = (crc >> 1) ^ (0xEDB8_8320 & (crc & 1).wrapping_neg());
        }
    }
    !crc
}

fn number(bytes: &[u8], at: &mut usize) -> Option<usize> {
    let mut value = 0usize;
    for shift in (0..usize::BITS).step_by(7) {
        let byte = *bytes.get(*at)?;
        *at += 1;
        value |= usize::from(byte & 0x7F).checked_shl(shift)?;
        if byte & 0x80 == 0 {
            return Some(value);
        }
    }
    None
}

fn skip_text(bytes: &[u8], at: &mut usize) -> Option<()> {
    let length = number(bytes, at)?;
    *at = at.checked_add(length).filter(|&end| end <= bytes.len())?;
    Some(())
}

/// Corrects the checksums of a changed file as far as its structure can be
/// followed, so that the changes reach the decoder behind them.
pub(crate) fn seal(file: &mut [u8]) {
    let Some(trailer) = file.len().checked_sub(TRAILER_BYTES) else {
        return;
    };
    let word = |at: usize| u64::from_le_bytes(file[at..at + 8].try_into().unwrap());
    let Some(directory) = usize::try_from(word(trailer))
        .ok()
        .filter(|&start| (HEADER_BYTES..=trailer).contains(&start))
    else {
        return;
    };
    let _ = seal_records(file, directory, trailer);
    let sum = crc32(&[&file[..HEADER_BYTES], &file[directory..trailer]]);
    file[trailer + 16..trailer + 20].copy_from_slice(&sum.to_le_bytes());
}

fn seal_records(file: &mut [u8], directory: usize, trailer: usize) -> Option<()> {
    let mut at = directory;
    let rows = {
        let bytes = &file[..trailer];
        skip_text(bytes, &mut at)?;
        for _ in 0..number(bytes, &mut at)? {
            skip_text(bytes, &mut at)?;
        }
        number(bytes, &mut at)?
    };
    let mut record = HEADER_BYTES;
    for _ in 0..rows {
        let bytes = &file[..trailer];
        skip_text(bytes, &mut at)?;
        let length = number(bytes, &mut at)?;
        let end = record.checked_add(length).filter(|&end| end <= directory)?;
        let sum = crc32(&[&bytes[record..end]]);
        file.get_mut(at..at + 4)
            .filter(|_| at + 4 <= trailer)?
            .copy_from_slice(&sum.to_le_bytes());
        at += 4;
        record = end;
    }
    Some(())
}

/// Reads all of `file`. Whatever reads must write, and read back as the
/// same. Returns the number of entries that read.
pub(crate) fn check(file: Vec<u8>) -> usize {
    let Ok(dictionary) = ComponentDictionary::from_reader(Cursor::new(file)) else {
        return 0;
    };
    let entries = dictionary
        .entries()
        .filter_map(Result::ok)
        .collect::<Vec<_>>();
    let mut writer = ComponentDictionaryWriter::new(Vec::new()).expect("a buffer writes");
    for entry in &entries {
        writer.add(entry).expect("an entry that reads writes");
    }
    let file = writer.finish().expect("a buffer writes");
    let again = ComponentDictionary::from_reader(Cursor::new(file)).expect("a written file opens");
    let read = again
        .entries()
        .collect::<Result<Vec<_>, _>>()
        .expect("a written entry reads");
    assert!(read == entries, "an entry changed");
    for id in dictionary.ids() {
        let _ = dictionary.library([id]);
    }
    entries.len()
}
