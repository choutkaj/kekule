#![no_main]

use kekule::molfile::{read, write_with, MolfileWriteOptions, MolfileWriteVersion};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(input) = std::str::from_utf8(data) else {
        return;
    };
    let Ok(structure) = read(input) else {
        return;
    };
    let options = MolfileWriteOptions {
        version: MolfileWriteVersion::V2000,
        ..MolfileWriteOptions::default()
    };
    if let Ok((output, _)) = write_with(&structure, &options) {
        let _ = read(&output);
    }
});
