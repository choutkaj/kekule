#![no_main]

use kekule::molfile::{read, write, MolfileWriteOptions, MolfileWriteVersion};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(input) = std::str::from_utf8(data) else {
        return;
    };
    let Ok(read_input) = read(input, &Default::default()) else {
        return;
    };
    let options = MolfileWriteOptions {
        version: MolfileWriteVersion::V3000,
        ..MolfileWriteOptions::default()
    };
    if let Ok((output, _)) = write(&read_input.structure, options) {
        let _ = read(&output, &Default::default());
    }
});
