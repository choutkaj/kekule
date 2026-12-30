#![no_main]

use kekule::molfile::{MolfileWriteOptions, MolfileWriteVersion};
use kekule::sdf::{parse_str, records, write, SdfParseOptions, SdfWriteOptions};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    // Streaming accepts arbitrary bytes: non-UTF-8 records fail alone.
    let options = SdfParseOptions {
        allow_missing_final_delimiter: true,
        ..SdfParseOptions::default()
    };
    let interpreted = records(data, options)
        .filter_map(Result::ok)
        .filter_map(|record| record.interpret(Default::default()).ok())
        .collect::<Vec<_>>();
    let options = SdfWriteOptions::from(MolfileWriteOptions {
        version: MolfileWriteVersion::V2000,
        ..MolfileWriteOptions::default()
    });
    if let Ok((output, _)) = write(&interpreted, options) {
        if let Ok(document) = parse_str(&output, Default::default()) {
            for record in document.records() {
                let _ = record.interpret(Default::default());
            }
        }
    }
});
