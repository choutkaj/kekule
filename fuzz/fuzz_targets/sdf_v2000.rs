#![no_main]

use kekule::molfile::{MolfileWriteOptions, MolfileWriteVersion};
use kekule::sdf::{records, records_with, write_with, SdfReadOptions, SdfWriteOptions};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    // Streaming accepts arbitrary bytes: non-UTF-8 records fail alone.
    let options = SdfReadOptions {
        lenient: true,
        ..SdfReadOptions::default()
    };
    let read = records_with(data, &options)
        .filter_map(Result::ok)
        .collect::<Vec<_>>();
    let options = SdfWriteOptions::from(MolfileWriteOptions {
        version: MolfileWriteVersion::V2000,
        ..MolfileWriteOptions::default()
    });
    if let Ok((output, _)) = write_with(&read, &options) {
        records(output.as_bytes()).for_each(drop);
    }
});
