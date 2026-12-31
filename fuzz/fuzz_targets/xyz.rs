#![no_main]

use kekule::diagnostics::UnsupportedContent;
use kekule::xyz::{
    parse_with, read_record_with, XyzFrameSelection, XyzParseOptions, XyzReadOptions,
    XyzStructureSetInterpretOptions,
};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(input) = std::str::from_utf8(data) else {
        return;
    };
    let Ok(document) = parse_with(
        input,
        &XyzParseOptions {
            max_input_bytes: 64 * 1024,
            max_atom_records: 4 * 1024,
        },
    ) else {
        return;
    };
    let options = XyzReadOptions {
        frame: XyzFrameSelection::First,
        lenient: true,
        max_input_bytes: 64 * 1024,
        max_atom_records: 4 * 1024,
        ..XyzReadOptions::default()
    };
    if let Ok(read_input) = read_record_with(input, &options) {
        let topology = read_input.structure.topology();
        assert_eq!(topology.atom_count(), document.frames()[0].atoms().len());
        assert_eq!(topology.bond_count(), read_input.inferred_bonds.len());
    }
    let options = XyzStructureSetInterpretOptions {
        extra_columns: UnsupportedContent::Report,
        ..XyzStructureSetInterpretOptions::default()
    };
    if let Ok(interpreted) = document.interpret_structure_set_with(&options) {
        assert_eq!(interpreted.structure_set().len(), document.frames().len());
        assert_eq!(interpreted.reports().len(), document.frames().len());
    }
});
