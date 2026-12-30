#![no_main]

use kekule::diagnostics::UnsupportedContent;
use kekule::xyz::{
    parse_str, XyzFrameSelection, XyzInterpretOptions, XyzParseOptions,
    XyzStructureSetInterpretOptions,
};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(input) = std::str::from_utf8(data) else {
        return;
    };
    let Ok(document) = parse_str(
        input,
        XyzParseOptions {
            max_input_bytes: 64 * 1024,
            max_atom_records: 4 * 1024,
        },
    ) else {
        return;
    };
    let options = XyzInterpretOptions {
        frame: XyzFrameSelection::First,
        extra_columns: UnsupportedContent::Report,
        ..XyzInterpretOptions::default()
    };
    if let Ok(interpreted) = document.interpret(options) {
        let topology = interpreted.topology();
        assert_eq!(topology.atom_count(), document.frames()[0].atoms().len());
        assert_eq!(
            topology.bond_count(),
            interpreted.report().inferred_bonds.len()
        );
    }
    let options = XyzStructureSetInterpretOptions {
        extra_columns: UnsupportedContent::Report,
        ..XyzStructureSetInterpretOptions::default()
    };
    if let Ok(interpreted) = document.interpret_structure_set(options) {
        assert_eq!(interpreted.structure_set().len(), document.frames().len());
        assert_eq!(interpreted.reports().len(), document.frames().len());
    }
});
