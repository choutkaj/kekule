#![no_main]

use kekule::formats::{ModelSelection, StructureInterpretOptions};
use kekule::pdb::{parse_str, PdbParseOptions};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(input) = std::str::from_utf8(data) else {
        return;
    };
    let Ok(document) = parse_str(
        input,
        PdbParseOptions {
            max_input_bytes: 64 * 1024,
            max_atom_records: 4 * 1024,
        },
    ) else {
        return;
    };
    let _ = document.alternate_locations();

    let options = StructureInterpretOptions {
        model_selection: ModelSelection::First,
        ..StructureInterpretOptions::default()
    };
    if let Ok(interpreted) = document.interpret(options.clone()) {
        for atom in interpreted.structure().topology().atom_ids() {
            let _ = interpreted.structure().topology().atom(atom);
            let _ = interpreted.structure().position(atom);
        }
        // Whatever the writer accepts reads back with the same atoms.
        if let Ok(written) =
            kekule::pdb::write(interpreted.structure(), Default::default()).map(|(text, _)| text)
        {
            let reread = parse_str(&written, PdbParseOptions::default())
                .and_then(|document| document.interpret(options))
                .expect("written PDB reads back");
            assert_eq!(
                reread.structure().topology().atom_count(),
                interpreted.structure().topology().atom_count()
            );
        }
    }
    if let Ok(interpreted) = document.interpret_structure_set(Default::default()) {
        for view in interpreted.structure_set().iter() {
            for atom in view.topology().atom_ids() {
                let _ = view.topology().atom(atom);
                let _ = view.position(atom);
            }
        }
    }
});
