#![no_main]

use kekule::smiles::{parse_str, write, SmilesWriteOptions};
use libfuzzer_sys::fuzz_target;

#[path = "../../crates/kekule/tests/support/smiles_contract.rs"]
mod contract;

fuzz_target!(|data: &[u8]| {
    let Ok(input) = std::str::from_utf8(data) else {
        return;
    };
    if let Ok(document) = parse_str(input, Default::default()) {
        let Ok(interpreted) = document.interpret(Default::default()) else {
            return;
        };
        for molecule in interpreted.topology().molecules() {
            if let Ok((output, _)) = write(molecule, SmilesWriteOptions::ordinary()) {
                let document =
                    parse_str(&output, Default::default()).expect("writer output must parse");
                document
                    .interpret(Default::default())
                    .expect("writer output must interpret");
            }
            // Bound repeated canonical searches independently of parser limits.
            // Larger records still exercise the parsing/plain-writing path above.
            if molecule.atom_count() <= 32 && molecule.bonds().len() <= 48 {
                let (copy, _) = molecule.to_topology();
                if let Ok(perception) = kekule::perception::Perception::of(&copy) {
                    let perceived = kekule::perception::Perceived::new(&copy, &perception)
                        .expect("its own perception");
                    contract::check_molecule(perceived);
                }
            }
        }
    }
});
