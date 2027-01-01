#![no_main]

use kekule::smiles::{read, write_with, SmilesWriteOptions};
use libfuzzer_sys::fuzz_target;

#[path = "../../crates/kekule/tests/support/smiles_contract.rs"]
mod contract;

fuzz_target!(|data: &[u8]| {
    let Ok(input) = std::str::from_utf8(data) else {
        return;
    };
    if let Ok(topology) = read(input) {
        for molecule in topology.molecules() {
            if let Ok(output) = write_with(molecule, &SmilesWriteOptions::ordinary()) {
                read(&output).expect("writer output must read");
            }
            // Bound repeated canonical searches independently of parser limits.
            // Larger records still exercise the parsing/plain-writing path above.
            if molecule.atom_count() <= 32 && molecule.bond_indices().len() <= 48 {
                let (copy, _) = molecule.to_topology();
                if let Ok(perception) = kekule::perception::Perception::perceive(&copy) {
                    let perceived = kekule::perception::Perceived::new(&copy, &perception)
                        .expect("its own perception");
                    contract::check_molecule(perceived);
                }
            }
        }
    }
});
