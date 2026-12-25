#![no_main]
use libfuzzer_sys::fuzz_target;

#[path = "../../crates/kekule/tests/support/dictionary_contract.rs"]
mod contract;

fuzz_target!(|data: &[u8]| {
    // The checksums would turn away nearly every changed file.
    let mut file = data.to_vec();
    contract::seal(&mut file);
    contract::check(file);
});
