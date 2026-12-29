#![no_main]

use kekule::{perception::resonance::*, smiles};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(input) = std::str::from_utf8(data) else {
        return;
    };
    // External one-record seed files include a trailing line ending.
    let Ok(topology) = smiles::to_topology(input.trim()) else {
        return;
    };
    let mask = data.iter().fold(0u8, |sum, b| sum.wrapping_add(*b)) & 31;
    for (mut mol, _) in topology.molecules().map(|molecule| molecule.to_topology()) {
        if mol.atom_count() > 32 || mol.bond_count() > 48 || mol.perceive().is_err() {
            continue;
        }
        let source = mol.clone();
        let before = mol.perception().clone();
        perceive_resonance(&mut mol, ResonanceModel::ChargeMoves)
            .expect("default perception supplies aromaticity and hydrogens");
        assert_eq!(mol.perception(), &before);
        let options = ResonanceOptions::default()
            .with_flags(ResonanceFlags::from_bits(mask).unwrap())
            .with_max_structures(16)
            .with_max_total_work(10_000);
        if let Ok(forms) = enumerate_resonance(&mol, options) {
            for i in 0..forms.contributors().len() {
                let form = forms
                    .to_topology(i)
                    .expect("validated assignments materialize");
                assert_eq!(
                    form.atom_ids().collect::<Vec<_>>(),
                    source.atom_ids().collect::<Vec<_>>()
                );
                assert_eq!(
                    form.bond_ids().collect::<Vec<_>>(),
                    source.bond_ids().collect::<Vec<_>>()
                );
                assert!(form.perception().conjugation().is_none());
            }
        }
        assert_eq!(mol, source);
        assert_eq!(mol.perception(), &before);
    }
});
