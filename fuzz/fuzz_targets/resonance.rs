#![no_main]

use kekule::perception::{resonance::*, Perceived, Perception};
use kekule::smiles;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(input) = std::str::from_utf8(data) else {
        return;
    };
    // External one-record seed files include a trailing line ending.
    let Ok(topology) = smiles::read(input.trim(), &Default::default()).map(|read| read.topology)
    else {
        return;
    };
    let mask = data.iter().fold(0u8, |sum, b| sum.wrapping_add(*b)) & 31;
    for (mol, _) in topology.molecules().map(|molecule| molecule.to_topology()) {
        if mol.atom_count() > 32 || mol.bond_count() > 48 {
            continue;
        }
        let Ok(mut perception) = Perception::of(&mol) else {
            continue;
        };
        let source = mol.clone();
        let before = perception.clone();
        perceive_resonance(&mol, &mut perception)
            .expect("default perception supplies aromaticity and hydrogens");
        assert_eq!(perception, before);
        let options = ResonanceOptions {
            flags: ResonanceFlags::from_bits(mask).unwrap(),
            max_structures: 16,
            max_total_work: 10_000,
            ..ResonanceOptions::default()
        };
        let perceived = Perceived::new(&mol, &perception).expect("its own perception");
        if let Ok(forms) = enumerate_resonance(perceived, options) {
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
            }
        }
        assert_eq!(mol, source);
        assert_eq!(perception, before);
    }
});
