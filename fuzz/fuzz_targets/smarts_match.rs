#![no_main]
use kekule::perception::{Perceived, Perception};
use kekule::{smarts, smiles, substructure::*};
use libfuzzer_sys::fuzz_target;
use std::ops::ControlFlow;

fuzz_target!(|data: &[u8]| {
    let Ok(input) = std::str::from_utf8(data) else {
        return;
    };
    let Some((pattern, source)) = input.split_once('\n') else {
        return;
    };
    if source.len() > 512 {
        return;
    }
    let Ok(query) = smarts::parse_str(
        pattern,
        smarts::SmartsParseOptions::default()
            .with_max_input_bytes(1024)
            .expect("positive fuzz bounds")
            .with_max_atoms(32)
            .expect("positive fuzz bounds")
            .with_max_recursive_depth(4)
            .expect("positive fuzz bounds"),
    ) else {
        return;
    };
    let Ok(topology) = smiles::to_topology(source) else {
        return;
    };
    for (target, _) in topology.molecules().map(|molecule| molecule.to_topology()) {
        let Ok(perception) = Perception::of(&target) else {
            continue;
        };
        let target = Perceived::new(&target, &perception).expect("its own perception");
        let options = SubstructureMatchOptions::default()
            .with_max_matches(64)
            .expect("positive fuzz bounds")
            .with_max_search_states(4096)
            .expect("positive fuzz bounds")
            .with_max_candidate_pairs(8192)
            .expect("positive fuzz bounds")
            .with_uniquify(false);
        let collected = PreparedTarget::new(target).all(&query, options);
        let mut streamed = Vec::new();
        let completion = PreparedTarget::new(target).visit(&query, options, |m| {
            streamed.push(m.clone());
            ControlFlow::Continue(())
        });
        match (collected, completion) {
            (Ok(matches), Ok(MatchCompletion::Complete)) => assert_eq!(matches, streamed),
            (Err(a), Err(b)) => assert_eq!(a, b),
            other => panic!("inconsistent collection and streaming: {other:?}"),
        }
    }
});
