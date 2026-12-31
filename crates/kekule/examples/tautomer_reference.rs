//! Writes Kekule's tautomers or standard forms of external molecules, for
//! comparison with RDKit by `tools/tautomer-reference/compare.py`.
//!
//! Run with `tautomers`, `round-trips` or `standard-forms`, then INPUT.tsv
//! OUTPUT.jsonl THREADS. Each input line is an identifier, a tab and a SMILES.
//! This is a scientific development check, not a routine CI or release gate.

use kekule::perception::{Perceived, Perception};
use kekule::smiles::{self, SmilesWriteOptions};
use kekule::standardization::{standardize, StandardizationOptions, StandardizationStep as Step};
use kekule::tautomers::{enumerate_tautomers, TautomerCompletion, TautomerOptions, TautomerSet};
use kekule::topology::{RepeatedSeparation, Topology};
use serde_json::{json, Value};
use std::collections::BTreeSet;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;
use std::{env, error::Error, fs};

type Observed = Result<Value, Box<dyn Error>>;

fn main() -> Result<(), Box<dyn Error>> {
    let arguments = env::args().skip(1).collect::<Vec<_>>();
    let [mode, input, output, threads] = arguments.as_slice() else {
        return Err("usage: MODE INPUT.tsv OUTPUT.jsonl THREADS".into());
    };
    let observe: fn(&str) -> Observed = match mode.as_str() {
        "tautomers" => tautomers,
        "round-trips" => round_trips,
        "standard-forms" => standard_forms,
        _ => return Err(format!("unknown mode {mode}").into()),
    };
    let input = fs::read_to_string(input)?;
    let records = (input.lines())
        .filter_map(|line| line.split_once('\t'))
        .collect::<Vec<_>>();
    let next = AtomicUsize::new(0);
    let results = Mutex::new(vec![String::new(); records.len()]);
    let start = Instant::now();
    std::thread::scope(|scope| {
        for _ in 0..threads.parse()? {
            scope.spawn(|| loop {
                let index = next.fetch_add(1, Ordering::Relaxed);
                let Some(&(id, smiles)) = records.get(index) else {
                    return;
                };
                let result = observe(smiles)
                    .unwrap_or_else(|error| json!({ "error": error_chain(error.as_ref()) }));
                let line = json!({ "id": id, "smiles": smiles, "result": result });
                results.lock().expect("no thread panicked")[index] = line.to_string();
            });
        }
        Ok::<_, std::num::ParseIntError>(())
    })?;
    let seconds = start.elapsed().as_secs_f64();
    eprintln!("{} molecules in {seconds:.1} s", records.len());
    fs::write(output, results.into_inner()?.join("\n") + "\n")?;
    Ok(())
}

/// The molecules, with the charges of five-valent nitrogen separated as RDKit's
/// parser does.
fn molecules(source: &str) -> Result<Topology, Box<dyn Error>> {
    let mut editor = smiles::read(source, &Default::default())?
        .topology
        .into_editor();
    editor.normalize_pnictogens(RepeatedSeparation::LikeRdkit);
    Ok(editor.finish()?.0)
}

/// One molecule, or `None` for a mixture.
fn molecule(source: &str) -> Result<Option<Topology>, Box<dyn Error>> {
    let topology = molecules(source)?;
    Ok((topology.molecule_count() == 1).then_some(topology))
}

fn names(set: &TautomerSet) -> Vec<&str> {
    set.tautomers()
        .iter()
        .map(|tautomer| tautomer.canonical_smiles.as_deref().unwrap_or(""))
        .collect()
}

/// The tautomers by RDKit's directional rule and by the default.
fn tautomers(source: &str) -> Observed {
    let Some(molecule) = molecule(source)? else {
        return Ok(json!({ "error": "mixture" }));
    };
    let mut result = json!({});
    for (key, reversible) in [("forward", false), ("closed", true)] {
        let options = TautomerOptions {
            reversible,
            ..TautomerOptions::default()
        };
        let start = Instant::now();
        let set = enumerate_tautomers(&molecule, &options)?;
        result[key] = json!({
            "complete": set.completion() == TautomerCompletion::Complete,
            "canonical": set.canonical().canonical_smiles.as_deref().unwrap_or(""),
            "tautomers": names(&set),
            "milliseconds": start.elapsed().as_secs_f64() * 1e3,
        });
    }
    Ok(result)
}

/// Whether every tautomer gives the same set and canonical tautomer.
fn round_trips(source: &str) -> Observed {
    let Some(molecule) = molecule(source)? else {
        return Ok(json!({ "error": "mixture" }));
    };
    let set = enumerate_tautomers(
        &molecule,
        &TautomerOptions {
            max_tautomers: 60,
            ..TautomerOptions::default()
        },
    )?;
    if set.completion() != TautomerCompletion::Complete || names(&set).contains(&"") {
        return Ok(json!({ "skipped": true }));
    }
    let expected = names(&set).into_iter().collect::<BTreeSet<_>>();
    let (mut other_set, mut other_canonical) = (Vec::new(), Vec::new());
    for tautomer in set.tautomers() {
        let back = enumerate_tautomers(&tautomer.topology, &TautomerOptions::default())?;
        if names(&back).into_iter().collect::<BTreeSet<_>>() != expected {
            other_set.push(tautomer.canonical_smiles.as_deref());
        }
        if back.canonical().canonical_smiles != set.canonical().canonical_smiles {
            other_canonical.push(tautomer.canonical_smiles.as_deref());
        }
    }
    Ok(json!({
        "tautomers": expected.len(),
        "other_set": other_set,
        "other_canonical": other_canonical,
    }))
}

/// Each step alone, and the charge parent RDKit makes without its metal
/// disconnection.
fn standard_forms(source: &str) -> Observed {
    let molecules = molecules(source)?;
    let defaults = |steps: &[Step]| StandardizationOptions {
        steps: steps.to_vec(),
        ..StandardizationOptions::default()
    };
    let parent = [
        Step::Normalize,
        Step::Reionize,
        Step::KeepLargestFragment,
        Step::Neutralize,
        Step::Normalize,
        Step::Reionize,
    ];
    let runs = [
        ("normalize", defaults(&[Step::Normalize])),
        ("reionize", defaults(&[Step::Reionize])),
        ("neutralize", defaults(&[Step::Neutralize])),
        (
            "neutralize_all",
            StandardizationOptions {
                neutralize_all: true,
                ..defaults(&[Step::Neutralize])
            },
        ),
        ("salts", defaults(&[Step::RemoveSaltsAndSolvents])),
        ("largest", defaults(&[Step::KeepLargestFragment])),
        ("parent", defaults(&parent)),
    ];
    let mut result = json!({});
    for (key, options) in runs {
        let standard = standardize(&molecules, &options)?;
        let mut parts = Vec::new();
        for part in standard.topology.molecules() {
            let (molecule, _) = part.to_topology();
            let perception = Perception::of(&molecule)?;
            let written = smiles::write(
                Perceived::new(&molecule, &perception)?,
                SmilesWriteOptions::canonical(),
            )
            .map(|(text, _)| text)?;
            // Radicals follow in an extension that RDKit does not write.
            let plain = written.split(' ').next().unwrap_or_default();
            parts.push(plain.to_owned());
        }
        result[key] = parts.join(".").into();
    }
    Ok(result)
}

/// `error` and every error of its `source()` chain as consecutive sentences,
/// as an application writes them: empty texts and a cause whose text repeats
/// the previous one are skipped, and each sentence starts upper case and ends
/// with a full stop.
fn error_chain(error: &(dyn std::error::Error + 'static)) -> String {
    let mut chain = String::new();
    let mut previous: Option<String> = None;
    let mut next = Some(error);
    while let Some(error) = next {
        next = error.source();
        let text = error.to_string();
        let text = text.trim();
        if text.is_empty() || previous.as_deref() == Some(text) {
            continue;
        }
        if previous.is_some() {
            chain.push(' ');
        }
        let mut characters = text.chars();
        if let Some(first) = characters.next() {
            chain.extend(first.to_uppercase());
            chain.push_str(characters.as_str());
        }
        if !text.ends_with(['.', '!', '?']) {
            chain.push('.');
        }
        previous = Some(text.to_owned());
    }
    chain
}
