//! Writes Kekule's tautomers or standard forms of external molecules, for
//! comparison with RDKit by `tools/tautomer-reference/compare.py`.
//!
//! Run with `tautomers`, `round-trips` or `standard-forms`, then INPUT.tsv
//! OUTPUT.jsonl THREADS. Each input line is an identifier, a tab and a SMILES.
//! This is a scientific development check, not a routine CI or release gate.

use kekule::diagnostics::ErrorChain;
use kekule::molecule::Molecule;
use kekule::topology::RepeatedSeparation;
use kekule::smiles::{self, SmilesWriteOptions};
use kekule::standardization::{standardize, StandardizationOptions, StandardizationStep as Step};
use kekule::tautomers::{
    enumerate_tautomers, Tautomer, TautomerCompletion, TautomerOptions, TautomerSet,
};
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
                let result = observe(smiles).unwrap_or_else(
                    |error| json!({ "error": ErrorChain::new(error.as_ref()).to_string() }),
                );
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
fn molecules(source: &str) -> Result<Vec<Molecule>, Box<dyn Error>> {
    let mut molecules = Vec::new();
    for molecule in smiles::to_molecules(source)? {
        let mut editor = molecule.into_editor();
        editor.normalize_pnictogens(RepeatedSeparation::LikeRdkit);
        molecules.push(editor.finish()?);
    }
    Ok(molecules)
}

/// One molecule, or `None` for a mixture.
fn molecule(source: &str) -> Result<Option<Molecule>, Box<dyn Error>> {
    let mut molecules = molecules(source)?;
    let last = molecules.pop();
    Ok(last.filter(|_| molecules.is_empty()))
}

fn names(set: &TautomerSet) -> Vec<&str> {
    let name = |tautomer| Tautomer::canonical_smiles(tautomer).unwrap_or("");
    set.tautomers().iter().map(name).collect()
}

/// The tautomers by RDKit's directional rule and by the default.
fn tautomers(source: &str) -> Observed {
    let Some(molecule) = molecule(source)? else {
        return Ok(json!({ "error": "mixture" }));
    };
    let mut result = json!({});
    for (key, reversible) in [("forward", false), ("closed", true)] {
        let options = TautomerOptions::default().with_reversible(reversible);
        let start = Instant::now();
        let set = enumerate_tautomers(&molecule, &options)?;
        result[key] = json!({
            "complete": set.completion() == TautomerCompletion::Complete,
            "canonical": set.canonical().canonical_smiles().unwrap_or(""),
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
        &TautomerOptions::default().with_max_tautomers(60),
    )?;
    if set.completion() != TautomerCompletion::Complete || names(&set).contains(&"") {
        return Ok(json!({ "skipped": true }));
    }
    let expected = names(&set).into_iter().collect::<BTreeSet<_>>();
    let (mut other_set, mut other_canonical) = (Vec::new(), Vec::new());
    for tautomer in set.tautomers() {
        let back = enumerate_tautomers(tautomer.molecule(), &TautomerOptions::default())?;
        if names(&back).into_iter().collect::<BTreeSet<_>>() != expected {
            other_set.push(tautomer.canonical_smiles());
        }
        if back.canonical().canonical_smiles() != set.canonical().canonical_smiles() {
            other_canonical.push(tautomer.canonical_smiles());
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
    let defaults = StandardizationOptions::default;
    let parent = [
        Step::Normalize,
        Step::Reionize,
        Step::KeepLargestFragment,
        Step::Neutralize,
        Step::Normalize,
        Step::Reionize,
    ];
    let runs = [
        ("normalize", defaults().with_steps([Step::Normalize])),
        ("reionize", defaults().with_steps([Step::Reionize])),
        ("neutralize", defaults().with_steps([Step::Neutralize])),
        (
            "neutralize_all",
            defaults()
                .with_steps([Step::Neutralize])
                .with_neutralize_all(true),
        ),
        (
            "salts",
            defaults().with_steps([Step::RemoveSaltsAndSolvents]),
        ),
        (
            "largest",
            defaults().with_steps([Step::KeepLargestFragment]),
        ),
        ("parent", defaults().with_steps(parent)),
    ];
    let mut result = json!({});
    for (key, options) in runs {
        let standard = standardize(&molecules, &options)?;
        let mut parts = Vec::new();
        for part in standard.into_molecules() {
            let mut molecule = part.into_molecule();
            molecule.perceive()?;
            let written =
                smiles::write(&molecule, SmilesWriteOptions::canonical()).map(|(text, _)| text)?;
            // Radicals follow in an extension that RDKit does not write.
            let plain = written.split(' ').next().unwrap_or_default();
            parts.push(plain.to_owned());
        }
        result[key] = parts.join(".").into();
    }
    Ok(result)
}
