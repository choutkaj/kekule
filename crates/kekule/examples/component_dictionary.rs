//! Builds a component dictionary file from the wwPDB Chemical Component
//! Dictionary and Protonation Variants Companion Dictionary, and checks that
//! it gives back every entry of its sources. `tools/components/README.md`
//! describes its use and the files it keeps.
//!
//! ```sh
//! cargo run --release -p kekule --example component_dictionary -- \
//!     --components components.cif.gz --variants aa-variants-v1.cif.gz \
//!     --output components.kekccd --lock dictionary.lock.json --report report.tsv
//! ```

use std::collections::BTreeMap;
use std::error::Error;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use flate2::read::MultiGzDecoder;
use kekule::components::{
    ComponentDictionary, ComponentDictionaryEntry, ComponentDictionaryWriter,
    COMPONENT_DICTIONARY_VERSION,
};
use kekule::diagnostics::DiagnosticKind;
use kekule::mmcif::{parse_str, MmcifBlock, MmcifDocument, MmcifParseOptions};
use sha2::{Digest, Sha256};

const URL: &str = "https://files.wwpdb.org/pub/pdb/data/monomers/";
/// Data blocks parsed together, on every worker.
const BATCH: usize = 4096;
const WORKERS: usize = 4;

type Result<T> = std::result::Result<T, Box<dyn Error + Send + Sync>>;

struct Arguments {
    components: PathBuf,
    variants: PathBuf,
    output: PathBuf,
    lock: Option<PathBuf>,
    report: Option<PathBuf>,
}

impl Arguments {
    fn parse() -> Result<Self> {
        let mut values = BTreeMap::new();
        let mut arguments = std::env::args().skip(1);
        while let Some(name) = arguments.next() {
            let value = arguments
                .next()
                .ok_or_else(|| format!("{name} needs a value."))?;
            values.insert(name, PathBuf::from(value));
        }
        let mut take = |name: &str| values.remove(name);
        let parsed = Self {
            components: take("--components").ok_or("--components names components.cif.gz.")?,
            variants: take("--variants").ok_or("--variants names aa-variants-v1.cif.gz.")?,
            output: take("--output").ok_or("--output names the file to write.")?,
            lock: take("--lock"),
            report: take("--report"),
        };
        match values.keys().next() {
            Some(name) => Err(format!("{name} is not an option.").into()),
            None => Ok(parsed),
        }
    }
}

/// A component the file lacks, and why.
struct Unconverted {
    id: String,
    status: String,
    class: &'static str,
    reason: String,
}

fn main() -> Result<()> {
    let arguments = Arguments::parse()?;
    let started = Instant::now();
    let variants = read_variants(&arguments.variants)?;
    let variant_count = variants.values().map(MmcifDocument::blocks).map(<[_]>::len);
    let variant_count = variant_count.sum::<usize>();

    let mut writer =
        ComponentDictionaryWriter::new(BufWriter::new(File::create(&arguments.output)?))?;
    let mut unconverted = Vec::new();
    let mut converted = 0usize;
    let mut converted_variants = 0usize;
    for_each_entry(&arguments.components, &variants, |entry| {
        match entry {
            Ok(entry) => {
                converted += 1;
                converted_variants += entry.variants().len();
                writer.add(&entry)?;
            }
            Err(failure) => unconverted.push(failure),
        }
        Ok(())
    })?;
    writer.finish()?.into_inner()?.sync_all()?;
    println!("Wrote {converted} components in {:.1?}.", started.elapsed());
    if converted_variants != variant_count {
        return Err(
            format!("{converted_variants} of {variant_count} variants have a parent.").into(),
        );
    }

    // The file gives back what each source entry states, bit for bit.
    let started = Instant::now();
    let dictionary = ComponentDictionary::open(&arguments.output)?;
    let mut stored = dictionary.entries();
    for_each_entry(&arguments.components, &variants, |entry| {
        if let Ok(entry) = entry {
            let id = entry.component().id();
            if stored.next().transpose()?.as_ref() != Some(&entry) {
                return Err(format!("Component {id} changed in the file.").into());
            }
        }
        Ok(())
    })?;
    if stored.next().is_some() {
        return Err("The file holds components its source lacks.".into());
    }
    drop(stored);
    println!("Checked them in {:.1?}.", started.elapsed());

    let bytes = std::fs::metadata(&arguments.output)?.len();
    println!(
        "{}: {bytes} bytes, release {}, {converted} components, {converted_variants} variants, {} not converted",
        arguments.output.display(),
        dictionary.release(),
        unconverted.len()
    );
    if let Some(path) = &arguments.report {
        write_report(path, &unconverted)?;
    }
    if let Some(path) = &arguments.lock {
        let source = |path: &Path, name: &str, modified: &str| -> Result<serde_json::Value> {
            let (sha256, bytes) = digest(path)?;
            Ok(serde_json::json!({
                "url": format!("{URL}{name}"),
                "bytes": bytes,
                "sha256": sha256,
                "latest_modified": modified,
            }))
        };
        let (sha256, _) = digest(&arguments.output)?;
        let variants_modified = variants
            .values()
            .flat_map(MmcifDocument::blocks)
            .filter_map(|block| Some(block.item("_chem_comp.pdbx_modified_date")?.text()))
            .max()
            .unwrap_or_default();
        let lock = serde_json::json!({
            "schema": 1,
            "license": "CC0 1.0 (wwPDB archive data)",
            "sources": [
                source(&arguments.components, "components.cif.gz", dictionary.release())?,
                source(&arguments.variants, "aa-variants-v1.cif.gz", variants_modified)?,
            ],
            "output": {
                "format_version": COMPONENT_DICTIONARY_VERSION,
                "bytes": bytes,
                "sha256": sha256,
                "components": converted,
                "variants": converted_variants,
                "not_converted": unconverted.len(),
            },
        });
        std::fs::write(path, serde_json::to_string_pretty(&lock)? + "\n")?;
    }
    Ok(())
}

/// The companion dictionary's entries, one document per parent component.
fn read_variants(path: &Path) -> Result<BTreeMap<String, MmcifDocument>> {
    let mut texts = BTreeMap::<String, String>::new();
    for_each_block(path, |id, text| {
        // The companion repeats the parents, which have no underscore.
        if let Some((parent, _)) = id.split_once('_') {
            texts.entry(parent.to_owned()).or_default().push_str(&text);
        }
        Ok(())
    })?;
    texts
        .into_iter()
        .map(|(parent, text)| Ok((parent, parse_str(&text, MmcifParseOptions::default())?)))
        .collect()
}

/// Reads every entry of the dictionary with its variants, in source order.
fn for_each_entry(
    path: &Path,
    variants: &BTreeMap<String, MmcifDocument>,
    mut take: impl FnMut(std::result::Result<ComponentDictionaryEntry, Unconverted>) -> Result<()>,
) -> Result<()> {
    let mut run = |batch: &mut Vec<(String, String)>| -> Result<()> {
        let entries = std::thread::scope(|scope| {
            let workers = batch
                .chunks(batch.len().div_ceil(WORKERS).max(1))
                .map(|blocks| {
                    scope.spawn(move || {
                        blocks
                            .iter()
                            .map(|(id, text)| read_entry(id, text, variants.get(id)))
                            .collect::<Result<Vec<_>>>()
                    })
                })
                .collect::<Vec<_>>();
            workers
                .into_iter()
                .map(|worker| worker.join().expect("workers do not panic"))
                .collect::<Result<Vec<_>>>()
        })?;
        batch.clear();
        entries.into_iter().flatten().try_for_each(&mut take)
    };
    let mut batch = Vec::with_capacity(BATCH);
    for_each_block(path, |id, text| {
        batch.push((id, text));
        if batch.len() == BATCH {
            run(&mut batch)?;
        }
        Ok(())
    })?;
    run(&mut batch)
}

type Converted = std::result::Result<ComponentDictionaryEntry, Unconverted>;

fn read_entry(id: &str, text: &str, variants: Option<&MmcifDocument>) -> Result<Converted> {
    let document = parse_str(text, MmcifParseOptions::default())?;
    let block = &document.blocks()[0];
    let mut entry = match ComponentDictionaryEntry::from_mmcif_block(block) {
        Ok(entry) => entry,
        Err(error) => {
            let status = block
                .item("_chem_comp.pdbx_release_status")
                .map_or("?", |status| status.text());
            let elements = elements(block);
            let class = match error.kind() {
                _ if elements.is_empty() => "placeholder without atoms",
                _ if elements.contains(&"X") => "placeholder with an atom of no element",
                DiagnosticKind::Inconsistent | DiagnosticKind::InvalidReference => {
                    "dictionary inconsistency"
                }
                _ => "unclassified",
            };
            return Ok(Err(Unconverted {
                id: id.to_owned(),
                status: status.to_owned(),
                class,
                reason: error_chain(&error),
            }));
        }
    };
    for variant in variants.iter().flat_map(|variants| variants.blocks()) {
        entry.add_variant_from_mmcif_block(variant)?;
    }
    Ok(Ok(entry))
}

/// The element symbols of a component's atoms.
fn elements(block: &MmcifBlock) -> Vec<&str> {
    const TAG: &str = "_chem_comp_atom.type_symbol";
    match block.loop_with_tag(TAG) {
        Some(table) => (0..table.row_count())
            .filter_map(|row| Some(table.value(row, TAG)?.text()))
            .collect(),
        None => block
            .item(TAG)
            .map(|value| value.text())
            .into_iter()
            .collect(),
    }
}

/// Splits a gzipped CIF file into its data blocks, each with its name. A
/// line of a text field that starts with `data_` starts no block.
fn for_each_block(path: &Path, mut take: impl FnMut(String, String) -> Result<()>) -> Result<()> {
    let mut lines = BufReader::with_capacity(1 << 20, MultiGzDecoder::new(File::open(path)?));
    let mut current: Option<(String, String)> = None;
    let mut in_text = false;
    let mut line = String::new();
    loop {
        line.clear();
        if lines.read_line(&mut line)? == 0 {
            break;
        }
        if line.starts_with(';') {
            in_text = !in_text;
        } else if let Some(id) = line.strip_prefix("data_").filter(|_| !in_text) {
            if let Some((id, text)) = current.take() {
                take(id, text)?;
            }
            current = Some((id.trim().to_owned(), String::new()));
        }
        if let Some((_, text)) = &mut current {
            text.push_str(&line);
        }
    }
    match current {
        Some((id, text)) => take(id, text),
        None => Err(format!("{} holds no data blocks.", path.display()).into()),
    }
}

fn write_report(path: &Path, unconverted: &[Unconverted]) -> Result<()> {
    let mut report = BufWriter::new(File::create(path)?);
    writeln!(report, "component\tstatus\tclass\treason")?;
    for failure in unconverted {
        writeln!(
            report,
            "{}\t{}\t{}\t{}",
            failure.id, failure.status, failure.class, failure.reason
        )?;
    }
    report.flush()?;
    Ok(())
}

/// The SHA-256, in hexadecimal, and length of a file.
fn digest(path: &Path) -> Result<(String, u64)> {
    let mut file = File::open(path)?;
    let mut hasher = Sha256::new();
    let mut buffer = vec![0; 1 << 20];
    let mut bytes = 0;
    loop {
        let count = file.read(&mut buffer)?;
        if count == 0 {
            break;
        }
        hasher.update(&buffer[..count]);
        bytes += count as u64;
    }
    let digest = hasher.finalize();
    Ok((
        digest.iter().map(|byte| format!("{byte:02x}")).collect(),
        bytes,
    ))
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
