//! Informational cost and effect of a component dictionary file: the time to
//! open it and to load a component, and how macromolecular entries read with
//! it compare with those read without it.
//!
//! The dictionary comes from the `component_dictionary` example, and the
//! mmCIF and PDB entries are externally supplied:
//!
//! ```sh
//! cargo bench -p kekule --bench component_dictionary -- components.kekccd entries/
//! ```
//!
//! The arguments are the dictionary's path and any number of entries or
//! directories of them. Without a dictionary the benchmark reports nothing.
//! It prints a table row for each component of the residues that gain a
//! template, and one line for each residue that had a template without the
//! dictionary and reads differently with it, and for each entry that reads or
//! perceives in only one way.

use std::collections::{BTreeMap, BTreeSet};
use std::error::Error;
use std::hint::black_box;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::{Duration, Instant};

use kekule::components::{ComponentDictionary, ComponentLibrary};
use kekule::formats::{
    ConnectivityOptions, ModelSelection, SourceResidueId, SourceResiduePosition,
    StructureInterpretOptions,
};
use kekule::molecule::BondOrder;
use kekule::perception::Perception;
use kekule::provenance::{AtomProvenance, StructureProvenance};
use kekule::topology::{ResidueIndex, Topology};
use kekule::{mmcif, pdb};

const ROUNDS: usize = 7;
const WORKERS: usize = 4;

type Result<T> = std::result::Result<T, Box<dyn Error + Send + Sync>>;

fn main() -> Result<()> {
    let mut paths = std::env::args()
        .skip(1)
        .filter(|argument| !argument.starts_with("--"))
        .map(PathBuf::from);
    let Some(path) = paths.next() else {
        println!("component_dictionary: no dictionary given; nothing measured");
        return Ok(());
    };
    measure_loading(&path)?;
    let mut entries = Vec::new();
    for path in paths {
        if path.is_dir() {
            for entry in std::fs::read_dir(path)? {
                entries.push(entry?.path());
            }
        } else {
            entries.push(path);
        }
    }
    entries.sort();
    if entries.is_empty() {
        return Ok(());
    }
    compare_entries(&Arc::new(ComponentDictionary::open(&path)?), &entries)
}

fn measure_loading(path: &Path) -> Result<()> {
    let mut opens = Vec::new();
    for _ in 0..ROUNDS {
        let start = Instant::now();
        black_box(ComponentDictionary::open(path)?);
        opens.push(start.elapsed());
    }
    opens.sort();
    let dictionary = ComponentDictionary::open(path)?;
    // Components spread over the whole file, in an order that is not its own.
    let ids = dictionary.ids().map(str::to_owned).collect::<Vec<_>>();
    let sample = (0..ids.len().min(2_000))
        .map(|index| &ids[index * 7_919 % ids.len()])
        .collect::<Vec<_>>();
    let mut loads = Vec::new();
    for id in &sample {
        let start = Instant::now();
        black_box(dictionary.get(id)?);
        loads.push(start.elapsed());
    }
    loads.sort();
    let recent = &sample[sample.len().saturating_sub(100)..];
    let start = Instant::now();
    for _ in 0..100 {
        for id in recent {
            black_box(dictionary.get(id)?);
        }
    }
    let cached = start.elapsed() / u32::try_from(100 * recent.len())?;
    println!(
        "informational only; target={}-{}; {} components; {} bytes; release {}",
        std::env::consts::OS,
        std::env::consts::ARCH,
        dictionary.len(),
        std::fs::metadata(path)?.len(),
        dictionary.release(),
    );
    let microseconds = |time: Duration| time.as_secs_f64() * 1e6;
    println!(
        "open: median {:.1} us; load: median {:.1} us, 99th percentile {:.1} us, maximum {:.1} us; \
         cached: {:.3} us",
        microseconds(opens[ROUNDS / 2]),
        microseconds(loads[loads.len() / 2]),
        microseconds(loads[loads.len() * 99 / 100]),
        microseconds(loads[loads.len() - 1]),
        microseconds(cached),
    );
    Ok(())
}

/// The component of a residue and its place in the entry.
type Residue = (String, SourceResidueId);

fn residue_of(atom: &AtomProvenance, model: &str) -> Residue {
    let position = match (
        atom.label_sequence_id(),
        atom.author_sequence_id(),
        atom.occurrence(),
    ) {
        (Some(sequence), ..) => SourceResiduePosition::Label(sequence),
        (None, Some(sequence), _) => SourceResiduePosition::Author(sequence.to_owned()),
        (None, None, index) => SourceResiduePosition::Occurrence {
            component_id: atom.component_id().to_owned(),
            index: index.unwrap_or_default(),
        },
    };
    let insertion_code = atom.insertion_code().map(str::to_owned);
    (
        atom.component_id().to_owned(),
        SourceResidueId::from_parts(model, atom.asym_id(), position, insertion_code),
    )
}

/// What chemistry a residue was given: for each atom its formal charge,
/// hydrogens, and bonds.
#[derive(Debug, Default, PartialEq, Eq)]
struct Chemistry {
    charges: BTreeMap<String, i8>,
    hydrogens: BTreeMap<String, Option<usize>>,
    /// The orders of the bonds from each atom to the atoms of one name in
    /// residues of one component.
    bonds: BTreeMap<[String; 3], Vec<BondOrder>>,
}

impl Chemistry {
    /// The kinds of facts in which two residues differ.
    fn differences(&self, other: &Self) -> Vec<&'static str> {
        [
            ("charges", self.charges != other.charges),
            ("hydrogens", self.hydrogens != other.hydrogens),
            ("bonds", self.bonds != other.bonds),
        ]
        .into_iter()
        .filter_map(|(name, differs)| differs.then_some(name))
        .collect()
    }
}

struct Read {
    /// Whether the structure's chemistry is perceived without an error.
    perceived: bool,
    residues: BTreeMap<Residue, Chemistry>,
    /// The residues read with a force field's template.
    force_field: BTreeSet<Residue>,
    /// The residues whose atoms or hydrogens the dictionary's template does
    /// not fit.
    unmatched: BTreeSet<Residue>,
    time: Duration,
}

fn read(path: &Path, text: &str, connectivity: ConnectivityOptions) -> Result<Read> {
    let options = StructureInterpretOptions {
        model_selection: ModelSelection::First,
        connectivity,
        ..StructureInterpretOptions::default()
    };
    let pdb = path.extension().is_some_and(|extension| extension == "pdb");
    let (interpretation, time) = if pdb {
        let document = pdb::parse_str(text, Default::default())?;
        let start = Instant::now();
        (document.interpret(options)?, start.elapsed())
    } else {
        let document = mmcif::parse_str(text, Default::default())?;
        let start = Instant::now();
        (document.interpret(options)?, start.elapsed())
    };
    let (structure, provenance, report) = interpretation.into_parts();
    let perception = Perception::of(structure.topology());
    let perceived = perception.is_ok();
    // Without perception, no atom has a number of hydrogens.
    let perception = perception.unwrap_or_else(|_| Perception::empty(structure.topology()));
    let keys = residue_keys(structure.topology(), &provenance);
    let mut read = Read {
        residues: chemistry(structure.topology(), &perception, &provenance),
        perceived,
        force_field: BTreeSet::new(),
        unmatched: BTreeSet::new(),
        time,
    };
    for issue in &report.issues {
        let message = issue.message();
        let set = if message.contains(" fits no dictionary template. It is read with the ") {
            &mut read.force_field
        } else if message.starts_with("The Chemical Component Dictionary entry of component ")
            && (message.contains(" does not name ")
                || message.contains(" has no room for the hydrogens of "))
        {
            &mut read.unmatched
        } else {
            continue;
        };
        set.extend(issue.residues().iter().map(|residue| keys[residue].clone()));
    }
    Ok(read)
}

/// The component and source place of each residue of `topology`.
fn residue_keys(
    topology: &Topology,
    provenance: &StructureProvenance,
) -> BTreeMap<ResidueIndex, Residue> {
    let model = provenance.selected_model().unwrap_or_default();
    topology
        .atom_ids()
        .filter_map(|atom| {
            let source = provenance.atom(atom)?;
            let residue = topology.residue_of(atom)?;
            Some((residue.index(), residue_of(source, model)))
        })
        .collect()
}

fn chemistry(
    topology: &Topology,
    perception: &Perception,
    provenance: &StructureProvenance,
) -> BTreeMap<Residue, Chemistry> {
    let model = provenance.selected_model().unwrap_or_default();
    let atoms = topology
        .atom_ids()
        .filter_map(|atom| {
            let source = provenance.atom(atom)?;
            Some((atom, (residue_of(source, model), source.atom_name())))
        })
        .collect::<BTreeMap<_, _>>();
    let mut residues = BTreeMap::<_, Chemistry>::new();
    for (&id, (residue, name)) in &atoms {
        let atom = topology
            .atom(id)
            .expect("provenance names atoms of the topology");
        let chemistry = residues.entry(residue.clone()).or_default();
        let name = (*name).to_owned();
        let bonds = topology
            .incident_bonds(id)
            .expect("provenance names atoms of the topology");
        for (_, bond) in bonds {
            let partner = if bond.a() == id { bond.b() } else { bond.a() };
            let (partner_residue, partner_name) = &atoms[&partner];
            let bonded = [
                name.clone(),
                partner_residue.0.clone(),
                (*partner_name).to_owned(),
            ];
            chemistry
                .bonds
                .entry(bonded)
                .or_default()
                .push(bond.order());
        }
        chemistry.charges.insert(name.clone(), atom.formal_charge());
        chemistry
            .hydrogens
            .insert(name, perception.total_hydrogens(topology, id));
    }
    residues
}

/// How the residues of one component changed.
#[derive(Default)]
struct Gain {
    residues: usize,
    changed: BTreeMap<&'static str, usize>,
}

#[derive(Default)]
struct Comparison {
    lines: Vec<String>,
    residues: usize,
    /// Residues without a template, by component.
    missing: BTreeMap<String, usize>,
    /// Those of them whose atoms or hydrogens the dictionary's template
    /// does not fit.
    unmatched: BTreeMap<String, usize>,
    gained: BTreeMap<String, Gain>,
    times: [Duration; 2],
    /// The entries that fail to read alike either way.
    unread: Vec<String>,
}

impl Comparison {
    fn add(&mut self, path: &Path, dictionary: &Arc<ComponentDictionary>) -> Result<()> {
        let text = std::fs::read_to_string(path)?;
        let entry = path.file_name().unwrap_or_default().to_string_lossy();
        let without = read(path, &text, ConnectivityOptions::default());
        let with = ConnectivityOptions {
            dictionary: Some(Arc::clone(dictionary)),
            ..ConnectivityOptions::default()
        };
        let with = read(path, &text, with);
        let (without, with) = match (without, with) {
            (Ok(without), Ok(with)) => (without, with),
            (Err(without), Err(with)) if without.to_string() == with.to_string() => {
                self.unread.push(entry.into_owned());
                return Ok(());
            }
            (without, with) => {
                let outcome = |read: Result<Read>| match read {
                    Ok(_) => "reads".to_owned(),
                    Err(error) => error.to_string(),
                };
                self.lines.push(format!(
                    "{entry}: without: {}; with: {}",
                    outcome(without),
                    outcome(with)
                ));
                return Ok(());
            }
        };
        self.times[0] += without.time;
        self.times[1] += with.time;
        self.residues += without.residues.len();
        if without.perceived != with.perceived {
            self.lines.push(format!(
                "{entry}: perceived: without: {}; with: {}",
                without.perceived, with.perceived
            ));
        }
        for (residue, before) in &without.residues {
            let id = &residue.0;
            let after = with.residues.get(residue);
            let mut differences = after.map_or(vec!["residue"], |after| before.differences(after));
            // Without perception, no atom has a number of hydrogens.
            if without.perceived != with.perceived {
                differences.retain(|&difference| difference != "hydrogens");
            }
            let templated = ComponentLibrary::bundled().get(id).is_some()
                || without.force_field.contains(residue);
            if !templated && !dictionary.contains(id) {
                *self.missing.entry(id.clone()).or_default() += 1;
            }
            if with.unmatched.contains(residue) {
                *self.unmatched.entry(id.clone()).or_default() += 1;
            }
            if !templated && dictionary.contains(id) && !with.unmatched.contains(residue) {
                let gain = self.gained.entry(id.clone()).or_default();
                gain.residues += 1;
                for difference in differences {
                    *gain.changed.entry(difference).or_default() += 1;
                }
            } else if !differences.is_empty() {
                self.lines.push(format!(
                    "{entry}: {} at {}: {}",
                    residue.0,
                    residue.1,
                    differences.join(", ")
                ));
            }
        }
        Ok(())
    }

    fn merge(&mut self, other: Self) {
        self.lines.extend(other.lines);
        self.unread.extend(other.unread);
        self.residues += other.residues;
        for (into, from) in [
            (&mut self.unmatched, other.unmatched),
            (&mut self.missing, other.missing),
        ] {
            for (id, count) in from {
                *into.entry(id).or_default() += count;
            }
        }
        for (id, gain) in other.gained {
            let into = self.gained.entry(id).or_default();
            into.residues += gain.residues;
            for (difference, count) in gain.changed {
                *into.changed.entry(difference).or_default() += count;
            }
        }
        for (into, from) in self.times.iter_mut().zip(other.times) {
            *into += from;
        }
    }
}

fn compare_entries(dictionary: &Arc<ComponentDictionary>, entries: &[PathBuf]) -> Result<()> {
    let parts = std::thread::scope(|scope| {
        let workers = (0..WORKERS)
            .map(|worker| {
                scope.spawn(move || {
                    let mut comparison = Comparison::default();
                    for path in entries.iter().skip(worker).step_by(WORKERS) {
                        comparison.add(path, dictionary)?;
                    }
                    Ok(comparison)
                })
            })
            .collect::<Vec<_>>();
        workers
            .into_iter()
            .map(|worker| worker.join().expect("workers do not panic"))
            .collect::<Result<Vec<_>>>()
    })?;
    let mut total = Comparison::default();
    for part in parts {
        total.merge(part);
    }
    total.lines.sort();
    total.unread.sort();

    println!("| component | residues with a new template | charges | hydrogens | bonds |");
    println!("|---|---:|---:|---:|---:|");
    let changed = |gain: &Gain, name| gain.changed.get(name).copied().unwrap_or_default();
    for (id, gain) in &total.gained {
        println!(
            "| {id} | {} | {} | {} | {} |",
            gain.residues,
            changed(gain, "charges"),
            changed(gain, "hydrogens"),
            changed(gain, "bonds"),
        );
    }
    println!(
        "{} entries; {} residues; {} residues of {} components gain a template; \
         interpretation {:.2} s without and {:.2} s with the dictionary",
        entries.len(),
        total.residues,
        total
            .gained
            .values()
            .map(|gain| gain.residues)
            .sum::<usize>(),
        total.gained.len(),
        total.times[0].as_secs_f64(),
        total.times[1].as_secs_f64(),
    );
    println!("components the dictionary lacks: {:?}", total.missing);
    println!("residues unlike the dictionary's: {:?}", total.unmatched);
    println!("entries that fail to read either way: {:?}", total.unread);
    println!("other differences: {}", total.lines.len());
    for line in &total.lines {
        println!("{line}");
    }
    Ok(())
}
