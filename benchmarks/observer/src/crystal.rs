//! Crystal symmetry of wwPDB entries: the space group Kekule reads, the
//! symmetry mates around the model, and the links to symmetry mates.
//!
//! `kekule-observe crystal [--distance Å] [--threads N,N,...] [--sites]
//! <entry>...` reads each PDB or mmCIF entry (`.pdb`, `.ent`, `.cif`, also
//! gzip-free text only) and writes one JSON line per entry, in argument
//! order:
//!
//! - the crystal: cell vectors and origin in Å, the space group's name,
//!   number and operations, and what reading it reported;
//! - the mates within the distance: counts of copies, mate atoms and atoms
//!   on special positions, the number of pairs of a model atom and a mate
//!   within the distance, and the pairs closer than 2.2 Å;
//! - every link to a symmetry mate with its atoms, its copies, its
//!   distance, and the distance its record states;
//! - the time of the search and a digest of its result for each thread
//!   count, which must agree;
//! - with `--sites`, the model's atoms as the reference observer reads
//!   them: element, occupancy and coordinates in Å.
//!
//! The Python comparison and the cctbx reference observer read these lines.

use std::collections::hash_map::DefaultHasher;
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::io::{self, Write};
use std::num::NonZeroUsize;
use std::time::Instant;

use kekule::crystal::{symmetry_mates_with, Crystal, SymmetryMates};
use kekule::macromolecular::{ModelSelection, StructureInterpretOptions, StructureInterpretation};
use kekule::math::Point3;
use kekule::parallel::{Run, ScopedThreads};
use kekule::structure::Structure;
use kekule::units::{Quantity, ANGSTROM};
use kekule::{mmcif, pdb};
use serde_json::{json, Value};

/// Pairs of atoms of different copies nearer than this, in Å, are listed.
const CLOSE: f64 = 2.2;

struct Options {
    distance: f64,
    threads: Vec<usize>,
    sites: bool,
    paths: Vec<String>,
}

fn options(arguments: &[String]) -> Result<Options, String> {
    let mut options = Options {
        distance: 4.0,
        threads: vec![1],
        sites: false,
        paths: Vec::new(),
    };
    let mut arguments = arguments.iter();
    while let Some(argument) = arguments.next() {
        match argument.as_str() {
            "--distance" => {
                options.distance = arguments
                    .next()
                    .and_then(|value| value.parse().ok())
                    .filter(|&value: &f64| value > 0.0 && value.is_finite())
                    .ok_or("--distance needs a positive number of Å")?;
            }
            "--threads" => {
                options.threads = arguments
                    .next()
                    .map(|value| {
                        value
                            .split(',')
                            .map(|count| count.parse::<usize>().ok().filter(|&count| count > 0))
                            .collect::<Option<Vec<_>>>()
                    })
                    .unwrap_or_default()
                    .filter(|counts| !counts.is_empty())
                    .ok_or("--threads needs positive integers separated by commas")?;
            }
            "--sites" => options.sites = true,
            "--list" => {
                let path = arguments.next().ok_or("--list needs a file of paths")?;
                let text = std::fs::read_to_string(path).map_err(|error| error.to_string())?;
                options.paths.extend(
                    text.lines()
                        .map(str::trim)
                        .filter(|line| !line.is_empty())
                        .map(str::to_owned),
                );
            }
            other if other.starts_with("--") => return Err(format!("unknown argument {other:?}")),
            path => options.paths.push(path.to_owned()),
        }
    }
    if options.paths.is_empty() {
        return Err("crystal needs at least one entry".to_owned());
    }
    Ok(options)
}

/// Runs the `crystal` subcommand.
pub(crate) fn run(arguments: &[String]) -> Result<(), String> {
    let options = options(arguments)?;
    let stdout = io::stdout();
    let mut out = stdout.lock();
    for path in &options.paths {
        let line = match observe(path, &options) {
            Ok(mut value) => {
                value["path"] = json!(path);
                value["status"] = json!("ok");
                value
            }
            Err(message) => json!({"path": path, "status": "error", "message": message}),
        };
        writeln!(out, "{line}").map_err(|error| error.to_string())?;
    }
    Ok(())
}

/// The interpretation of an entry, and the distance each of its connection
/// records states, by connection ID for mmCIF and by source line for PDB.
fn interpret(
    path: &str,
    text: &str,
) -> Result<(StructureInterpretation, HashMap<String, f64>), String> {
    let options = StructureInterpretOptions::default().with_model_selection(ModelSelection::First);
    let lower = path.to_ascii_lowercase();
    let mut stated = HashMap::new();
    if lower.ends_with(".cif") || lower.ends_with(".mmcif") {
        let document =
            mmcif::parse_str(text, Default::default()).map_err(|error| error.to_string())?;
        for block in document.blocks() {
            let Some(table) = block.loop_with_tag("_struct_conn.id") else {
                if let (Some(id), Some(distance)) = (
                    block.item("_struct_conn.id"),
                    block.item("_struct_conn.pdbx_dist_value"),
                ) {
                    if let Some(distance) = distance
                        .optional_text()
                        .and_then(|text| text.parse::<f64>().ok())
                    {
                        stated.insert(id.text().to_owned(), distance);
                    }
                }
                continue;
            };
            let (Some(id), Some(distance)) = (
                table.column_index("_struct_conn.id"),
                table.column_index("_struct_conn.pdbx_dist_value"),
            ) else {
                continue;
            };
            for row in 0..table.row_count() {
                let value = |column: usize| table.value_at(row, column)?.optional_text();
                if let (Some(id), Some(distance)) = (
                    value(id),
                    value(distance).and_then(|text| text.parse::<f64>().ok()),
                ) {
                    stated.insert(id.to_owned(), distance);
                }
            }
        }
        let interpretation = document
            .interpret(options)
            .map_err(|error| error.to_string())?;
        Ok((interpretation, stated))
    } else {
        // `LINK` and `SSBOND` records state the distance in columns 74-78.
        for (line, record) in text.lines().enumerate() {
            if record.starts_with("LINK  ") || record.starts_with("SSBOND") {
                if let Some(distance) = record
                    .get(73..78.min(record.len()))
                    .and_then(|field| field.trim().parse::<f64>().ok())
                {
                    stated.insert(format!("line {}", line + 1), distance);
                }
            }
        }
        let interpretation = pdb::parse_str(text, Default::default())
            .map_err(|error| error.to_string())?
            .interpret(options)
            .map_err(|error| error.to_string())?;
        Ok((interpretation, stated))
    }
}

/// Canonical positions, in nm, as Å.
fn angstroms(points: &[Point3]) -> Vec<Point3> {
    points
        .iter()
        .map(|point| Point3::new(point.x * 10.0, point.y * 10.0, point.z * 10.0))
        .collect()
}

fn xyz(point: Point3) -> [f64; 3] {
    [point.x, point.y, point.z]
}

fn observe(path: &str, options: &Options) -> Result<Value, String> {
    let text = std::fs::read_to_string(path).map_err(|error| error.to_string())?;
    let started = Instant::now();
    let (interpretation, stated) = interpret(path, &text)?;
    let read_seconds = started.elapsed().as_secs_f64();
    let structure = interpretation.structure();
    let provenance = interpretation.provenance();
    let mut issues = Vec::new();
    let mut unplaced = Vec::new();
    for issue in interpretation.report().issues() {
        let message = issue.message();
        if is_crystal_issue(message) {
            issues.push(message.to_owned());
        } else if let Some(link) = unplaced_link(message) {
            unplaced.push(link);
        }
    }
    let points = angstroms(structure.positions().values().into_value());
    let mut links = Vec::new();
    if let Some(crystal) = provenance.crystal() {
        let names = labels(structure);
        for link in provenance.symmetry_links() {
            let key = link_key(link.connection_id(), link.source_line());
            let indices = link
                .atoms()
                .iter()
                .filter_map(|&atom| structure.topology().atom_index(atom))
                .collect::<Vec<_>>();
            let atoms = indices
                .iter()
                .map(|atom| names[atom.index()].as_str())
                .collect::<Vec<_>>();
            // The distance between the partners under their copies.
            let distance = match indices.as_slice() {
                [left, right] => {
                    let [left_copy, right_copy] = link.copies();
                    let place = |copy, atom: usize| {
                        crystal
                            .image(copy, Quantity::new(points[atom], ANGSTROM))
                            .map_err(|error| error.to_string())?
                            .value_in(ANGSTROM)
                            .map_err(|error| error.to_string())
                    };
                    let left = place(left_copy, left.index())?;
                    let right = place(right_copy, right.index())?;
                    Some((left - right).norm())
                }
                _ => None,
            };
            links.push(json!({
                "id": key,
                "atoms": atoms,
                "type": link.connection_type(),
                "copies": link.copies().map(|copy| copy.to_string()),
                "distance": distance,
                "stated": stated.get(&key),
            }));
        }
    }
    let mut value = json!({
        "atoms": structure.atom_count(),
        "read_seconds": read_seconds,
        "stated_space_group": provenance.space_group(),
        "issues": issues,
        "links": links,
        "unplaced_links": unplaced,
        "crystal": Value::Null,
    });
    let Some(crystal) = provenance.crystal() else {
        return Ok(value);
    };
    value["crystal"] = describe(crystal)?;
    if options.sites {
        value["sites"] = structure
            .atoms()
            .zip(&points)
            .map(|(atom, &point)| {
                json!([atom.atom().element().symbol(), atom.occupancy(), xyz(point)])
            })
            .collect();
    }
    let distance = Quantity::new(options.distance, ANGSTROM);
    let mut runs = Vec::new();
    let mut first: Option<SymmetryMates> = None;
    for &threads in &options.threads {
        let executor = ScopedThreads::new(NonZeroUsize::new(threads).expect("positive"));
        let started = Instant::now();
        let mates = symmetry_mates_with(
            structure,
            crystal,
            distance,
            Run::new().with_executor(&executor),
        )
        .map_err(|error| error.to_string())?;
        let seconds = started.elapsed().as_secs_f64();
        runs.push(json!({"threads": threads, "seconds": seconds, "digest": digest(&mates)}));
        first.get_or_insert(mates);
    }
    let mates = first.expect("at least one thread count");
    value["runs"] = json!(runs);
    value["mates"] = contacts(structure, &points, &mates, options.distance);
    Ok(value)
}

/// Whether a message is what reading the source's crystal symmetry found,
/// other than a link to a symmetry mate: its space group, symmetry
/// operations, cell, fractionalization, or non-crystallographic copies.
fn is_crystal_issue(message: &str) -> bool {
    message.starts_with("Space group ")
        || message.contains("listed symmetry operations are not those of ")
        || message.starts_with("The cell lengths and angles do not make a cell.")
        || (message.starts_with("Symmetry operation ")
            && message.contains(" does not keep the lengths and angles of the cell."))
        || message.starts_with("The stated fractionalization ")
        || message.contains(" non-crystallographic operators make copies that are not given.")
}

/// The connection identifier and the copy of a link to a symmetry mate that
/// cannot be placed, from its message: `Partner 2 of connection "covale1"
/// of type "covale" at line 40 is not found. The partner is symmetry mate
/// "2_655", which cannot be placed.`
fn unplaced_link(message: &str) -> Option<Value> {
    let (record, symmetry) =
        message.split_once(" is not found. The partner is symmetry mate \"")?;
    let symmetry = symmetry.strip_suffix("\", which cannot be placed.")?;
    let (_, record) = record.strip_prefix("Partner ")?.split_once(" of ")?;
    let id = record
        .strip_prefix("connection \"")
        .and_then(|rest| rest.split_once("\" of type "))
        .map(|(id, _)| id);
    Some(json!({"id": id, "symmetry": symmetry}))
}

/// What names a link: its connection identifier, else its source line.
fn link_key(connection_id: Option<&str>, source_line: Option<usize>) -> String {
    match (connection_id, source_line) {
        (Some(id), _) => id.to_owned(),
        (None, Some(line)) => format!("line {line}"),
        (None, None) => String::new(),
    }
}

fn describe(crystal: &Crystal) -> Result<Value, String> {
    let cell = crystal.cell();
    let vectors = cell
        .vectors()
        .value_in(ANGSTROM)
        .map_err(|error| error.to_string())?;
    let origin = cell
        .origin()
        .value_in(ANGSTROM)
        .map_err(|error| error.to_string())?;
    let group = crystal.space_group();
    Ok(json!({
        "vectors": vectors.map(|vector| [vector.x, vector.y, vector.z]),
        "origin": xyz(origin),
        "name": group.name(),
        "number": group.number(),
        "hall": group.hall_symbol(),
        "sohncke": group.is_sohncke(),
        "operations": group.operations().iter().map(ToString::to_string).collect::<Vec<_>>(),
    }))
}

/// A digest of everything a search returns, bit for bit.
fn digest(mates: &SymmetryMates) -> String {
    let mut hasher = DefaultHasher::new();
    for copy in mates.copies() {
        copy.hash(&mut hasher);
    }
    for mate in mates.mates() {
        mate.atom().hash(&mut hasher);
        mate.copy().hash(&mut hasher);
        let point = mate.position().into_value();
        for value in xyz(point) {
            value.to_bits().hash(&mut hasher);
        }
    }
    for special in mates.special_positions() {
        special.hash(&mut hasher);
    }
    format!("{:016x}", hasher.finish())
}

/// The pairs of a model atom and a mate within `distance` Å, counted with a
/// cell grid of this observer's own.
fn contacts(
    structure: &Structure,
    points: &[Point3],
    mates: &SymmetryMates,
    distance: f64,
) -> Value {
    let images = angstroms(mates.positions().values().into_value());
    let cell =
        |point: &Point3| [point.x, point.y, point.z].map(|value| (value / distance).floor() as i64);
    let mut grid = HashMap::<[i64; 3], Vec<usize>>::new();
    for (index, point) in points.iter().enumerate() {
        grid.entry(cell(point)).or_default().push(index);
    }
    let names = labels(structure);
    let occupancies = structure
        .atoms()
        .map(|view| view.occupancy())
        .collect::<Vec<_>>();
    let mut pairs = 0_usize;
    let mut heavy_pairs = 0_usize;
    let mut closest = f64::INFINITY;
    let mut close = Vec::new();
    let hydrogen = structure
        .atoms()
        .map(|atom| atom.atom().element().atomic_number() == 1)
        .collect::<Vec<_>>();
    for (mate, image) in mates.mates().zip(&images) {
        let [x, y, z] = cell(image);
        let source = mate.atom().index();
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(near) = grid.get(&[x + dx, y + dy, z + dz]) else {
                        continue;
                    };
                    for &atom in near {
                        let separation = (points[atom] - *image).norm();
                        if separation > distance {
                            continue;
                        }
                        pairs += 1;
                        if hydrogen[atom] || hydrogen[source] {
                            continue;
                        }
                        heavy_pairs += 1;
                        closest = closest.min(separation);
                        if separation < CLOSE {
                            close.push(json!({
                                "atom": names[atom],
                                "mate": names[source],
                                "copy": mate.copy().to_string(),
                                "distance": separation,
                                "occupancies": [occupancies[atom], occupancies[source]],
                            }));
                        }
                    }
                }
            }
        }
    }
    json!({
        "distance": distance,
        "copies": mates.copies().iter().map(ToString::to_string).collect::<Vec<_>>(),
        "atoms": mates.atom_count(),
        "special": mates.special_positions().iter().map(|special| {
            json!([names[special.atom().index()], special.copy().to_string()])
        }).collect::<Vec<_>>(),
        "pairs": pairs,
        "heavy_pairs": heavy_pairs,
        "closest": if closest.is_finite() { json!(closest) } else { Value::Null },
        "close": close,
    })
}

/// Each atom as `chain/residue number/atom`, by dense index.
fn labels(structure: &Structure) -> Vec<String> {
    structure
        .atoms()
        .map(|view| {
            let site = view.atom_site();
            match site {
                Some(site) => {
                    let residue = site.residue();
                    format!(
                        "{}/{} {}/{}",
                        residue.chain().label_id(),
                        residue.name(),
                        residue.author_seq_id().unwrap_or("?"),
                        site.metadata()
                            .label_atom_id()
                            .or(site.metadata().auth_atom_id())
                            .unwrap_or("?")
                    )
                }
                None => format!("atom {}", view.index().index()),
            }
        })
        .collect()
}
