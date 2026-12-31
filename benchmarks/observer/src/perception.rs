//! Bond orders perceived from the coordinates of wwPDB Chemical Component
//! Dictionary components, beside the dictionary's own chemistry.
//!
//! `kekule-observe perception <components.cif>` reads the dictionary as
//! plain mmCIF text and writes JSON lines in dictionary order: one
//! `component` line per data block with the dictionary's facts about its
//! heavy atoms, then one `observation` line per mode whose coordinates are
//! complete. Atoms are keyed by their place among the component's heavy
//! atoms and bonds by their place among its bonds between heavy atoms, so
//! the Python comparison and the reference observer read the same facts.
//!
//! Kekule is given the dictionary's atoms and connectivity with every bond
//! single, every charge zero and no implicit hydrogens. A bond between a
//! metal and a non-metal is given as coordination ([`BondOrder::Dative`]),
//! as Kekule's readers represent it.

use std::collections::{BTreeMap, HashMap};
use std::io::{self, Write};
use std::panic::{self, AssertUnwindSafe};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

use kekule::bond_orders::{assign_bond_orders, BondOrderIssue, BondOrderOptions};
use kekule::diagnostics::ChemistryErrorKind;
use kekule::math::Point3;
use kekule::mmcif::{self, MmcifBlock};
use kekule::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};
use kekule::perception::Perception;
use kekule::structure::Positions;
use kekule::topology::TopologyEditor;
use serde_json::{json, Value};

/// A mode: its name, whether it reads ideal coordinates, whether hydrogens
/// are kept, and whether the total charge is stated.
const MODES: [(&str, bool, bool, bool); 6] = [
    ("ideal+H", true, true, false),
    ("ideal-H", true, false, false),
    ("ideal-H+q", true, false, true),
    ("model+H", false, true, false),
    ("model-H", false, false, false),
    ("model-H+q", false, false, true),
];

/// One atom of a component, as the dictionary states it.
#[derive(Debug, Clone)]
struct DictionaryAtom {
    name: String,
    element: Element,
    charge: i8,
    ideal: Option<[f64; 3]>,
    model: Option<[f64; 3]>,
}

/// One component of the dictionary.
#[derive(Debug, Clone)]
struct Component {
    id: String,
    atoms: Vec<DictionaryAtom>,
    /// Atom indices and the drawn order, one to four.
    bonds: Vec<(usize, usize, u8)>,
}

/// The dictionary's chemistry of a component, with bonds to metals read as
/// coordination.
#[derive(Debug, Clone)]
struct Truth {
    /// The charge of each atom once a metal bond that the dictionary draws
    /// as covalent is read as a bond from the donor's anion.
    charges: Vec<i8>,
    /// The hydrogen atoms bonded to each atom.
    hydrogens: Vec<u8>,
    /// Whether every non-metal heavy atom is in a valence that Kekule's
    /// valence model allows.
    valid: bool,
    has_metal: bool,
}

/// Whether Kekule's valence model allows an atom of an element, at a
/// charge, a bond order sum: `(atomic number, charge, valence)`.
type ValenceCache = HashMap<(u8, i8, u8), bool>;

/// Why a data block is not observed.
type Skipped = &'static str;

/// The rows of the category that `tags` belong to, in tag order, whether
/// the block writes it as a loop or as scalar items. Missing values and
/// absent tags are `None`.
fn rows(block: &MmcifBlock, tags: &[&str]) -> Vec<Vec<Option<String>>> {
    if let Some(table) = block.loop_with_tag(tags[0]) {
        let columns = tags
            .iter()
            .map(|tag| table.column_index(tag))
            .collect::<Vec<_>>();
        return (0..table.row_count())
            .map(|row| {
                columns
                    .iter()
                    .map(|column| {
                        let value = table.value_at(row, (*column)?)?;
                        value.optional_text().map(str::to_owned)
                    })
                    .collect()
            })
            .collect();
    }
    if block.item(tags[0]).is_none() {
        return Vec::new();
    }
    vec![tags
        .iter()
        .map(|tag| block.item(tag)?.optional_text().map(str::to_owned))
        .collect()]
}

/// The element of a `type_symbol`, which the dictionary writes in capitals.
/// Deuterium and tritium are hydrogen.
fn element(symbol: &str) -> Option<Element> {
    if symbol.eq_ignore_ascii_case("D") || symbol.eq_ignore_ascii_case("T") {
        return Some(Element::H);
    }
    let mut cased = String::with_capacity(symbol.len());
    for (index, character) in symbol.chars().enumerate() {
        cased.push(if index == 0 {
            character.to_ascii_uppercase()
        } else {
            character.to_ascii_lowercase()
        });
    }
    Element::from_symbol(&cased)
}

fn point(values: &[Option<String>]) -> Option<[f64; 3]> {
    let mut point = [0.0; 3];
    for (axis, value) in values.iter().enumerate() {
        point[axis] = value
            .as_ref()?
            .parse()
            .ok()
            .filter(|v: &f64| v.is_finite())?;
    }
    Some(point)
}

/// Reads a released component with at least two heavy atoms and one bond.
fn read(block: &MmcifBlock) -> Result<Component, Skipped> {
    let status = block
        .item("_chem_comp.pdbx_release_status")
        .and_then(|value| value.optional_text().map(str::to_owned));
    if status.as_deref() != Some("REL") {
        return Err("not released");
    }
    let id = block
        .item("_chem_comp.id")
        .map_or_else(|| block.name().to_owned(), |value| value.text().to_owned());
    let mut atoms = Vec::new();
    let mut index = HashMap::new();
    for row in rows(
        block,
        &[
            "_chem_comp_atom.atom_id",
            "_chem_comp_atom.type_symbol",
            "_chem_comp_atom.charge",
            "_chem_comp_atom.model_Cartn_x",
            "_chem_comp_atom.model_Cartn_y",
            "_chem_comp_atom.model_Cartn_z",
            "_chem_comp_atom.pdbx_model_Cartn_x_ideal",
            "_chem_comp_atom.pdbx_model_Cartn_y_ideal",
            "_chem_comp_atom.pdbx_model_Cartn_z_ideal",
        ],
    ) {
        let name = row[0].clone().ok_or("atom without a name")?;
        let element = row[1]
            .as_deref()
            .and_then(element)
            .ok_or("unknown element")?;
        let charge = match &row[2] {
            Some(text) => text.parse().map_err(|_| "unreadable charge")?,
            None => 0,
        };
        if index.insert(name.clone(), atoms.len()).is_some() {
            return Err("repeated atom name");
        }
        atoms.push(DictionaryAtom {
            name,
            element,
            charge,
            model: point(&row[3..6]),
            ideal: point(&row[6..9]),
        });
    }
    let mut bonds = Vec::new();
    for row in rows(
        block,
        &[
            "_chem_comp_bond.atom_id_1",
            "_chem_comp_bond.atom_id_2",
            "_chem_comp_bond.value_order",
        ],
    ) {
        let end = |name: &Option<String>| {
            name.as_ref()
                .and_then(|name| index.get(name).copied())
                .ok_or("bond to an unknown atom")
        };
        let (a, b) = (end(&row[0])?, end(&row[1])?);
        let order = match row[2].as_deref().map(str::to_ascii_uppercase).as_deref() {
            Some("SING") => 1,
            Some("DOUB") => 2,
            Some("TRIP") => 3,
            Some("QUAD") => 4,
            _ => return Err("unknown bond order"),
        };
        if a == b {
            return Err("bond of an atom to itself");
        }
        bonds.push((a, b, order));
    }
    let heavy = atoms
        .iter()
        .filter(|atom| atom.element != Element::H)
        .count();
    if heavy < 2 || bonds.is_empty() {
        return Err("fewer than two heavy atoms or no bond");
    }
    Ok(Component { id, atoms, bonds })
}

/// Whether Kekule's valence model allows `element` at `charge` a bond order
/// sum of `valence`: perception of the atom with that many hydrogen atoms
/// succeeds and infers no further hydrogen.
fn fits(cache: &mut ValenceCache, element: Element, charge: i8, valence: u8) -> bool {
    *cache
        .entry((element.atomic_number(), charge, valence))
        .or_insert_with(|| {
            let probe = || {
                let mut editor = TopologyEditor::new();
                let atom = editor
                    .add_atom(
                        Atom::new(element)
                            .with_formal_charge(charge)
                            .with_hydrogens(ImplicitHydrogens::Inferred),
                    )
                    .ok()?;
                for _ in 0..valence {
                    let hydrogen = editor.add_atom(Atom::new(Element::H)).ok()?;
                    editor.add_bond(atom, hydrogen, BondOrder::Single).ok()?;
                }
                let (topology, _) = editor.finish().ok()?;
                let perception = Perception::of(&topology).ok()?;
                let atom = topology.atom_ids().next()?;
                perception.implicit_hydrogens(&topology, atom)
            };
            probe() == Some(0)
        })
}

/// The dictionary's chemistry in the reading Kekule assigns: a bond to a
/// metal is coordination, so a donor whose valence counts such a bond is
/// the anion that gives the pair.
fn truth(component: &Component, cache: &mut ValenceCache) -> Truth {
    let count = component.atoms.len();
    let mut hydrogens = vec![0_u8; count];
    let mut valence = vec![0_u8; count];
    let mut metal_valence = vec![0_u8; count];
    for &(a, b, order) in &component.bonds {
        for (atom, other) in [(a, b), (b, a)] {
            let other = component.atoms[other].element;
            if other == Element::H {
                hydrogens[atom] += 1;
            }
            if other.is_metal() {
                metal_valence[atom] = metal_valence[atom].saturating_add(order);
            } else {
                valence[atom] = valence[atom].saturating_add(order);
            }
        }
    }
    let mut charges = vec![0_i8; count];
    let mut valid = true;
    let mut has_metal = false;
    for (index, atom) in component.atoms.iter().enumerate() {
        charges[index] = atom.charge;
        if atom.element.is_metal() {
            has_metal = true;
            continue;
        }
        if atom.element == Element::H {
            continue;
        }
        let mut found = false;
        // The most metal bonds that the drawn charge counts as covalent.
        for covalent in (0..=metal_valence[index]).rev() {
            if !fits(cache, atom.element, atom.charge, valence[index] + covalent) {
                continue;
            }
            let Some(ionic) = i8::try_from(covalent)
                .ok()
                .and_then(|covalent| atom.charge.checked_sub(covalent))
            else {
                continue;
            };
            charges[index] = ionic;
            found = covalent == 0 || fits(cache, atom.element, ionic, valence[index]);
            if found {
                break;
            }
        }
        // A nitro group or an amine oxide drawn with five bonds.
        if !found
            && atom.element == Element::N
            && atom.charge == 0
            && valence[index] + metal_valence[index] == 5
        {
            found = true;
        }
        valid &= found;
    }
    Truth {
        charges,
        hydrogens,
        valid,
        has_metal,
    }
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3)
        .map(|axis| (a[axis] - b[axis]).powi(2))
        .sum::<f64>()
        .sqrt()
}

/// The root mean square difference, in ångström, of the model and ideal
/// lengths of the bonds between heavy atoms, or `None` when a coordinate
/// of either set is missing.
fn quality(component: &Component) -> Option<f64> {
    let mut sum = 0.0;
    let mut count = 0_u32;
    for &(a, b, _) in &component.bonds {
        let (a, b) = (&component.atoms[a], &component.atoms[b]);
        if a.element == Element::H || b.element == Element::H {
            continue;
        }
        let ideal = distance(a.ideal?, b.ideal?);
        let model = distance(a.model?, b.model?);
        sum += (ideal - model).powi(2);
        count += 1;
    }
    (count > 0).then(|| (sum / f64::from(count)).sqrt())
}

/// What Kekule assigns to a component in one mode, or `None` when a
/// coordinate of an atom the mode keeps is missing.
fn observe(
    component: &Component,
    ideal: bool,
    with_hydrogens: bool,
    total_charge: Option<i32>,
) -> Option<Value> {
    let kept = component
        .atoms
        .iter()
        .map(|atom| with_hydrogens || atom.element != Element::H)
        .collect::<Vec<_>>();
    let mut points = Vec::new();
    for (atom, _) in component.atoms.iter().zip(&kept).filter(|(_, kept)| **kept) {
        let [x, y, z] = if ideal { atom.ideal } else { atom.model }?;
        points.push(Point3::new(x, y, z));
    }
    let outcome = panic::catch_unwind(AssertUnwindSafe(|| {
        assign(component, &kept, points, total_charge)
    }));
    let value = match outcome {
        Ok(Ok(value)) => value,
        Ok(Err(message)) => json!({"error": message}),
        Err(payload) => {
            let message = payload
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| payload.downcast_ref::<&str>().map(|s| (*s).to_owned()))
                .unwrap_or_else(|| "panic".to_owned());
            json!({"error": format!("panic: {message}")})
        }
    };
    Some(value)
}

/// Builds the mode's input and assigns it. `seconds` is the time of the
/// assignment alone.
fn assign(
    component: &Component,
    kept: &[bool],
    points: Vec<Point3>,
    total_charge: Option<i32>,
) -> Result<Value, String> {
    let mut editor = TopologyEditor::new();
    let mut ids = vec![None; component.atoms.len()];
    let mut source = HashMap::new();
    for (index, atom) in component.atoms.iter().enumerate() {
        if !kept[index] {
            continue;
        }
        let id = editor
            .add_atom(Atom::new(atom.element).with_hydrogens(ImplicitHydrogens::Fixed(0)))
            .map_err(|error| format!("build: {error}"))?;
        ids[index] = Some(id);
        source.insert(id, index);
    }
    let mut bond_ids = vec![None; component.bonds.len()];
    let mut explicit = vec![0_u8; component.atoms.len()];
    for (index, &(a, b, _)) in component.bonds.iter().enumerate() {
        let (Some(left), Some(right)) = (ids[a], ids[b]) else {
            continue;
        };
        let (first, second) = (component.atoms[a].element, component.atoms[b].element);
        let order = if first.is_metal() == second.is_metal() {
            BondOrder::Single
        } else {
            BondOrder::Dative
        };
        let id = editor
            .add_bond(left, right, order)
            .map_err(|error| format!("build: {error}"))?;
        bond_ids[index] = Some(id);
        if second == Element::H {
            explicit[a] += 1;
        }
        if first == Element::H {
            explicit[b] += 1;
        }
    }
    let positions = Positions::from_angstrom(points).map_err(|error| format!("build: {error}"))?;
    let options = BondOrderOptions {
        total_charge,
        ..BondOrderOptions::default()
    };
    let (molecule, _) = editor.finish().map_err(|error| format!("build: {error}"))?;
    let started = Instant::now();
    let assigned = assign_bond_orders(&molecule, &positions, &options);
    let seconds = (started.elapsed().as_secs_f64() * 1.0e6).round() / 1.0e6;
    let (assigned, assignment) = match assigned {
        Ok((assigned, _, assignment)) => (assigned, assignment),
        Err(error) if matches!(error.kind(), ChemistryErrorKind::Limit(_)) => {
            return Ok(json!({"limit": true, "seconds": seconds}));
        }
        Err(error) => {
            let source = std::error::Error::source(&error)
                .map(|source| format!(" {source}"))
                .unwrap_or_default();
            return Err(format!("assign: {error}{source}"));
        }
    };
    // Heavy atoms in dictionary order; a metal keeps its state.
    let heavy = (0..component.atoms.len())
        .filter(|&index| component.atoms[index].element != Element::H)
        .collect::<Vec<_>>();
    let place = heavy
        .iter()
        .enumerate()
        .map(|(place, &index)| (index, place))
        .collect::<HashMap<_, _>>();
    let mut charges = vec![0_i8; heavy.len()];
    let mut hydrogens = heavy
        .iter()
        .map(|&index| explicit[index])
        .collect::<Vec<_>>();
    for atom in &assignment.atoms {
        let Some(&place) = source.get(&atom.atom).and_then(|index| place.get(index)) else {
            continue;
        };
        charges[place] = atom.formal_charge;
        hydrogens[place] += atom.implicit_hydrogens;
    }
    let unresolved = assignment
        .unresolved_atoms()
        .filter_map(|atom| source.get(&atom).and_then(|index| place.get(index)))
        .copied()
        .collect::<Vec<_>>();
    let mut orders = Vec::new();
    for (index, &(a, b, _)) in component.bonds.iter().enumerate() {
        if !place.contains_key(&a) || !place.contains_key(&b) {
            continue;
        }
        let order = bond_ids[index]
            .and_then(|id| assigned.bond(id))
            .map_or(0, |bond| bond.order().valence());
        orders.push(order);
    }
    let unreachable = assignment
        .issues
        .iter()
        .any(|issue| matches!(issue, BondOrderIssue::TotalChargeUnreachable { .. }));
    Ok(json!({
        "charges": charges,
        "hydrogens": hydrogens,
        "orders": orders,
        "unresolved": unresolved,
        "alternatives": assignment.alternatives.len(),
        "completeness": format!("{:?}", assignment.hydrogens),
        "charge_unreachable": unreachable,
        "penalty": (assignment.penalty * 1.0e3).round() / 1.0e3,
        "seconds": seconds,
    }))
}

/// The lines of one data block: its dictionary facts, then its
/// observations.
fn lines(text: &str, modes: &[&str], inputs: bool, cache: &mut ValenceCache) -> String {
    let name = text
        .lines()
        .next()
        .and_then(|line| line.strip_prefix("data_"))
        .unwrap_or_default()
        .trim();
    let skipped = |reason: &str| {
        format!(
            "{}\n",
            json!({"kind": "skipped", "id": name, "reason": reason})
        )
    };
    let document = match mmcif::parse_str(text, Default::default()) {
        Ok(document) => document,
        Err(error) => return skipped(&format!("parse: {error}")),
    };
    let component = match read(&document.blocks()[0]) {
        Ok(component) => component,
        Err(reason) => return skipped(reason),
    };
    let truth = truth(&component, cache);
    let heavy = (0..component.atoms.len())
        .filter(|&index| component.atoms[index].element != Element::H)
        .collect::<Vec<_>>();
    let place = heavy
        .iter()
        .enumerate()
        .map(|(place, &index)| (index, place))
        .collect::<BTreeMap<_, _>>();
    let of_heavy =
        |value: &dyn Fn(usize) -> Value| heavy.iter().map(|&i| value(i)).collect::<Vec<_>>();
    // What assignment can reach: the charge on the atoms that are not metals.
    let target_charge = component
        .atoms
        .iter()
        .zip(&truth.charges)
        .filter(|(atom, _)| !atom.element.is_metal())
        .map(|(_, &charge)| i32::from(charge))
        .sum::<i32>();
    let mut facts = json!({
        "kind": "component",
        "id": component.id,
        "names": of_heavy(&|i| json!(component.atoms[i].name)),
        "elements": of_heavy(&|i| json!(component.atoms[i].element.symbol())),
        "metals": of_heavy(&|i| json!(component.atoms[i].element.is_metal())),
        "charges": of_heavy(&|i| json!(truth.charges[i])),
        "hydrogens": of_heavy(&|i| json!(truth.hydrogens[i])),
        "bonds": component
            .bonds
            .iter()
            .filter_map(|&(a, b, order)| Some(json!([place.get(&a)?, place.get(&b)?, order])))
            .collect::<Vec<_>>(),
        "has_metal": truth.has_metal,
        "valid": truth.valid,
        "target_charge": target_charge,
        "net_charge": component.atoms.iter().map(|atom| i32::from(atom.charge)).sum::<i32>(),
        "quality": quality(&component),
    });
    if inputs {
        let coordinates = |ideal: bool| {
            component
                .atoms
                .iter()
                .map(|atom| json!(if ideal { atom.ideal } else { atom.model }))
                .collect::<Vec<_>>()
        };
        facts["inputs"] = json!({
            "symbols": component.atoms.iter().map(|atom| atom.element.symbol()).collect::<Vec<_>>(),
            "ideal": coordinates(true),
            "model": coordinates(false),
            "bonds": component.bonds.iter().map(|&(a, b, _)| [a, b]).collect::<Vec<_>>(),
            "heavy": heavy,
        });
    }
    let mut out = format!("{facts}\n");
    for (mode, ideal, with_hydrogens, with_charge) in MODES {
        if !modes.contains(&mode) {
            continue;
        }
        let total = with_charge.then_some(target_charge);
        let Some(mut value) = observe(&component, ideal, with_hydrogens, total) else {
            continue;
        };
        value["kind"] = json!("observation");
        value["id"] = json!(component.id);
        value["mode"] = json!(mode);
        out.push_str(&format!("{value}\n"));
    }
    out
}

/// The byte ranges of the data blocks of a CIF text: each starts at a
/// `data_` line outside a semicolon text field.
fn blocks(text: &str) -> Vec<(usize, usize)> {
    let mut starts = Vec::new();
    let mut in_text_field = false;
    let mut offset = 0;
    for line in text.split_inclusive('\n') {
        if line.starts_with(';') {
            in_text_field = !in_text_field;
        } else if !in_text_field && line.starts_with("data_") {
            starts.push(offset);
        }
        offset += line.len();
    }
    starts
        .iter()
        .enumerate()
        .map(|(index, &start)| (start, starts.get(index + 1).copied().unwrap_or(text.len())))
        .collect()
}

/// Output in block order from workers that finish in any order.
#[derive(Debug)]
struct Ordered<W: Write> {
    out: W,
    next: usize,
    ready: BTreeMap<usize, String>,
    failed: bool,
}

impl<W: Write> Ordered<W> {
    fn push(&mut self, index: usize, text: String) {
        self.ready.insert(index, text);
        while let Some(text) = self.ready.remove(&self.next) {
            self.failed |= self.out.write_all(text.as_bytes()).is_err();
            self.next += 1;
        }
    }
}

/// Runs `kekule-observe perception <components.cif> [--jobs N] [--modes
/// a,b] [--inputs] [--only ID,ID]`. `--modes none` writes the dictionary
/// facts alone, and `--inputs` adds every atom with its coordinates to
/// them, for the reference observer.
pub(crate) fn run(arguments: &[String]) -> Result<(), String> {
    let mut path = None;
    let mut jobs = std::thread::available_parallelism().map_or(1, usize::from);
    let mut modes = MODES.map(|mode| mode.0).to_vec();
    let mut inputs = false;
    let mut only: Option<Vec<String>> = None;
    let mut arguments = arguments.iter();
    while let Some(argument) = arguments.next() {
        match argument.as_str() {
            "--jobs" => {
                jobs = arguments
                    .next()
                    .and_then(|value| value.parse().ok())
                    .filter(|&value| value > 0)
                    .ok_or("--jobs needs a positive integer")?;
            }
            "--modes" => {
                let wanted = arguments.next().ok_or("--modes needs a list")?;
                modes = MODES
                    .map(|mode| mode.0)
                    .into_iter()
                    .filter(|mode| wanted.split(',').any(|name| name == *mode))
                    .collect();
                let unknown = wanted
                    .split(',')
                    .find(|name| *name != "none" && !MODES.iter().any(|mode| mode.0 == *name));
                if let Some(unknown) = unknown {
                    return Err(format!("unknown mode {unknown:?}"));
                }
            }
            "--inputs" => inputs = true,
            "--only" => {
                let ids = arguments.next().ok_or("--only needs component ids")?;
                only = Some(ids.split(',').map(str::to_owned).collect());
            }
            other if path.is_none() && !other.starts_with("--") => path = Some(other.to_owned()),
            other => return Err(format!("unknown argument {other:?}")),
        }
    }
    let path = path.ok_or("perception needs the path of a components.cif")?;
    let text = std::fs::read_to_string(&path).map_err(|error| format!("{path}: {error}"))?;
    let mut ranges = blocks(&text);
    if let Some(only) = &only {
        ranges.retain(|&(start, end)| {
            let name = text[start..end]
                .lines()
                .next()
                .and_then(|line| line.strip_prefix("data_"))
                .unwrap_or_default()
                .trim();
            only.iter().any(|id| id == name)
        });
    }
    let ordered = Mutex::new(Ordered {
        out: io::BufWriter::new(io::stdout()),
        next: 0,
        ready: BTreeMap::new(),
        failed: false,
    });
    let next = AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..jobs.min(ranges.len().max(1)) {
            scope.spawn(|| {
                let mut cache = ValenceCache::new();
                loop {
                    let index = next.fetch_add(1, Ordering::Relaxed);
                    let Some(&(start, end)) = ranges.get(index) else {
                        break;
                    };
                    let chunk = lines(&text[start..end], &modes, inputs, &mut cache);
                    ordered
                        .lock()
                        .expect("no poisoned output")
                        .push(index, chunk);
                }
            });
        }
    });
    let mut ordered = ordered.into_inner().expect("no poisoned output");
    if ordered.failed || ordered.out.flush().is_err() {
        return Err("cannot write to standard output".to_owned());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Acetate, with ideal coordinates only.
    const ACETATE: &str = "data_ACT
#
_chem_comp.id ACT
_chem_comp.pdbx_release_status REL
#
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.model_Cartn_x
_chem_comp_atom.model_Cartn_y
_chem_comp_atom.model_Cartn_z
_chem_comp_atom.pdbx_model_Cartn_x_ideal
_chem_comp_atom.pdbx_model_Cartn_y_ideal
_chem_comp_atom.pdbx_model_Cartn_z_ideal
ACT C   C 0  ? ? ?  0.000  0.000  0.000
ACT O   O 0  ? ? ?  1.091  0.630  0.000
ACT OXT O -1 ? ? ? -1.091  0.630  0.000
ACT CH3 C 0  ? ? ?  0.000 -1.520  0.000
ACT H1  H 0  ? ? ?  1.028 -1.883  0.000
ACT H2  D 0  ? ? ? -0.514 -1.883  0.890
ACT H3  H 0  ? ? ? -0.514 -1.883 -0.890
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
ACT C   O   DOUB
ACT C   OXT SING
ACT C   CH3 SING
ACT CH3 H1  SING
ACT CH3 H2  SING
ACT CH3 H3  SING
#
";

    fn atom(element: Element, charge: i8) -> DictionaryAtom {
        DictionaryAtom {
            name: String::new(),
            element,
            charge,
            ideal: None,
            model: None,
        }
    }

    fn observed(text: &str) -> Vec<Value> {
        lines(
            text,
            &MODES.map(|mode| mode.0),
            false,
            &mut ValenceCache::new(),
        )
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect()
    }

    fn sum(value: &Value) -> i64 {
        value
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_i64().unwrap())
            .sum()
    }

    #[test]
    fn blocks_start_at_data_lines_outside_text_fields() {
        let text = "data_A\n_x.y\n;\ndata_not_a_block\n;\ndata_B\n_x.y 1\n";
        let found = blocks(text)
            .into_iter()
            .map(|(start, end)| &text[start..end])
            .collect::<Vec<_>>();
        assert_eq!(
            found,
            ["data_A\n_x.y\n;\ndata_not_a_block\n;\n", "data_B\n_x.y 1\n"]
        );
    }

    #[test]
    fn dictionary_symbols_are_capitals_and_isotopes_of_hydrogen() {
        assert_eq!(element("CL"), Some(Element::CL));
        assert_eq!(element("D"), Some(Element::H));
        assert_eq!(element("T"), Some(Element::H));
        assert_eq!(element("XX"), None);
    }

    #[test]
    fn a_component_reports_dictionary_facts_then_each_mode_with_coordinates() {
        let lines = observed(ACETATE);
        let facts = &lines[0];
        assert_eq!(facts["kind"], "component");
        assert_eq!(facts["elements"], json!(["C", "O", "O", "C"]));
        assert_eq!(facts["charges"], json!([0, 0, -1, 0]));
        assert_eq!(facts["hydrogens"], json!([0, 0, 0, 3]));
        assert_eq!(facts["bonds"], json!([[0, 1, 2], [0, 2, 1], [0, 3, 1]]));
        assert_eq!(
            (
                &facts["valid"],
                &facts["has_metal"],
                &facts["target_charge"]
            ),
            (&json!(true), &json!(false), &json!(-1))
        );
        assert_eq!(facts["quality"], Value::Null);
        // The model coordinates are missing, so only the ideal modes follow.
        let modes = lines[1..]
            .iter()
            .map(|line| line["mode"].as_str().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(modes, ["ideal+H", "ideal-H", "ideal-H+q"]);
        for mode in [1, 3] {
            let assigned = &lines[mode];
            assert_eq!(sum(&assigned["charges"]), -1, "{assigned}");
            assert_eq!(assigned["hydrogens"], json!([0, 0, 0, 3]), "{assigned}");
            assert_eq!(sum(&assigned["orders"]), 4, "{assigned}");
        }
        assert_eq!(lines[1]["completeness"], "Complete");
    }

    #[test]
    fn blocks_that_are_not_compared_say_why() {
        let obsolete = ACETATE.replace("pdbx_release_status REL", "pdbx_release_status OBS");
        assert_eq!(observed(&obsolete)[0]["reason"], "not released");
        let unknown = ACETATE.replace("ACT CH3 C 0", "ACT CH3 X 0");
        assert_eq!(observed(&unknown)[0]["reason"], "unknown element");
    }

    #[test]
    fn a_covalently_drawn_metal_bond_makes_its_donor_an_anion() {
        // Fe-O-CH3 with a neutral oxygen, and an oxygen bonded to iron alone.
        let mut atoms = vec![
            atom(Element::FE, 0),
            atom(Element::O, 0),
            atom(Element::C, 0),
            atom(Element::O, 0),
        ];
        atoms.extend((0..3).map(|_| atom(Element::H, 0)));
        let component = Component {
            id: "X".to_owned(),
            atoms,
            bonds: vec![
                (0, 1, 1),
                (1, 2, 1),
                (0, 3, 2),
                (2, 4, 1),
                (2, 5, 1),
                (2, 6, 1),
            ],
        };
        let truth = truth(&component, &mut ValenceCache::new());
        assert!(truth.has_metal && truth.valid);
        assert_eq!(truth.charges[..4], [0, -1, 0, -2]);
        assert_eq!(truth.hydrogens[..4], [0, 0, 3, 0]);
    }

    #[test]
    fn a_valence_outside_the_model_is_not_valid_but_five_bonds_at_nitrogen_are() {
        let carbon = |bonds: u8| {
            let mut atoms = vec![atom(Element::C, 0)];
            atoms.extend((0..bonds).map(|_| atom(Element::F, 0)));
            Component {
                id: "X".to_owned(),
                atoms,
                bonds: (1..=usize::from(bonds)).map(|end| (0, end, 1)).collect(),
            }
        };
        let mut cache = ValenceCache::new();
        assert!(truth(&carbon(4), &mut cache).valid);
        assert!(!truth(&carbon(5), &mut cache).valid);
        assert!(!truth(&carbon(3), &mut cache).valid);
        let nitro = Component {
            id: "X".to_owned(),
            atoms: vec![
                atom(Element::N, 0),
                atom(Element::O, 0),
                atom(Element::O, 0),
                atom(Element::F, 0),
            ],
            bonds: vec![(0, 1, 2), (0, 2, 2), (0, 3, 1)],
        };
        assert!(truth(&nitro, &mut cache).valid);
    }
}
