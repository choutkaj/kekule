//! Informational cost of one edit of a ligand in a large structure: deleting
//! one atom of a ligand, attaching one with or without a site in its
//! residue, or changing one's element or formal charge, then publishing the
//! edited draft and perceiving the result, while an earlier snapshot stays
//! alive.
//!
//! The structure is 66 merged copies of an externally supplied mmCIF entry,
//! appended as separate chains and molecules with their positions,
//! occupancies, and B factors; the merged structure is not perceived. PDB 9UOH (KRas G12C with GDP, Mg2+
//! and an inhibitor, 1,526 atoms) makes 100,716 atoms, the size of an
//! interactive editing session on a large system:
//!
//! ```sh
//! curl -sSfLO https://files.rcsb.org/download/9UOH.cif
//! cargo bench -p kekule --bench structure_edit_scale -- 9UOH.cif A1L9E
//! ```
//!
//! The arguments are the mmCIF path and the ligand's component ID; the
//! `KEKULE_EDIT_SCALE_CIF` and `KEKULE_EDIT_SCALE_LIGAND` environment variables
//! may supply them instead. Without a path the benchmark reports nothing.

use std::error::Error;
use std::hint::black_box;
use std::time::{Duration, Instant};

use kekule::build::placement::{self, AttachmentSite, Placement};
use kekule::math::{Point3, Vector3};
use kekule::mmcif;
use kekule::molecule::{Atom, BondOrder, Element};
use kekule::perception::Perception;
use kekule::structure::{Geometry, Positions, Structure};
use kekule::topology::{AtomIndex, TopologyEditor};
use kekule::units::Length;

const COPIES: usize = 66;
const ROUNDS: usize = 15;

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args()
        .skip(1)
        .filter(|argument| !argument.starts_with("--"));
    let Some(path) = args
        .next()
        .or_else(|| std::env::var("KEKULE_EDIT_SCALE_CIF").ok())
    else {
        println!("structure_edit_scale: no mmCIF path given; nothing measured");
        return Ok(());
    };
    let ligand = args
        .next()
        .or_else(|| std::env::var("KEKULE_EDIT_SCALE_LIGAND").ok())
        .unwrap_or_else(|| "A1L9E".to_owned());

    let text = std::fs::read_to_string(&path)?;
    let copy = mmcif::parse_str(&text, Default::default())?
        .interpret(Default::default())?
        .into_structure();
    let structure = merged_copies(&copy, COPIES)?;
    let topology = structure.topology();

    // An atom of the ligand in the middle copy, bonded to exactly one other
    // atom, so deleting it splits nothing.
    let per_copy = copy.atom_count();
    let middle = (COPIES / 2) * per_copy..(COPIES / 2 + 1) * per_copy;
    let target = topology
        .atom_ids()
        .filter(|atom| middle.contains(&atom.index()))
        .find(|&atom| {
            topology
                .residue_of(atom)
                .is_some_and(|residue| residue.name() == ligand)
                && topology
                    .neighbors(atom)
                    .is_some_and(|neighbors| neighbors.len() == 1)
        })
        .ok_or("no terminal ligand atom in the middle copy")?;
    let ligand_atoms = topology
        .molecule_of(target)
        .ok_or("the target atom has a molecule")?
        .atom_count();

    println!(
        "informational only; target={}-{}; atoms={}; unique molecules={}; molecules={}; \
         ligand {ligand} molecule atoms={ligand_atoms}; minimum and median of {ROUNDS} rounds",
        std::env::consts::OS,
        std::env::consts::ARCH,
        structure.atom_count(),
        topology.unique_molecules().len(),
        topology.molecule_count(),
    );
    println!("| edit | phase | min ms | median ms |");
    println!("|---|---|---:|---:|");

    let edits: [(&str, Edit); 5] = [
        ("delete one ligand atom", delete_atom),
        ("attach one ligand atom", add_atom),
        ("place one ligand atom in its residue", place_atom),
        ("set one ligand atom's element", set_element),
        ("set one ligand atom's charge", set_charge),
    ];
    for (name, edit) in edits {
        let mut phases = [const { Vec::new() }; 6];
        for _ in 0..ROUNDS {
            let earlier = structure.clone();
            let start = Instant::now();
            let (mut editor, mut positions) = placement::start(&structure);
            let built = start.elapsed();
            let start = Instant::now();
            edit(&mut editor, &mut positions, target)?;
            let edited = start.elapsed();
            let start = Instant::now();
            let (published, map) = placement::finish(&structure, editor, &positions)?;
            let finished = start.elapsed();
            let start = Instant::now();
            let perception = Perception::of(published.topology())?;
            let perceived = start.elapsed();
            // A host's remap of one per-atom column from old to new atom
            // indices.
            let start = Instant::now();
            let remap = earlier
                .topology()
                .atom_ids()
                .map(|atom| map.atom(atom))
                .collect::<Vec<Option<AtomIndex>>>();
            let remapped = start.elapsed();
            black_box((&published, &perception, &remap));
            let cycle = built + edited + finished + perceived;
            for (phase, time) in phases
                .iter_mut()
                .zip([built, edited, finished, perceived, remapped, cycle])
            {
                phase.push(time);
            }
        }
        for (phase, times) in [
            "build the draft (placement::start)",
            "edit",
            "publish (placement::finish)",
            "perceive",
            "remap through the edit map",
            "whole cycle (build, edit, publish, perceive)",
        ]
        .into_iter()
        .zip(&mut phases)
        {
            times.sort_unstable();
            println!(
                "| {name} | {phase} | {:.2} | {:.2} |",
                millis(times[0]),
                millis(times[times.len() / 2])
            );
        }
    }
    Ok(())
}

/// `copies` copies of `copy` merged into one structure, with their
/// positions, occupancies, and B factors.
fn merged_copies(copy: &Structure, copies: usize) -> Result<Structure, Box<dyn Error>> {
    let source = copy.topology();
    let mut editor = TopologyEditor::new();
    let appended = (0..copies)
        .map(|_| editor.append(source))
        .collect::<Result<Vec<_>, _>>()?;
    let (topology, published) = editor.finish()?;
    let count = topology.atom_count();
    let mut points = vec![None; count];
    let mut occupancies = copy.occupancies().map(|_| vec![None; count]);
    let mut b_factors = copy.b_factors().map(|_| vec![None; count]);
    for map in &appended {
        for atom in source.atom_ids() {
            let merged = map
                .atom(atom)
                .and_then(|draft| published.atom(draft))
                .ok_or("an atom was not appended")?
                .index();
            points[merged] = copy.position(atom);
            if let (Some(merged_values), Some(values)) = (&mut occupancies, copy.occupancies()) {
                merged_values[merged] = values[atom.index()];
            }
            if let (Some(merged_values), Some(values)) = (&mut b_factors, copy.b_factors()) {
                merged_values[merged] = values[atom.index()];
            }
        }
    }
    let points = points
        .into_iter()
        .collect::<Option<Vec<Point3>>>()
        .ok_or("an atom has no position")?;
    let mut geometry = Geometry::new(Positions::from_nm(points)?);
    geometry.set_occupancies(occupancies)?;
    geometry.set_b_factors(b_factors)?;
    Ok(Structure::from_parts(topology, geometry)?)
}

type Edit = fn(&mut TopologyEditor, &mut Vec<Point3>, AtomIndex) -> Result<(), Box<dyn Error>>;

fn delete_atom(
    editor: &mut TopologyEditor,
    _: &mut Vec<Point3>,
    atom: AtomIndex,
) -> Result<(), Box<dyn Error>> {
    editor.delete_atom(atom)?;
    Ok(())
}

/// Adds a carbon 1.5 Å from `atom`, bonded to it.
fn add_atom(
    editor: &mut TopologyEditor,
    positions: &mut Vec<Point3>,
    atom: AtomIndex,
) -> Result<(), Box<dyn Error>> {
    let near = positions
        .get(atom.index())
        .ok_or("no source position")?
        .scaled(Length::from_nm(1.0).as_angstrom());
    let added = editor.add_atom(Atom::new(Element::from_symbol("C").ok_or("no carbon")?))?;
    // Added atoms take the next draft slot.
    debug_assert_eq!(added.index(), positions.len());
    positions.push(
        (Point3::new(near.x + 1.5, near.y, near.z)).scaled(Length::from_angstrom(1.0).as_nm()),
    );
    editor.add_bond(atom, added, BondOrder::Single)?;
    Ok(())
}

/// Bonds a carbon to `atom` at its free position nearest a direction, as a
/// drag in a sketch does: the carbon joins the residue of `atom`.
fn place_atom(
    editor: &mut TopologyEditor,
    positions: &mut Vec<Point3>,
    atom: AtomIndex,
) -> Result<(), Box<dyn Error>> {
    Placement::new(editor, positions)?.attach_atom(
        atom,
        Atom::new(Element::from_symbol("C").ok_or("no carbon")?),
        BondOrder::Single,
        AttachmentSite::Toward(Vector3::new(1.0, 0.0, 0.0)),
    )?;
    Ok(())
}

/// Changes `atom`'s element: carbon to nitrogen, anything else to carbon.
fn set_element(
    editor: &mut TopologyEditor,
    _: &mut Vec<Point3>,
    atom: AtomIndex,
) -> Result<(), Box<dyn Error>> {
    let current = editor.atom(atom).ok_or("no atom")?.clone();
    let symbol = if current.element().symbol() == "C" {
        "N"
    } else {
        "C"
    };
    let element = Element::from_symbol(symbol).ok_or("no element")?;
    editor.replace_atom(atom, current.with_element(element))?;
    Ok(())
}

/// Raises `atom`'s formal charge by one.
fn set_charge(
    editor: &mut TopologyEditor,
    _: &mut Vec<Point3>,
    atom: AtomIndex,
) -> Result<(), Box<dyn Error>> {
    let current = editor.atom(atom).ok_or("no atom")?.clone();
    let charge = current.formal_charge() + 1;
    editor.replace_atom(atom, current.with_formal_charge(charge))?;
    Ok(())
}

fn millis(time: Duration) -> f64 {
    time.as_secs_f64() * 1e3
}
