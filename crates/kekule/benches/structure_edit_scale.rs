//! Informational cost of one edit of a ligand in a large structure: deleting
//! one atom of a ligand, attaching one with or without a site in its
//! residue, or changing one's element or formal charge, then publishing the
//! edited draft and perceiving the result, while an earlier snapshot stays
//! alive.
//!
//! The structure is 66 merged copies of an externally supplied mmCIF entry,
//! each perceived and appended as separate chains and molecules; the merged
//! structure is not perceived again. PDB 9UOH (KRas G12C with GDP, Mg2+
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

use kekule::math::{Point3, Vector3};
use kekule::mmcif;
use kekule::molecule::{Atom, BondOrder, Element};
use kekule::structure::placement::AttachmentSite;
use kekule::structure::StructureEditor;
use kekule::topology::{InstanceAtomId, TopologyAtomIndex};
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
    let mut copy = mmcif::parse_str(&text, Default::default())?
        .interpret(Default::default())?
        .into_structure();
    // As a host merges structures: perceived copies appended, the result not
    // perceived again.
    copy.perceive()?;
    let mut editor = StructureEditor::new();
    for _ in 0..COPIES {
        editor.append_structure(&copy)?;
    }
    let structure = editor.finish()?;
    let topology = structure.topology();

    // An atom of the ligand in the middle copy, bonded to exactly one other
    // atom, so deleting it splits nothing.
    let per_copy = copy.atom_count();
    let middle = (COPIES / 2) * per_copy..(COPIES / 2 + 1) * per_copy;
    let terminal = topology
        .atoms()
        .filter(|atom| middle.contains(&atom.index().index()))
        .find(|atom| {
            atom.residue().is_some_and(|r| r.name() == ligand) && atom.neighbors().count() == 1
        })
        .ok_or("no terminal ligand atom in the middle copy")?;
    let target = terminal.id();
    let target_index = terminal.index();
    let ligand_atoms = terminal.instance().molecule().atom_count();

    println!(
        "informational only; target={}-{}; atoms={}; definitions={}; instances={}; \
         ligand {ligand} molecule atoms={ligand_atoms}; minimum and median of {ROUNDS} rounds",
        std::env::consts::OS,
        std::env::consts::ARCH,
        structure.atom_count(),
        topology.definition_count(),
        topology.instance_count(),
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
            let mut editor = structure.to_editor();
            let built = start.elapsed();
            let start = Instant::now();
            edit(&mut editor, target)?;
            let edited = start.elapsed();
            // A host's remap of one per-atom column from old to new dense
            // indices goes through the draft handles of every source atom.
            let start = Instant::now();
            let handles = earlier
                .topology()
                .atom_ids()
                .iter()
                .map(|&atom| editor.topology().atom_handle(atom))
                .collect::<Vec<_>>();
            let mut remapped = start.elapsed();
            let start = Instant::now();
            let (mut published, correspondence) = editor.finish_with_correspondence()?;
            let finished = start.elapsed();
            let start = Instant::now();
            published.perceive()?;
            let perceived = start.elapsed();
            let start = Instant::now();
            let map = handles
                .iter()
                .map(|handle| {
                    handle
                        .and_then(|handle| correspondence.atom(handle))
                        .map(|(_, index)| index)
                })
                .collect::<Vec<Option<TopologyAtomIndex>>>();
            remapped += start.elapsed();
            black_box((&published, &map, target_index));
            let cycle = built + edited + finished + perceived;
            for (phase, time) in phases
                .iter_mut()
                .zip([built, edited, finished, perceived, remapped, cycle])
            {
                phase.push(time);
            }
        }
        for (phase, times) in [
            "build the editor",
            "edit",
            "publish (finish_with_correspondence)",
            "perceive",
            "remap through handles",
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

type Edit = fn(&mut StructureEditor, InstanceAtomId) -> Result<(), Box<dyn Error>>;

fn delete_atom(editor: &mut StructureEditor, atom: InstanceAtomId) -> Result<(), Box<dyn Error>> {
    let handle = editor
        .topology()
        .atom_handle(atom)
        .ok_or("no source atom")?;
    editor.delete_atom(handle)?;
    Ok(())
}

/// Adds a carbon 1.5 Å from `atom`, bonded to it.
fn add_atom(editor: &mut StructureEditor, atom: InstanceAtomId) -> Result<(), Box<dyn Error>> {
    let handle = editor
        .topology()
        .atom_handle(atom)
        .ok_or("no source atom")?;
    let near = editor
        .position(handle)
        .ok_or("no source position")?
        .scaled(Length::from_nm(1.0).as_angstrom());
    let added = editor.add_atom(
        Atom::new(Element::from_symbol("C").ok_or("no carbon")?),
        (Point3::new(near.x + 1.5, near.y, near.z)).scaled(Length::from_angstrom(1.0).as_nm()),
    )?;
    editor.add_bond(handle, added, BondOrder::Single)?;
    Ok(())
}

/// Bonds a carbon to `atom` at its free position nearest a direction, as a
/// drag in a sketch does: the carbon joins the residue of `atom`.
fn place_atom(editor: &mut StructureEditor, atom: InstanceAtomId) -> Result<(), Box<dyn Error>> {
    let handle = editor
        .topology()
        .atom_handle(atom)
        .ok_or("no source atom")?;
    editor.attach_atom(
        handle,
        Atom::new(Element::from_symbol("C").ok_or("no carbon")?),
        BondOrder::Single,
        AttachmentSite::Toward(Vector3::new(1.0, 0.0, 0.0)),
    )?;
    Ok(())
}

/// Changes `atom`'s element: carbon to nitrogen, anything else to carbon.
fn set_element(editor: &mut StructureEditor, atom: InstanceAtomId) -> Result<(), Box<dyn Error>> {
    let handle = editor
        .topology()
        .atom_handle(atom)
        .ok_or("no source atom")?;
    let current = editor.topology().atom(handle).ok_or("no atom")?.clone();
    let symbol = if current.element().symbol() == "C" {
        "N"
    } else {
        "C"
    };
    let element = Element::from_symbol(symbol).ok_or("no element")?;
    editor.replace_atom(handle, current.with_element(element))?;
    Ok(())
}

/// Raises `atom`'s formal charge by one.
fn set_charge(editor: &mut StructureEditor, atom: InstanceAtomId) -> Result<(), Box<dyn Error>> {
    let handle = editor
        .topology()
        .atom_handle(atom)
        .ok_or("no source atom")?;
    let current = editor.topology().atom(handle).ok_or("no atom")?.clone();
    let charge = current.formal_charge() + 1;
    editor.replace_atom(handle, current.with_formal_charge(charge))?;
    Ok(())
}

fn millis(time: Duration) -> f64 {
    time.as_secs_f64() * 1e3
}
