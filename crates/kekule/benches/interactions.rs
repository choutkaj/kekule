//! Informational cost of non-covalent interaction searches in a structure of
//! about 100,000 atoms: 66 copies of KRas G12C with its inhibitor (PDB
//! 9UOH) packed 45 Å apart, searched from one copy's inhibitor, from it and
//! its pocket, and from a whole copy, within the structure and against the
//! inhibitor as a separate structure. Two cases search without π stacking,
//! whose stacked rings the hydrophobic reduction still finds.

use std::error::Error;
use std::hint::black_box;
use std::sync::Arc;
use std::time::{Duration, Instant};

use kekule::interactions::{
    find_interactions_between, find_interactions_within, InteractionCriteria, InteractionFeatures,
    InteractionKind, InteractionSide, Interactions,
};
use kekule::math::Vector3;
use kekule::structure::{Positions, Structure};
use kekule::topology::AtomSelection;
use kekule::units::Length;

const COPIES: u32 = 66;
const SPACING: f64 = 45.0;
const PASSES: usize = 21;

fn main() -> Result<(), Box<dyn Error>> {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/mmcif/9UOH.cif");
    let kras = kekule::mmcif::parse_str(&std::fs::read_to_string(path)?, Default::default())?
        .interpret(Default::default())?
        .into_structure();
    let mut editor = kras.topology().edit();
    let mut points = kras.positions().values().to_vec();
    for copy in 1..COPIES {
        let offset = Vector3::new(
            f64::from(copy % 5) * SPACING,
            f64::from(copy / 5 % 5) * SPACING,
            f64::from(copy / 25) * SPACING,
        ) * Length::from_angstrom(1.0).as_nm();
        editor.append(kras.topology())?;
        points.extend(
            kras.positions()
                .values()
                .iter()
                .map(|&point| point + offset),
        );
    }
    let (topology, _) = editor.finish()?;
    let structure = Structure::new(topology, Positions::from_nm(points)?)?;
    let topology = structure.shared_topology();

    let started = Instant::now();
    let features = InteractionFeatures::new(Arc::clone(&topology), None)?;
    let perceived = started.elapsed();
    println!(
        "informational only; target={}-{}; atoms={}; median of {PASSES} passes",
        std::env::consts::OS,
        std::env::consts::ARCH,
        structure.atom_count(),
    );
    println!(
        "features perceived once in {:.1} ms",
        perceived.as_secs_f64() * 1e3
    );
    println!(
        "| case | first atoms | second atoms | interactions | hydrophobic contacts | µs per search |"
    );
    println!("|---|---:|---:|---:|---:|---:|");

    // The inhibitor of a copy in the middle of the block, by atom order.
    let middle = (2 + 5 * 2 + 25) as usize * kras.atom_count();
    let ligand = AtomSelection::from_predicate(Arc::clone(&topology), |topology, atom, _| {
        (middle..middle + kras.atom_count()).contains(&atom.index())
            && topology
                .residue_of(atom)
                .is_some_and(|residue| residue.name() == "A1L9E")
    });
    let all = AtomSelection::all(Arc::clone(&topology));
    let criteria = InteractionCriteria::default();
    let mut unstacked = criteria;
    unstacked.pi_stacking.enabled = false;
    let within_by = |first: &AtomSelection, criteria: &InteractionCriteria| {
        let mut found = None;
        let time = median(|| {
            found = Some(
                find_interactions_within(&features, &structure, first, &all, criteria)
                    .expect("valid search"),
            );
        });
        (time, found.expect("searched"))
    };
    let within = |first: &AtomSelection| within_by(first, &criteria);
    let row = |case: &str, first: usize, second: usize, (time, found): (Duration, Interactions)| {
        println!(
            "| {case} | {first} | {second} | {} | {} | {:.0} |",
            found.interactions().len(),
            found.of_kind(InteractionKind::HydrophobicContact).count(),
            time.as_secs_f64() * 1e6
        );
    };

    row(
        "inhibitor × every atom",
        ligand.len(),
        all.len(),
        within(&ligand),
    );
    row(
        "inhibitor × every atom, no π stacking",
        ligand.len(),
        all.len(),
        within_by(&ligand, &unstacked),
    );
    let pocket = ligand.expand_to_residues();
    let marked = AtomSelection::from_predicate(Arc::clone(&topology), |_, atom, _| {
        let point = structure.positions().values()[atom.index()];
        ligand
            .indices()
            .iter()
            .any(|other| (structure.positions().values()[other.index()] - point).norm() <= 0.8)
    })
    .expand_to_residues()
    .union(&pocket)?;
    row(
        "inhibitor and pocket × every atom",
        marked.len(),
        all.len(),
        within(&marked),
    );
    let copy = AtomSelection::from_predicate(Arc::clone(&topology), |_, atom, _| {
        (middle..middle + kras.atom_count()).contains(&atom.index())
    });
    row(
        "one copy × every atom",
        copy.len(),
        all.len(),
        within(&copy),
    );
    row(
        "one copy × every atom, no π stacking",
        copy.len(),
        all.len(),
        within_by(&copy, &unstacked),
    );

    // The inhibitor as its own structure against the block.
    let alone = structure.subset(&ligand)?;
    let alone_features = InteractionFeatures::new(alone.shared_topology(), None)?;
    let alone_atoms = AtomSelection::all(alone.shared_topology());
    // The block without that inhibitor, which the separate structure
    // replaces.
    let rest = all.difference(&ligand)?;
    let mut found = None;
    let time = median(|| {
        found = Some(
            find_interactions_between(
                &InteractionSide::new(&alone_features, &alone, &alone_atoms).expect("bound"),
                &InteractionSide::new(&features, &structure, &rest).expect("bound"),
                &criteria,
            )
            .expect("valid search"),
        );
    });
    row(
        "inhibitor structure × block structure",
        alone_atoms.len(),
        rest.len(),
        (time, found.expect("searched")),
    );
    Ok(())
}

fn median(mut run: impl FnMut()) -> Duration {
    let mut times = (0..PASSES)
        .map(|_| {
            let started = Instant::now();
            run();
            black_box(started.elapsed())
        })
        .collect::<Vec<_>>();
    times.sort_unstable();
    times[PASSES / 2]
}
