//! Clean-up of an edited ligand: minimize a group with the rest of its
//! molecule fixed.
//!
//! ```text
//! cargo run --release -p kekule-mm --example clean_up -- ligand.sdf [environment.cif] [--whole]
//! ```
//!
//! The first SDF record must contain explicit hydrogens with 3D coordinates.
//! The ligand is appended to the optional mmCIF environment to form a larger
//! structure. The example then mimics an edit: it displaces the ligand's last
//! three heavy atoms (all of them in smaller ligands) and their hydrogens, the
//! "new group", by up to 0.3 Å. Clean-up takes the molecule of the target
//! atoms out of the structure, parameterizes it with OpenFF Rosemary and the
//! bundled Ash charges, minimizes the targets with the rest of the molecule
//! fixed, and writes the coordinates back. `--whole` cleans up the whole ligand
//! instead of the group.

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Arc;
use std::{collections::BTreeSet, env, error::Error, fs, ops::ControlFlow, time::Instant};

use kekule::diagnostics::Cancellation;
use kekule::math::{Point3, Vector3};
use kekule::structure::{Positions, Structure};
use kekule::topology::{AtomIndex, AtomSelection};
use kekule::{mmcif, sdf};
use kekule_mm::openff::ForceField;
use kekule_mm::MmPotential;
use kekule_nagl::NaglModel;
use kekule_potentials::{
    minimize, MinimizationObserver, MinimizationScope, MinimizeOptions, Potential,
};

fn main() -> Result<(), Box<dyn Error>> {
    let mut paths = Vec::new();
    let mut whole = false;
    for arg in env::args().skip(1) {
        match arg.as_str() {
            "--whole" => whole = true,
            _ => paths.push(arg),
        }
    }
    let usage = "usage: clean_up <ligand.sdf> [environment.cif] [--whole]";
    let ligand_path = paths.first().ok_or(usage)?;

    let document = sdf::parse_str(&fs::read_to_string(ligand_path)?, Default::default())?;
    let record = document.records().first().ok_or("no SDF records")?;
    let ligand = record.interpret(Default::default())?.into_structure();
    let (mut system, ligand_ids) = match paths.get(1) {
        Some(path) => {
            let environment = mmcif::parse_str(&fs::read_to_string(path)?, Default::default())?
                .interpret(Default::default())?
                .into_structure();
            appended(&environment, &ligand)?
        }
        None => (ligand.clone(), ligand.topology().atom_ids().collect()),
    };
    let ligand_atoms = AtomSelection::from_atoms(system.shared_topology(), ligand_ids)?;

    // Mimic a builder edit of the last three heavy atoms and their hydrogens.
    let heavy: Vec<_> = ligand_atoms
        .indices()
        .iter()
        .copied()
        .filter(|&id| {
            system
                .topology()
                .atom(id)
                .unwrap()
                .element()
                .atomic_number()
                != 1
        })
        .collect();
    // Ligands with fewer than three heavy atoms edit all of them.
    let group: BTreeSet<_> = heavy[heavy.len().saturating_sub(3)..]
        .iter()
        .flat_map(|&id| {
            let topology = system.topology();
            std::iter::once(id).chain(
                topology
                    .neighbors(id)
                    .unwrap()
                    .filter(|&n| topology.atom(n).unwrap().element().atomic_number() == 1),
            )
        })
        .collect();
    let targets = if whole {
        ligand_atoms.clone()
    } else if group.is_empty() {
        return Err("the ligand has no heavy atoms to edit; pass --whole".into());
    } else {
        AtomSelection::from_atoms(system.shared_topology(), group.iter().copied())?
    };
    for (n, id) in group.iter().enumerate() {
        let p = system.position(*id).unwrap();
        let k = n as f64 + 1.0;
        let shift = Vector3::new((1.3 * k).sin(), (2.1 * k).cos(), (0.7 * k).sin()) * 0.017;
        system.set_position(*id, p + shift)?;
    }
    let edited = system.clone();
    println!(
        "system: {} atoms in {} molecules; ligand {} atoms; {} target atoms",
        system.atom_count(),
        system.topology().molecule_count(),
        ligand_atoms.len(),
        targets.len()
    );

    // Clean-up: the molecules of the targets, the targets moving.
    let clock = Instant::now();
    let molecules = targets.expand_to_molecules();
    let molecule: Structure = system.subset(&molecules)?;
    // Subsets keep dense order, so subset atom `k` is the `k`-th selected atom.
    let moving = molecules
        .indices()
        .iter()
        .enumerate()
        .filter(|(_, &index)| targets.contains(index))
        .map(|(k, _)| AtomIndex::new(k as u32));
    let scope = MinimizationScope::moving(AtomSelection::from_atoms(
        molecule.shared_topology(),
        moving,
    )?);
    let subset_time = clock.elapsed();

    // Loading is a one-off cost; keep the force field and charge model.
    let clock = Instant::now();
    let force_field = ForceField::rosemary()?;
    let nagl = NaglModel::ash()?;
    let load_time = clock.elapsed();

    let clock = Instant::now();
    let parameters = force_field.parameterize(molecule.shared_topology(), &nagl)?;
    let potential = MmPotential::new(parameters.to_mm_system()?);
    let parameter_time = clock.elapsed();
    let charge: f64 = parameters.charges().iter().sum();
    println!("net partial charge: {charge:+.6} e");

    check_gradient(&potential, &molecule)?;

    let clock = Instant::now();
    let steps = Arc::new(AtomicUsize::new(0));
    let observed = Arc::clone(&steps);
    // A GUI sets the flag when the user cancels.
    let cancel = Arc::new(AtomicBool::new(false));
    let result = minimize(
        &potential,
        molecule.as_structure_view(),
        // Whole drug-like ligands from ideal geometries can take over 1000 steps.
        &MinimizeOptions {
            max_iterations: 5_000,
            scope: Some(scope),
            cancellation: Some(Cancellation::from_flag(Arc::clone(&cancel))),
            observer: Some(MinimizationObserver::new(move |_| {
                observed.fetch_add(1, Ordering::Relaxed);
                // A GUI returns `Break` here to keep the geometry so far.
                ControlFlow::Continue(())
            })),
            ..MinimizeOptions::default()
        },
    )?;
    let minimize_time = clock.elapsed();

    // Write the moving atoms back in one edit.
    let minimized = result.positions.values();
    for (k, &index) in molecules.indices().iter().enumerate() {
        if targets.contains(index) {
            system.set_position(index, minimized[k])?;
        }
    }
    let unchanged = system
        .topology()
        .atom_ids()
        .filter(|&atom| !targets.contains(atom))
        .all(|atom| bits(system.position(atom).unwrap()) == bits(edited.position(atom).unwrap()));

    println!(
        "potential energy: {:.3} -> {:.3} kJ/mol ({:?}, {} steps, {} evaluations, max moving gradient {:.3} kJ/(mol nm))",
        result.initial_energy.total().as_kj_per_mol(),
        result.final_evaluation.energy().total().as_kj_per_mol(),
        result.status,
        result.iterations,
        result.evaluations,
        result.max_gradient,
    );
    assert_eq!(steps.load(Ordering::Relaxed), result.iterations);
    println!("atoms outside the targets unchanged to the bit: {unchanged}");
    println!(
        "time: load {:.1} ms, subset {:.1} ms, parameterize {:.1} ms, minimize {:.1} ms",
        load_time.as_secs_f64() * 1e3,
        subset_time.as_secs_f64() * 1e3,
        parameter_time.as_secs_f64() * 1e3,
        minimize_time.as_secs_f64() * 1e3
    );
    Ok(())
}

/// The environment with the ligand appended, and the ligand's atoms in it.
fn appended(
    environment: &Structure,
    ligand: &Structure,
) -> Result<(Structure, Vec<AtomIndex>), Box<dyn Error>> {
    let mut editor = environment.topology().edit();
    let draft = editor.append(ligand.topology())?;
    let (topology, published) = editor.finish()?;
    let mut points = vec![None; topology.atom_count()];
    for atom in environment.topology().atom_ids() {
        let merged = published.atom(atom).ok_or("an atom was not kept")?;
        points[merged.index()] = environment.position(atom);
    }
    let mut atoms = Vec::with_capacity(ligand.atom_count());
    for atom in ligand.topology().atom_ids() {
        let merged = draft
            .atom(atom)
            .and_then(|draft| published.atom(draft))
            .ok_or("a ligand atom was not appended")?;
        points[merged.index()] = ligand.position(atom);
        atoms.push(merged);
    }
    let points = points
        .into_iter()
        .collect::<Option<Vec<Point3>>>()
        .ok_or("an atom has no position")?;
    Ok((
        Structure::new(topology, Positions::from_nm(points)?)?,
        atoms,
    ))
}

fn bits(p: Point3) -> [u64; 3] {
    [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
}

/// Compares the analytic gradient with central differences.
fn check_gradient(potential: &MmPotential, structure: &Structure) -> Result<(), Box<dyn Error>> {
    let analytic = potential.evaluate(structure.as_structure_view())?;
    let h = 1e-6;
    let mut worst: f64 = 0.0;
    let mut largest: f64 = 0.0;
    let mut trial = structure.clone();
    for (index, id) in structure.topology().atom_ids().enumerate() {
        let p = structure.position(id).unwrap();
        let g = analytic.gradient()[index];
        for (axis, step) in [
            Vector3::new(h, 0.0, 0.0),
            Vector3::new(0.0, h, 0.0),
            Vector3::new(0.0, 0.0, h),
        ]
        .into_iter()
        .enumerate()
        {
            trial.set_position(id, p + step)?;
            let plus = potential
                .energy(trial.as_structure_view())?
                .total()
                .as_kj_per_mol();
            trial.set_position(id, p - step)?;
            let minus = potential
                .energy(trial.as_structure_view())?
                .total()
                .as_kj_per_mol();
            let numeric = (plus - minus) / (2.0 * h);
            let exact = [g.x, g.y, g.z][axis];
            worst = worst.max((numeric - exact).abs());
            largest = largest.max(exact.abs());
        }
        trial.set_position(id, p)?;
    }
    println!(
        "gradient check: max |analytic - central difference| {worst:.2e} kJ/(mol nm), max |gradient| {largest:.1}"
    );
    Ok(())
}
