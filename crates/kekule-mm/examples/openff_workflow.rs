//! Single-point OpenFF energy and minimization of a 3D SDF ligand.
//!
//! ```text
//! cargo run -p kekule-mm --example openff_workflow -- ligand.sdf
//! ```
//!
//! The first record must contain explicit hydrogens with 3D coordinates. Charges
//! use the bundled Ash model; an optional second argument names an exported NAGL
//! bundle compatible with OpenFF Rosemary instead.

use std::{env, error::Error, fs};

use kekule::sdf;
use kekule_mm::openff::ForceField;
use kekule_mm::MmPotential;
use kekule_nagl::NaglModel;
use kekule_potentials::{minimize, MinimizeOptions, Potential};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = env::args().skip(1);
    let Some(path) = args.next() else {
        return Err("usage: openff_workflow <ligand.sdf> [nagl-model-directory]".into());
    };
    let nagl = match args.next() {
        Some(directory) => NaglModel::load(directory)?,
        None => NaglModel::ash()?,
    };

    let document = sdf::parse_str(&fs::read_to_string(path)?, Default::default())?;
    let record = document
        .records()
        .first()
        .ok_or("the SDF document has no records")?;
    let structure = record.interpret(Default::default())?.into_structure();

    // Parameterization binds the structure's exact topology snapshot.
    let parameters = ForceField::rosemary()?.parameterize(structure.shared_topology(), &nagl)?;
    let potential = MmPotential::new(parameters.to_mm_system()?);

    let energy = potential.energy(structure.as_structure_view())?;
    println!(
        "initial energy: {:.4} kJ/mol",
        energy.total().as_kj_per_mol()
    );
    for component in energy.components() {
        println!(
            "  {:<18} {:>12.4}",
            component.key(),
            component.energy().as_kj_per_mol()
        );
    }

    let result = minimize(
        &potential,
        structure.as_structure_view(),
        &MinimizeOptions::default(),
    )?;
    let final_energy = result.final_evaluation().energy().total().as_kj_per_mol();
    println!(
        "minimized energy: {final_energy:.4} kJ/mol after {} iterations ({:?})",
        result.iterations(),
        result.status()
    );
    let minimized = result.to_structure(structure.as_structure_view())?;
    println!("minimized structure has {} atoms", minimized.atom_count());
    Ok(())
}
