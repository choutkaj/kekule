//! Parse a chiral SMILES, perceive it and assign CIP descriptors.

use std::error::Error;

use kekule::perception::{Perceived, Perception};
use kekule::{smiles, stereo};

fn main() -> Result<(), Box<dyn Error>> {
    // Interpret a chiral amino acid canonically, then perceive chemistry.
    let molecule = smiles::read("C[C@@H](C(=O)O)N", &Default::default())?.topology;
    let mut perception = Perception::of(&molecule)?;

    // Assign absolute CIP descriptors to the perceived stereo elements.
    let stereochemistry =
        stereo::cip::assign_cip_descriptors(&molecule, &mut perception, Default::default())?;
    let perceived = Perceived::new(&molecule, &perception)?;

    // Inspect basic graph properties and the asserted molecular charge.
    println!("atoms: {}", molecule.atom_count());
    println!("bonds: {}", molecule.bond_count());
    println!("formal charge: {}", molecule.formal_charge());
    for assignment in &stereochemistry.assigned {
        println!(
            "stereo {:?}: {:?}",
            assignment.element, assignment.descriptor
        );
    }

    // Write canonical connectivity and a stereo-preserving SMILES form.
    println!(
        "canonical SMILES: {}",
        smiles::write(perceived, smiles::SmilesWriteOptions::canonical()).map(|(text, _)| text)?
    );
    println!(
        "isomeric SMILES: {}",
        smiles::write(perceived, smiles::SmilesWriteOptions::isomeric()).map(|(text, _)| text)?
    );
    Ok(())
}
