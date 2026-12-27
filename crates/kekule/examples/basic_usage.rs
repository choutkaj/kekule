//! Parse a chiral SMILES, perceive it and assign CIP descriptors.

use std::error::Error;

use kekule::{smiles, stereo};

fn main() -> Result<(), Box<dyn Error>> {
    // Interpret a chiral amino acid canonically, then perceive chemistry.
    let mut molecules = smiles::to_molecules("C[C@@H](C(=O)O)N")?;
    let mut molecule = molecules.pop().expect("SMILES contains one component");
    molecule.perceive()?;

    // Assign absolute CIP descriptors to the perceived stereo elements.
    let stereochemistry = stereo::cip::assign_cip_descriptors(&mut molecule, Default::default())?;

    // Inspect basic graph properties and the asserted molecular charge.
    println!("atoms: {}", molecule.atom_count());
    println!("bonds: {}", molecule.bond_count());
    println!("formal charge: {}", molecule.formal_charge());
    for assignment in stereochemistry.assigned() {
        println!(
            "stereo {:?}: {:?}",
            assignment.element(),
            assignment.descriptor()
        );
    }

    // Write canonical connectivity and a stereo-preserving SMILES form.
    println!(
        "canonical SMILES: {}",
        smiles::write(&molecule, smiles::SmilesWriteOptions::canonical()).map(|(text, _)| text)?
    );
    println!(
        "isomeric SMILES: {}",
        smiles::write(&molecule, smiles::SmilesWriteOptions::isomeric()).map(|(text, _)| text)?
    );
    Ok(())
}
