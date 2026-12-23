//! A perceived private copy of a definition's molecule, normalized as RDKit's
//! sanitization normalizes it, ready for atom typing.
//!
//! The cleanup is `MoleculeEditor::normalize_pnictogens`, which follows
//! `cleanUp` in RDKit Release_2026_03_3 `Code/GraphMol/MolOps.cpp`.
use kekule::molecule::{AtomId, BondOrder, Molecule, MoleculePublicationError, RepeatedSeparation};
use kekule::topology::MoleculeDefinitionId;

use crate::error::{UffError, UnsupportedBond};

/// A perceived copy whose atom and bond IDs match the source molecule's, and
/// the acceptor of each dative bond.
#[derive(Debug)]
pub(crate) struct Prepared {
    pub(crate) molecule: Molecule,
    /// For each bond ID, the acceptor atom when the bond is dative.
    pub(crate) acceptors: Vec<Option<AtomId>>,
}

pub(crate) fn prepare(
    source: &Molecule,
    definition: MoleculeDefinitionId,
) -> Result<Prepared, UffError> {
    let acceptors = dative_acceptors(source, definition)?;
    let mut molecule =
        clean_up(source).map_err(|error| UffError::normalization(definition, error))?;
    molecule
        .perceive()
        .map_err(|error| UffError::perception(definition, error))?;
    let implicit: Vec<AtomId> = molecule
        .atom_ids()
        .filter(|&id| molecule.implicit_hydrogens(id) != Some(0))
        .collect();
    if !implicit.is_empty() {
        return Err(UffError::ImplicitHydrogens {
            definition,
            atoms: implicit.into_boxed_slice(),
        });
    }
    Ok(Prepared {
        molecule,
        acceptors,
    })
}

/// Rejects zero-order bonds, dative bonds that do not join exactly one metal
/// and bond orders this crate does not know, and names the metal acceptor of
/// each dative bond.
fn dative_acceptors(
    molecule: &Molecule,
    definition: MoleculeDefinitionId,
) -> Result<Vec<Option<AtomId>>, UffError> {
    let mut acceptors = vec![None; molecule.bond_ids().len()];
    for (id, bond) in molecule.bonds() {
        let (a, b) = bond.endpoints();
        match bond.order() {
            BondOrder::Zero => {
                return Err(UffError::UnsupportedBond {
                    definition,
                    atoms: [a, b],
                    reason: UnsupportedBond::ZeroOrder,
                })
            }
            BondOrder::Dative => {
                let metal = |atom| {
                    molecule
                        .atom(atom)
                        .expect("bond endpoints are atoms of the molecule")
                        .element()
                        .is_metal()
                };
                acceptors[id.index()] = match (metal(a), metal(b)) {
                    (true, false) => Some(a),
                    (false, true) => Some(b),
                    _ => {
                        return Err(UffError::UnsupportedBond {
                            definition,
                            atoms: [a, b],
                            reason: UnsupportedBond::DativeWithoutMetal,
                        })
                    }
                };
            }
            BondOrder::Single | BondOrder::Double | BondOrder::Triple | BondOrder::Quadruple => {}
            _ => {
                return Err(UffError::UnsupportedBond {
                    definition,
                    atoms: [a, b],
                    reason: UnsupportedBond::UnknownOrder,
                })
            }
        }
    }
    Ok(acceptors)
}

/// The valence an atom's bonds and declared hydrogens give it, as RDKit's
/// `calcExplicitValence` counts it: a bond counts its order, and a dative
/// bond one at its acceptor and zero at its donor.
pub(crate) fn bond_valence(
    molecule: &Molecule,
    acceptors: &[Option<AtomId>],
    atom: AtomId,
) -> usize {
    let bonds: usize = molecule
        .incident_bonds(atom)
        .expect("atom IDs come from this molecule")
        .map(|(id, bond)| match bond.order() {
            BondOrder::Dative => usize::from(acceptors[id.index()] == Some(atom)),
            order => usize::from(order.valence()),
        })
        .sum();
    let declared = molecule
        .atom(atom)
        .expect("atom IDs come from this molecule")
        .hydrogens()
        .fixed_count()
        .map_or(0, usize::from);
    bonds + declared
}

/// RDKit's `nitrogensCleanup` and `phosphorusCleanup`. Its `halogenCleanup`
/// has nothing to do: Kekule molecules hold halogen oxides charge-separated.
fn clean_up(source: &Molecule) -> Result<Molecule, MoleculePublicationError> {
    let mut editor = source.to_editor();
    // RDKit separates the nitrogen of O=N#N twice, which adds a hydrogen
    // that no atom of the topology stands for; here it stays nitrous oxide.
    let rewritten = editor.normalize_pnictogens(RepeatedSeparation::Skip);
    if rewritten.is_empty() {
        return Ok(source.clone());
    }
    editor.finish()
}

#[cfg(test)]
mod tests;
