//! A perceived private copy of a definition's molecule, normalized as RDKit's
//! sanitization normalizes it, ready for atom typing.
//!
//! Follows `cleanUp` in RDKit Release_2026_03_3 `Code/GraphMol/MolOps.cpp`;
//! see THIRD_PARTY.md.
use kekule::molecule::{AtomId, BondId, BondOrder, Molecule, MoleculePublicationError};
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
        clean_up(source, &acceptors).map_err(|error| UffError::normalization(definition, error))?;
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
/// `calcExplicitValence` counts it: a dative bond counts one at its acceptor.
pub(crate) fn bond_valence(
    molecule: &Molecule,
    acceptors: &[Option<AtomId>],
    atom: AtomId,
) -> usize {
    let bonds: usize = molecule
        .incident_bonds(atom)
        .expect("atom IDs come from this molecule")
        .map(|(id, bond)| contribution(bond.order(), acceptors[id.index()], atom))
        .sum();
    let declared = molecule
        .atom(atom)
        .expect("atom IDs come from this molecule")
        .hydrogens()
        .fixed_count()
        .map_or(0, usize::from);
    bonds + declared
}

/// The valence a bond contributes at `atom`: its order, and for a dative
/// bond one at its acceptor and zero at its donor.
fn contribution(order: BondOrder, acceptor: Option<AtomId>, atom: AtomId) -> usize {
    match order {
        BondOrder::Dative => usize::from(acceptor == Some(atom)),
        order => usize::from(order.valence()),
    }
}

/// RDKit's `nitrogensCleanup` and `phosphorusCleanup`. Its `halogenCleanup`
/// has nothing to do: Kekule molecules hold halogen oxides charge-separated.
fn clean_up(
    source: &Molecule,
    acceptors: &[Option<AtomId>],
) -> Result<Molecule, MoleculePublicationError> {
    let mut charges: Vec<i8> = source
        .atoms()
        .map(|(_, atom)| atom.formal_charge())
        .collect();
    let mut orders: Vec<BondOrder> = source.bonds().map(|(_, bond)| bond.order()).collect();
    let element = |atom: AtomId| {
        source
            .atom(atom)
            .expect("atom IDs come from this molecule")
            .element()
            .atomic_number()
    };
    let bond = |a: AtomId, b: AtomId| -> BondId {
        source.bond_between(a, b).expect("neighbors share a bond")
    };
    // Valence as the edits so far leave it; only charges and orders change.
    let valence = |atom: AtomId, orders: &[BondOrder]| -> usize {
        let declared = source
            .atom(atom)
            .expect("atom IDs come from this molecule")
            .hydrogens()
            .fixed_count()
            .map_or(0, usize::from);
        source
            .incident_bonds(atom)
            .expect("atom IDs come from this molecule")
            .map(|(id, _)| contribution(orders[id.index()], acceptors[id.index()], atom))
            .sum::<usize>()
            + declared
    };

    // Neutral five-valent nitrogens: N=O becomes [N+]-[O-], then N#N becomes
    // [N+]=[N-], each at most once per nitrogen.
    let nitrogens: Vec<AtomId> = source
        .atom_ids()
        .filter(|&id| element(id) == 7 && charges[id.index()] == 0 && valence(id, &orders) == 5)
        .collect();
    for &n in &nitrogens {
        let found = source
            .neighbors(n)
            .expect("atom IDs come from this molecule")
            .find(|&next| {
                element(next) == 8
                    && charges[next.index()] == 0
                    && orders[bond(n, next).index()] == BondOrder::Double
            });
        if let Some(o) = found {
            orders[bond(n, o).index()] = BondOrder::Single;
            charges[n.index()] = 1;
            charges[o.index()] = -1;
        }
    }
    // RDKit also revisits a nitrogen whose N=O it just separated, so O=N#N
    // gains a net charge and a hydrogen; such a nitrogen is left alone here.
    for &n in &nitrogens {
        if charges[n.index()] != 0 {
            continue;
        }
        let found = source
            .neighbors(n)
            .expect("atom IDs come from this molecule")
            .find(|&next| {
                element(next) == 7
                    && charges[next.index()] == 0
                    && orders[bond(n, next).index()] == BondOrder::Triple
            });
        if let Some(other) = found {
            orders[bond(n, other).index()] = BondOrder::Double;
            charges[n.index()] = 1;
            charges[other.index()] = -1;
        }
    }

    // [P](=O)(=C/N)... with valence five and three neighbors becomes
    // [P+]([O-])=C/N.
    for atom in source.atom_ids().filter(|&atom| element(atom) == 15) {
        let neighbors: Vec<AtomId> = source
            .neighbors(atom)
            .expect("atom IDs come from this molecule")
            .collect();
        if charges[atom.index()] != 0 || valence(atom, &orders) != 5 || neighbors.len() != 3 {
            continue;
        }
        let mut oxygen = None;
        let mut double_to_carbon_or_nitrogen = false;
        for &next in &neighbors {
            let double = orders[bond(atom, next).index()] == BondOrder::Double;
            if element(next) == 8 && charges[next.index()] == 0 && double {
                oxygen = Some(next);
            } else if matches!(element(next), 6 | 7)
                && source
                    .neighbors(next)
                    .expect("atom IDs come from this molecule")
                    .len()
                    >= 2
                && double
            {
                double_to_carbon_or_nitrogen = true;
            }
        }
        if let (true, Some(o)) = (double_to_carbon_or_nitrogen, oxygen) {
            orders[bond(atom, o).index()] = BondOrder::Single;
            charges[o.index()] = -1;
            charges[atom.index()] = 1;
        }
    }

    let changed_atoms: Vec<AtomId> = source
        .atoms()
        .filter(|(id, atom)| atom.formal_charge() != charges[id.index()])
        .map(|(id, _)| id)
        .collect();
    let changed_bonds: Vec<BondId> = source
        .bonds()
        .filter(|(id, bond)| bond.order() != orders[id.index()])
        .map(|(id, _)| id)
        .collect();
    if changed_atoms.is_empty() && changed_bonds.is_empty() {
        return Ok(source.clone());
    }
    let mut editor = source.to_editor();
    for atom in changed_atoms {
        editor
            .atom_mut(atom)
            .expect("atom IDs come from this molecule")
            .set_formal_charge(charges[atom.index()]);
    }
    for id in changed_bonds {
        editor
            .bond_mut(id)
            .expect("bond IDs come from this molecule")
            .set_order(orders[id.index()]);
    }
    editor.finish()
}

#[cfg(test)]
mod tests;
