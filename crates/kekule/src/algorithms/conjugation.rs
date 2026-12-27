//! Bond conjugation, following RDKit 2026.03.3 ConjugHybrid.cpp.
// Copyright (C) 2001-2024 Greg Landrum and other RDKit contributors.
// BSD 3-Clause; see LICENSE-RDKit in the crate root.
use super::aromaticity::count_rdkit_like_atom_pi_electrons;
use crate::molecule::valence_model::{
    explicit_valence, rdkit_default_valence, rdkit_outer_electrons,
};
use crate::molecule::UnknownHydrogenCount;
use crate::molecule::*;
use std::collections::BTreeSet;
use std::fmt;

/// Missing prerequisites for standalone conjugation perception.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum ConjugationError {
    /// The molecule has no installed aromaticity perception.
    MissingAromaticity,
    /// An atom's implicit hydrogen count is not yet perceived.
    UnknownHydrogenCount(UnknownHydrogenCount),
}
impl fmt::Display for ConjugationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingAromaticity => {
                f.write_str("Aromaticity is not perceived. Perceive it before conjugation.")
            }
            Self::UnknownHydrogenCount(error) => error.fmt(f),
        }
    }
}
impl std::error::Error for ConjugationError {}

/// Installs RDKit-like conjugation without altering represented chemistry or CIP.
///
/// Requires aromaticity and known implicit hydrogen counts. All aromatic bonds
/// are conjugated; additional flags follow RDKit's local electronic rules,
/// including its element restrictions and treatment of cumulenes and radicals.
/// Success replaces conjugation; failure leaves all state untouched.
///
/// # Errors
///
/// [`ConjugationError::MissingAromaticity`] when aromaticity is not installed,
/// and [`ConjugationError::UnknownHydrogenCount`] for the first atom whose
/// implicit hydrogen count is unknown.
pub fn perceive_conjugation(
    mol: &mut Molecule,
    model: ConjugationModel,
) -> Result<(), ConjugationError> {
    let aromaticity = mol
        .perception()
        .aromaticity()
        .ok_or(ConjugationError::MissingAromaticity)?;
    let mut bonds: BTreeSet<_> = aromaticity.bonds().collect();
    let mut profiles = vec![(false, 0); mol.graph.atom_slot_count()];
    for (id, atom) in mol.atoms() {
        let h = mol
            .implicit_hydrogens(id)
            .ok_or(ConjugationError::UnknownHydrogenCount(
                UnknownHydrogenCount::new(id),
            ))?;
        let degree = mol.incident_bonds(id).expect("live atom").count() + h;
        let total_valence = explicit_valence(mol.graph(), id) + h;
        let outer = rdkit_outer_electrons(atom);
        let hypervalent = atom.formal_charge == 0
            && rdkit_default_valence(atom).is_some_and(|v| total_valence > usize::from(v));
        let eligible = !hypervalent
            && (atom.element.atomic_number() <= 10
                || !matches!(outer, 5 | 6)
                || outer == 6 && degree < 2)
            && count_rdkit_like_atom_pi_electrons(mol, id, atom).is_some_and(|n| n > 0);
        profiles[id.index()] = (eligible, degree);
    }
    for (id, _) in mol.atoms() {
        let (candidate, degree) = profiles[id.index()];
        if !candidate || !(2..=3).contains(&degree) {
            continue;
        }
        for (first, bond) in mol.incident_bonds(id).expect("live atom") {
            if !(mol
                .perception()
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(first))
                == Some(true)
                || matches!(
                    bond.order,
                    BondOrder::Double | BondOrder::Triple | BondOrder::Quadruple
                ))
                || !profiles[bond.other_atom(id).index()].0
            {
                continue;
            }
            for (second, other) in mol.incident_bonds(id).expect("live atom") {
                let (eligible, degree) = profiles[other.other_atom(id).index()];
                if first != second && eligible && degree <= 3 {
                    bonds.extend([first, second]);
                }
            }
        }
    }
    let atoms = bonds
        .iter()
        .flat_map(|&id| {
            let b = mol.bond(id).expect("live bond");
            [b.a(), b.b()]
        })
        .collect();
    mol.perception.conjugation = Some(ConjugationPerception {
        model,
        revision: model.revision(),
        atoms,
        bonds,
    });
    Ok(())
}
