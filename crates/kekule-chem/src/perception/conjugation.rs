//! Bond conjugation, including aromatic bonds, without contributor enumeration.
// Bond conjugation, following RDKit 2026.03.3 ConjugHybrid.cpp.
// Copyright (C) 2001-2024 Greg Landrum and other RDKit contributors.
// BSD 3-Clause; see LICENSE-RDKit in the crate root.
use crate::diagnostics::ChemistryError;
use crate::perception::aromaticity::count_rdkit_like_atom_pi_electrons;
use crate::perception::Perceived;
use crate::perception::Perception;
use crate::perception::PerceptionStep;
use kekule_core::molecule::valence_model::{
    explicit_valence, rdkit_default_valence, rdkit_outer_electrons,
};
use kekule_core::molecule::BondOrder;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::BondIndex;
use kekule_core::topology::Topology;
use std::collections::BTreeSet;

/// Perceives which bonds are conjugated, as RDKit does, and stores it in
/// `perception`. Its CIP descriptors are kept.
///
/// Requires aromaticity and known implicit hydrogen counts. All aromatic bonds
/// are conjugated; additional flags follow RDKit's local electronic rules,
/// including its element restrictions and treatment of cumulenes and radicals.
/// Success replaces conjugation; failure leaves all state untouched.
///
/// # Errors
///
/// A [`ChemistryError`] of step [`Conjugation`](PerceptionStep::Conjugation):
/// [`ChemistryErrorKind::TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
/// when `perception` was computed for another topology layout,
/// [`ChemistryErrorKind::MissingPerception`](crate::diagnostics::ChemistryErrorKind::MissingPerception)
/// when aromaticity has not been perceived, and
/// [`ChemistryErrorKind::UnknownHydrogenCount`](crate::diagnostics::ChemistryErrorKind::UnknownHydrogenCount)
/// for the first atom whose implicit hydrogen count is unknown.
pub fn perceive_conjugation(
    topology: &Topology,
    perception: &mut Perception,
) -> Result<(), ChemistryError> {
    perception.check_fits(topology, PerceptionStep::Conjugation)?;
    let mol = Perceived::unchecked(topology, perception);
    let aromaticity = mol
        .perception()
        .aromaticity()
        .ok_or(PerceptionStep::Conjugation.missing(PerceptionStep::Aromaticity))?;
    let mut bonds: BTreeSet<_> = aromaticity.bonds().collect();
    let mut profiles = vec![(false, 0); mol.atom_count()];
    for (id, atom) in mol.atoms() {
        let h = mol
            .implicit_hydrogens(id)
            .ok_or(PerceptionStep::Conjugation.unknown_hydrogens(id))?;
        let degree = mol.incident_bonds(id).expect("live atom").count() + h;
        let total_valence = explicit_valence(&mol, id) + h;
        let outer = rdkit_outer_electrons(atom);
        let hypervalent = atom.formal_charge() == 0
            && rdkit_default_valence(atom).is_some_and(|v| total_valence > usize::from(v));
        let eligible = !hypervalent
            && (atom.element().atomic_number() <= 10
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
                    bond.order(),
                    BondOrder::Double | BondOrder::Triple | BondOrder::Quadruple
                ))
                || !profiles[bond
                    .other_atom(id)
                    .expect("the bond joins the atom")
                    .index()]
                .0
            {
                continue;
            }
            for (second, other) in mol.incident_bonds(id).expect("live atom") {
                let (eligible, degree) = profiles[other
                    .other_atom(id)
                    .expect("the bond joins the atom")
                    .index()];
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
    perception.default_profile = false;
    perception.conjugation = Some(ConjugationPerception { atoms, bonds });
    Ok(())
}

/// The conjugated bonds of a topology, by the rules of RDKit 2026.03.3.
/// Aromatic bonds are also conjugated.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConjugationPerception {
    pub(crate) atoms: BTreeSet<AtomIndex>,
    pub(crate) bonds: BTreeSet<BondIndex>,
}

impl ConjugationPerception {
    /// Whether one atom is an endpoint of a conjugated bond.
    pub fn atom_is_conjugated(&self, atom: AtomIndex) -> bool {
        self.atoms.contains(&atom)
    }
    /// Whether one bond is conjugated; aromatic bonds are.
    pub fn bond_is_conjugated(&self, bond: BondIndex) -> bool {
        self.bonds.contains(&bond)
    }
    /// Iterates the endpoints of conjugated bonds in stable ID order.
    pub fn atoms(&self) -> impl ExactSizeIterator<Item = AtomIndex> + DoubleEndedIterator + '_ {
        self.atoms.iter().copied()
    }
    /// Iterates conjugated bonds in stable ID order.
    pub fn bonds(&self) -> impl ExactSizeIterator<Item = BondIndex> + DoubleEndedIterator + '_ {
        self.bonds.iter().copied()
    }
}
