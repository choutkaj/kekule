//! The score that chooses the canonical tautomer.
//!
//! Terms and weights are those of RDKit 2026.03.3 `Tautomer.cpp`, Copyright
//! (C) 2018-2021 Susan H. Leung and other RDKit contributors; BSD 3-Clause,
//! see LICENSE-RDKit.
use std::sync::OnceLock;

use super::frame::{Frame, State};
use super::pattern::{BondView, Pattern};
use kekule_core::molecule::{BondOrder, Element};

/// The terms that need a pattern, with their weights.
const PATTERNS: [(&str, i32); 6] = [
    // Benzoquinone and its nitrogen and sulfur analogues.
    ("[#6]1([#6]=[#6][#6]([#6]=[#6]1)=,:[N,S,O])=,:[N,S,O]", 25),
    // Oxime.
    ("[#6]=[N][OH]", 4),
    // A carbon double-bonded to one heteroatom and bonded to another.
    ("[C](=[!#1;!#6])[!#1;!#6]", 2),
    // Guanidine with a terminal imine.
    ("[#7]C(=[NR0])[#7H0]", 1),
    // Guanidine with an endocyclic imine.
    ("[#7;R][#6;R]([N])=[#7;R]", 2),
    // aci-Nitro.
    ("[#6]=[N+]([O-])[OH]", -4),
];

fn patterns() -> &'static [(Pattern, i32)] {
    static COMPILED: OnceLock<Vec<(Pattern, i32)>> = OnceLock::new();
    COMPILED.get_or_init(|| {
        PATTERNS
            .into_iter()
            .map(|(smarts, weight)| (Pattern::compile(smarts), weight))
            .collect()
    })
}

/// The tautomer's score; the highest is canonical.
pub(super) fn score(frame: &Frame, state: &State) -> i32 {
    rings(frame, state)
        + bonds(frame, state)
        + atoms(frame, state)
        + patterns()
            .iter()
            .map(|(pattern, weight)| {
                count(pattern.count(frame, state, BondView::Perceived)) * weight
            })
            .sum::<i32>()
}

fn count(count: usize) -> i32 {
    i32::try_from(count).unwrap_or(i32::MAX / 1_000)
}

/// 100 for every aromatic ring, 250 when it is all carbon.
fn rings(frame: &Frame, state: &State) -> i32 {
    let carbon = |atom: usize| frame.site(atom).element == Element::C;
    frame
        .rings()
        .iter()
        .filter(|ring| ring.iter().all(|&bond| state.aromatic_bonds[bond]))
        .map(|ring| {
            let all_carbon = ring.iter().all(|&bond| {
                let (a, b) = frame.ends(bond);
                carbon(a) && carbon(b)
            });
            if all_carbon {
                250
            } else {
                100
            }
        })
        .sum()
}

/// Carbonyl, nitroso and phosphoryl bonds, other double bonds of carbon to
/// heteroatoms, and imines on aromatic rings.
fn bonds(frame: &Frame, state: &State) -> i32 {
    let mut score = 0;
    for bond in 0..frame.bond_count() {
        let aromatic = state.aromatic_bonds[bond];
        let double = state.orders[bond] == BondOrder::Double && !aromatic;
        if !double && !aromatic {
            continue;
        }
        let (a, b) = frame.ends(bond);
        for (from, to) in [(a, b), (b, a)] {
            let element = |atom: usize| frame.site(atom).element.atomic_number();
            if matches!(element(from), 6 | 7 | 15) && element(to) == 8 {
                score += 2;
            }
            if !double || element(from) != 6 {
                continue;
            }
            if state.aromatic_atoms[from] {
                if element(to) == 7 && !frame.bond_in_ring(bond) && !state.aromatic_atoms[to] {
                    score -= 1;
                }
            } else if !matches!(element(to), 1 | 6) {
                score += 1;
            }
        }
    }
    score
}

/// Methyl groups, and hydrogens on phosphorus, sulfur, selenium and
/// tellurium.
fn atoms(frame: &Frame, state: &State) -> i32 {
    (0..frame.atom_count())
        .map(|atom| {
            let site = frame.site(atom);
            let implicit = usize::from(state.hydrogens[atom]);
            let hydrogens = implicit + site.hydrogen_neighbors;
            match site.element.atomic_number() {
                6 => i32::from(hydrogens == 3 && frame.neighbors(atom).len() + implicit == 4),
                15 | 16 | 34 | 52 => -count(hydrogens),
                _ => 0,
            }
        })
        .sum()
}
