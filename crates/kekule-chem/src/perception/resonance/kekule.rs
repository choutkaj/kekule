// Canonical aromatic seed preparation for resonance search. The source graph
// and installed aromaticity are never changed by this private operation.
// Partition refinement follows RDKit new_canon (Copyright 2014 Greg Landrum,
// from Roger Sayle's pseudocode); BSD 3-Clause, see LICENSE-RDKit.
// Aromatic seed preparation follows RDKit Kekulize.cpp, Copyright (C)
// 2001-2021 Greg Landrum and other RDKit contributors, under the same license.
use super::*;
use crate::perception::aromaticity::kekulization::{
    breadth_first_sequence, first_matching, MatchOrder, SearchStep,
};
use crate::perception::Perceived;
use kekule_core::stereo::{
    AxisOrientation, DoubleBondOrientation, StereoCarrier, StereoElementKind,
    TetrahedralOrientation,
};

/// The canonical atom ranks [`orders`] kekulizes by, indexed by atom, for
/// callers that choose the atoms of double bonds themselves.
pub(crate) fn canonical_kekule_ranks(
    mol: Perceived<'_>,
    max_work: usize,
) -> Result<Vec<usize>, LimitExceeded> {
    ranks(mol, &mut super::search::Work::new(max_work)).map_err(|error| match error.kind() {
        ChemistryErrorKind::Limit(limit) => *limit,
        _ => unreachable!("ranking fails only at its work limit"),
    })
}

fn ranks(
    mol: Perceived<'_>,
    work: &mut super::search::Work<'_>,
) -> Result<Vec<usize>, ChemistryError> {
    let atoms: Vec<_> = mol.atom_indices().collect();
    let n = mol.atom_count();
    let mut rank = vec![0; n];
    let mut order = atoms.clone();
    let mut active = vec![atoms[0]];
    let mut queued = BTreeSet::from([atoms[0]]);
    loop {
        while let Some(partition) = active.pop() {
            work.charge(
                mol.atom_count()
                    .saturating_mul(1 + mol.stereo_elements().count())
                    + mol.bond_count(),
            )?;
            queued.remove(&partition);
            let offset = rank[partition.index()];
            let end = (offset..order.len())
                .take_while(|&j| rank[order[j].index()] == offset)
                .last()
                .expect("nonempty partition")
                + 1;
            let keys: BTreeMap<_, _> = atoms
                .iter()
                .map(|&id| {
                    let a = mol.atom(id).expect("live atom");
                    let mut neighbors: Vec<_> = mol
                        .incident_bonds(id)
                        .expect("live atom")
                        .map(|(bid, b)| {
                            (
                                if mol
                                    .perception()
                                    .aromaticity()
                                    .map(|aromaticity| aromaticity.bond_is_aromatic(bid))
                                    == Some(true)
                                {
                                    12
                                } else {
                                    match b.order() {
                                        BondOrder::Zero => 0,
                                        BondOrder::Single => 1,
                                        BondOrder::Double => 2,
                                        BondOrder::Triple => 3,
                                        BondOrder::Quadruple => 4,
                                        BondOrder::Dative => 17,
                                    }
                                },
                                bond_stereo(mol, bid),
                                rank[b.other_atom(id).expect("the bond joins the atom").index()],
                            )
                        })
                        .collect();
                    neighbors.sort_by(|a, b| b.cmp(a));
                    (
                        id,
                        (
                            rank[id.index()],
                            a.atom_map().map_or(0, std::num::NonZero::get),
                            neighbors.len(),
                            a.element().atomic_number(),
                            a.isotope().map_or(0, std::num::NonZero::get),
                            mol.implicit_hydrogens(id).unwrap_or(0),
                            a.formal_charge() as u32,
                            atom_stereo(mol, id, &rank),
                            neighbors,
                        ),
                    )
                })
                .collect();
            order[offset..end].sort_by_key(|a| &keys[a]);
            let mut start = offset;
            let mut changed = Vec::new();
            for i in offset..end {
                if i > offset && keys[&order[i]] != keys[&order[i - 1]] {
                    start = i;
                }
                if start != offset {
                    changed.push(order[i]);
                }
                rank[order[i].index()] = start;
            }
            activate(mol, &changed, &order, &rank, &mut active, &mut queued);
        }
        let tie = order
            .windows(2)
            .position(|w| rank[w[0].index()] == rank[w[1].index()]);
        let Some(i) = tie else {
            return Ok(rank);
        };
        let end = (i + 1..order.len())
            .take_while(|&j| rank[order[j].index()] == rank[order[i].index()])
            .last()
            .expect("tied class");
        rank[order[end].index()] = end;
        activate(mol, &[order[end]], &order, &rank, &mut active, &mut queued);
    }
}

fn bond_stereo(mol: Perceived<'_>, bond: BondIndex) -> u8 {
    mol.stereo_elements()
        .find_map(|(_, e)| match &e.kind {
            StereoElementKind::Axis(s) if s.axis == bond => Some(match s.orientation {
                None => 1,
                Some(AxisOrientation::Clockwise) => 6,
                Some(AxisOrientation::CounterClockwise) => 7,
            }),
            StereoElementKind::DoubleBond(s) if s.bond == bond => Some(match s.orientation {
                None => 1,
                Some(DoubleBondOrientation::Together) => 4,
                Some(DoubleBondOrientation::Opposite) => 5,
            }),
            _ => None,
        })
        .unwrap_or(0)
}

fn atom_stereo(mol: Perceived<'_>, atom: AtomIndex, rank: &[usize]) -> (bool, u8) {
    for (_, e) in mol.stereo_elements() {
        if matches!(&e.kind, StereoElementKind::Allene(s) if s.center == atom) {
            return (true, 0);
        }
        if let StereoElementKind::Tetrahedral(s) = &e.kind {
            if s.center != atom {
                continue;
            }
            let Some(o) = s.orientation else {
                return (false, 0);
            };
            let r: Vec<_> = s
                .carriers
                .iter()
                .filter_map(|c| match c {
                    StereoCarrier::Atom(a) => Some(rank[a.index()]),
                    _ => None,
                })
                .collect();
            if r.iter().collect::<BTreeSet<_>>().len() != r.len() {
                return (true, 0);
            }
            let odd = r
                .iter()
                .enumerate()
                .map(|(i, a)| r[i + 1..].iter().filter(|b| a > *b).count())
                .sum::<usize>()
                % 2
                != 0;
            return (
                true,
                if (o == TetrahedralOrientation::Clockwise) ^ odd {
                    2
                } else {
                    1
                },
            );
        }
    }
    (false, 0)
}

fn activate(
    mol: Perceived<'_>,
    changed: &[AtomIndex],
    order: &[AtomIndex],
    rank: &[usize],
    active: &mut Vec<AtomIndex>,
    queued: &mut BTreeSet<AtomIndex>,
) {
    let touched: BTreeSet<_> = changed
        .iter()
        .flat_map(|&a| mol.neighbors(a).expect("live atom"))
        .map(|a| rank[a.index()])
        .collect();
    for p in touched {
        if p + 1 < order.len() && rank[order[p + 1].index()] == p && queued.insert(order[p]) {
            active.push(order[p]);
        }
    }
}

pub(super) fn orders(
    mol: Perceived<'_>,
    work: &mut super::search::Work<'_>,
) -> Result<BTreeMap<BondIndex, BondOrder>, ChemistryError> {
    let aromatic: BTreeSet<_> = mol
        .bonds()
        .filter_map(|(id, _)| {
            (mol.perception()
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(id))
                == Some(true))
            .then_some(id)
        })
        .collect();
    let mut result: BTreeMap<_, _> = mol.bonds().map(|(id, b)| (id, b.order())).collect();
    if aromatic.is_empty() {
        return Ok(result);
    }
    work.charge(
        mol.atom_count()
            .saturating_mul(mol.atom_count() + mol.bond_count()),
    )?;
    let rank = ranks(mol, work)?;
    let slots = mol.atom_count();
    let mut all = BTreeSet::new();
    let mut demand = vec![false; slots];
    for &id in &aromatic {
        let b = mol.bond(id).expect("live bond");
        all.extend([b.a(), b.b()]);
        if b.order() == BondOrder::Double {
            demand[b.a().index()] = true;
            demand[b.b().index()] = true;
        }
        // An aromatic flag can coexist with an explicit triple bond (arynes).
        // Canonical Kekulization redistributes only the single/double system.
        if matches!(b.order(), BondOrder::Single | BondOrder::Double) {
            result.insert(id, BondOrder::Single);
        }
    }
    // RDKit's Kekulize walks the aromatic atoms breadth-first in rank order
    // and pairs each atom that needs a double bond with its lowest-ranked
    // partner first.
    let mut neighbors = vec![Vec::new(); slots];
    for &a in &all {
        let mut around: Vec<_> = mol
            .incident_bonds(a)
            .expect("live atom")
            .filter(|(id, _)| aromatic.contains(id))
            .map(|(id, b)| {
                (
                    b.other_atom(a).expect("the bond joins the atom").index(),
                    id.index(),
                )
            })
            .collect();
        around.sort_by_key(|&(n, _)| rank[n]);
        neighbors[a.index()] = around;
    }
    let mut roots: Vec<_> = all.iter().map(|a| a.index()).collect();
    roots.sort_by_key(|&a| rank[a]);
    let sequence = breadth_first_sequence(&neighbors, &roots);
    let step_work = mol.atom_count() + mol.bond_count();
    let doubles = first_matching(
        &neighbors,
        demand,
        MatchOrder::Sequence(&sequence),
        |step| match step {
            SearchStep::Continue => Ok(()),
            SearchStep::Branch | SearchStep::Fork => work.charge(step_work),
        },
    )?;
    let Some(doubles) = doubles else {
        return Err(PerceptionStep::ResonanceStructures.invalid_electron_count());
    };
    for b in doubles {
        result.insert(BondIndex::new(b as u32), BondOrder::Double);
    }
    Ok(result)
}
