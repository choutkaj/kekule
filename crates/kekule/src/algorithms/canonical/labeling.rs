//! Complete, bounded individualization/refinement canonical labeling.
//!
//! Color refinement alone is not a canonical labeling: inequivalent vertices
//! can retain the same color. Every unresolved choice is explored, except for
//! exact twins whose transposition is a proved automorphism. The least complete
//! colored adjacency and stereo certificate selects an order. Equal
//! certificates describe the same labeled graph, so choosing either cannot
//! affect what a caller writes from the order.

use std::collections::BTreeMap;

use super::refinement::refine;
use crate::failure::{LimitExceeded, Resource};
use crate::molecule::StereoGroupKind;

/// Maximum pending atom labels of canonical labeling.
const MAX_CANONICAL_PENDING_LABELS: usize = 2_000_000;

/// The graph that [`canonical_labels`] labels: atoms by dense index.
#[derive(Debug)]
pub(crate) struct LabelingGraph {
    /// Each atom's `(neighbor, bond code)` pairs, sorted.
    pub(crate) adjacency: Vec<Vec<(usize, u8)>>,
    /// Each atom's initial color, a dense rank of its invariants.
    pub(crate) initial: Vec<usize>,
    /// The stereo elements, whose carriers are atoms, or the atom count for
    /// an implicit hydrogen and one more for an implicit lone pair.
    pub(crate) stereo: Vec<LabelStereo>,
    /// Stereo groups, as their kind and member indices into `stereo`.
    pub(crate) groups: Vec<(StereoGroupKind, Vec<usize>)>,
    /// Whether each atom is referenced by a stereo element.
    pub(crate) stereo_atoms: Vec<bool>,
}

/// The canonical order of `graph`'s atoms: the atom of each label, from
/// zero. Fails when the search visits more than `max_states` states or
/// refinement and pruning do more than `max_work` atom, edge and twin
/// visits.
pub(crate) fn canonical_labels(
    graph: LabelingGraph,
    max_states: usize,
    max_work: usize,
) -> Result<Vec<usize>, LimitExceeded> {
    canonical_certificate(graph, max_states, max_work).map(|(order, _)| order)
}

/// A canonical labeling's complete certificate: two labeling graphs with
/// equal initial colors are isomorphic, stereo included, exactly when their
/// certificates are equal.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub(crate) struct CanonicalCertificate(Certificate);

/// [`canonical_labels`] with the certificate of the order.
pub(crate) fn canonical_certificate(
    graph: LabelingGraph,
    max_states: usize,
    max_work: usize,
) -> Result<(Vec<usize>, CanonicalCertificate), LimitExceeded> {
    let LabelingGraph {
        adjacency,
        initial,
        stereo,
        groups,
        stereo_atoms,
    } = graph;
    Search {
        adjacency,
        stereo,
        groups,
        stereo_atoms,
        initial,
        states: 0,
        work: 0,
        max_states,
        max_work,
        best: None,
        automorphisms: Vec::new(),
    }
    .run()
}

type Certificate = (
    Vec<(usize, Vec<(usize, u8)>)>,
    Vec<Vec<usize>>,
    Vec<(u8, Vec<Vec<usize>>)>,
);

/// A stereo element of a [`LabelingGraph`], over atom indices.
#[derive(Debug)]
pub(crate) enum LabelStereo {
    Tetrahedral {
        center: usize,
        carriers: Vec<usize>,
        clockwise: bool,
    },
    DoubleBond {
        left: usize,
        right: usize,
        left_carrier: usize,
        right_carrier: usize,
        together: bool,
    },
    Allene {
        center: usize,
        left: usize,
        right: usize,
        left_carrier: usize,
        right_carrier: usize,
        clockwise: bool,
    },
}

/// The order here is a serialization preference, not a chemical ordering of
/// stereo relationships. Correlated groups never refine by absolute handedness.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum StereoRefinementKind {
    None,
    Ungrouped,
    Absolute,
    Or,
    And,
    Relative,
    Racemic,
}

struct Search {
    stereo: Vec<LabelStereo>,
    groups: Vec<(StereoGroupKind, Vec<usize>)>,
    stereo_atoms: Vec<bool>,
    adjacency: Vec<Vec<(usize, u8)>>,
    initial: Vec<usize>,
    states: usize,
    work: usize,
    max_states: usize,
    max_work: usize,
    best: Option<(Certificate, Vec<usize>)>,
    automorphisms: Vec<Vec<usize>>,
}

struct Frame {
    colors: Vec<usize>,
    choices: Vec<usize>,
    next: usize,
}

impl Search {
    fn run(&mut self) -> Result<(Vec<usize>, CanonicalCertificate), LimitExceeded> {
        let mut pending = Vec::<Frame>::new();
        let mut colors = self.initial.clone();
        loop {
            self.states += 1;
            if self.states > self.max_states {
                return Err(LimitExceeded::new(
                    Resource::SearchStates,
                    self.max_states,
                    self.states,
                ));
            }
            self.refine(&mut colors)?;
            let mut cells = BTreeMap::<usize, Vec<usize>>::new();
            for (atom, color) in colors.iter().copied().enumerate() {
                cells.entry(color).or_default().push(atom);
            }
            let cell = cells
                .values()
                .filter(|cell| cell.len() > 1)
                .min_by_key(|cell| (cell.len(), colors[cell[0]]));
            if let Some(cell) = cell {
                let mut choices = Vec::<usize>::new();
                for &atom in cell {
                    let mut redundant = false;
                    for &prior in &choices {
                        self.charge_work(
                            self.adjacency[prior]
                                .len()
                                .saturating_add(self.adjacency[atom].len())
                                .saturating_add(1),
                        )?;
                        if self.twins(prior, atom) {
                            redundant = true;
                            break;
                        }
                    }
                    if !redundant {
                        choices.push(atom);
                    }
                }
                let labels = pending.len().saturating_add(1).saturating_mul(colors.len());
                if labels > MAX_CANONICAL_PENDING_LABELS {
                    return Err(LimitExceeded::new(
                        Resource::Labels,
                        MAX_CANONICAL_PENDING_LABELS,
                        labels,
                    ));
                }
                pending.push(Frame {
                    colors,
                    choices,
                    next: 0,
                });
            } else {
                self.consider(&colors);
            }
            // An explicit stack keeps the search and its failure cleanup safe
            // even when a caller constructs a graph with a very deep partition.
            loop {
                let Some(frame) = pending.last_mut() else {
                    let (certificate, order) =
                        self.best.take().expect("a completed search visits a leaf");
                    return Ok((order, CanonicalCertificate(certificate)));
                };
                if let Some(&atom) = frame.choices.get(frame.next) {
                    let redundant = self.equivalent_to_prior_choice(
                        &frame.colors,
                        &frame.choices[..frame.next],
                        atom,
                    )?;
                    frame.next += 1;
                    if redundant {
                        continue;
                    }
                    colors = frame.colors.clone();
                    let chosen = colors[atom];
                    for (index, color) in colors.iter_mut().enumerate() {
                        *color = *color * 2 + usize::from(*color == chosen && index != atom);
                    }
                    break;
                }
                pending.pop();
            }
        }
    }

    fn equivalent_to_prior_choice(
        &mut self,
        colors: &[usize],
        prior: &[usize],
        atom: usize,
    ) -> Result<bool, LimitExceeded> {
        if prior.is_empty() || self.automorphisms.is_empty() {
            return Ok(false);
        }
        self.charge_work(colors.len().saturating_mul(self.automorphisms.len()))?;
        // Only automorphisms preserving every current partition cell can map
        // two branches of this frame. Their compositions preserve it as well.
        let generators = self
            .automorphisms
            .iter()
            .filter(|permutation| {
                permutation
                    .iter()
                    .enumerate()
                    .all(|(from, &to)| colors[from] == colors[to])
            })
            .collect::<Vec<_>>();
        let mut seen = vec![false; colors.len()];
        let mut pending = prior.to_vec();
        for &value in prior {
            seen[value] = true;
        }
        let mut work = 0usize;
        while let Some(value) = pending.pop() {
            for permutation in &generators {
                work = work.saturating_add(1);
                let other = permutation[value];
                if other == atom {
                    self.charge_work(work)?;
                    return Ok(true);
                }
                if !seen[other] {
                    seen[other] = true;
                    pending.push(other);
                }
            }
        }
        self.charge_work(work)?;
        Ok(false)
    }

    fn refine(&mut self, colors: &mut Vec<usize>) -> Result<(), LimitExceeded> {
        let cost = colors
            .len()
            .saturating_add(self.adjacency.iter().map(Vec::len).sum::<usize>())
            .saturating_add(self.stereo.len())
            .saturating_add(
                self.groups
                    .iter()
                    .map(|(_, members)| members.len())
                    .sum::<usize>(),
            );
        refine(colors, |colors| {
            self.charge_work(cost)?;
            let stereo_keys = self.stereo_refinement_keys(colors);
            Ok(self
                .adjacency
                .iter()
                .enumerate()
                .map(|(atom, neighbors)| {
                    let mut neighborhood = neighbors
                        .iter()
                        .map(|&(other, bond)| (bond, colors[other]))
                        .collect::<Vec<_>>();
                    // RDKit compares neighbor lists in descending bond/class
                    // order. The full certificate still resolves residual ties.
                    neighborhood.sort_unstable_by(|a, b| b.cmp(a));
                    (colors[atom], stereo_keys[atom], neighborhood)
                })
                .collect())
        })
    }

    fn stereo_refinement_keys(&self, colors: &[usize]) -> Vec<(StereoRefinementKind, usize, u8)> {
        // Build each group signature once. Copying its member list into every
        // atom key would make a large correlated group quadratic in memory.
        let group_keys = self
            .groups
            .iter()
            .map(|(kind, members)| {
                let kind = match kind {
                    StereoGroupKind::Absolute => StereoRefinementKind::Absolute,
                    StereoGroupKind::Or => StereoRefinementKind::Or,
                    StereoGroupKind::And => StereoRefinementKind::And,
                    StereoGroupKind::Relative => StereoRefinementKind::Relative,
                    StereoGroupKind::Racemic => StereoRefinementKind::Racemic,
                };
                let mut ranks = members
                    .iter()
                    .filter_map(|i| match &self.stereo[*i] {
                        LabelStereo::Tetrahedral { center, .. } => Some(colors[*center]),
                        _ => None,
                    })
                    .collect::<Vec<_>>();
                ranks.sort_unstable();
                ranks.dedup();
                (kind, ranks)
            })
            .collect::<Vec<_>>();
        let mut sorted = group_keys.iter().collect::<Vec<_>>();
        sorted.sort_unstable();
        sorted.dedup();
        let mut memberships = vec![(StereoRefinementKind::Ungrouped, 0); self.stereo.len()];
        for ((_, members), key) in self.groups.iter().zip(&group_keys) {
            let class = sorted.binary_search(&key).expect("group key is indexed");
            for &member in members {
                memberships[member] = (key.0, class);
            }
        }
        let mut keys = vec![(StereoRefinementKind::None, 0, 0); colors.len()];
        for (index, element) in self.stereo.iter().enumerate() {
            let LabelStereo::Tetrahedral {
                center,
                carriers,
                clockwise,
            } = element
            else {
                continue;
            };
            let (kind, members) = memberships[index];
            let mut chirality = 0;
            // A correlated group and its joint inverse are the same assertion.
            // Its absolute orientation must not split the refinement classes.
            if matches!(
                kind,
                StereoRefinementKind::Ungrouped | StereoRefinementKind::Absolute
            ) {
                let ranks = carriers
                    .iter()
                    .map(|atom| colors.get(*atom).copied().unwrap_or(*atom))
                    .collect::<Vec<_>>();
                let mut sorted = ranks.clone();
                sorted.sort_unstable();
                sorted.dedup();
                if sorted.len() == ranks.len() {
                    let odd = (0..ranks.len())
                        .flat_map(|i| (i + 1..ranks.len()).map(move |j| (i, j)))
                        .filter(|&(i, j)| ranks[i] > ranks[j])
                        .count()
                        % 2
                        != 0;
                    // Core Clockwise spells SMILES @, which RDKit names CCW.
                    chirality = 1 + u8::from(*clockwise == odd);
                }
            }
            keys[*center] = (kind, members, chirality);
        }
        keys
    }

    fn charge_work(&mut self, cost: usize) -> Result<(), LimitExceeded> {
        self.work = self.work.saturating_add(cost);
        if self.work > self.max_work {
            Err(LimitExceeded::new(Resource::Work, self.max_work, self.work))
        } else {
            Ok(())
        }
    }

    /// Whether the carriers of a double bond's, cumulene's or allene's two
    /// ends differ in parity from each end's lowest-labeled substituent: the
    /// stated relation then inverts in the labeled graph. An end's chain
    /// bond is double, so its substituents are its single-bond neighbors.
    fn ends_inverted(&self, colors: &[usize], ends: [(usize, usize); 2]) -> bool {
        let label = |atom: usize| colors.get(atom).copied().unwrap_or(atom);
        let differs = |(end, carrier): (usize, usize)| {
            let first = self.adjacency[end]
                .iter()
                .filter(|&&(neighbor, bond)| {
                    neighbor != ends[0].0 && neighbor != ends[1].0 && bond == 1
                })
                .map(|&(neighbor, _)| label(neighbor))
                .min()
                .expect("SMILES stereo ends have an explicit single-bond carrier");
            label(carrier) != first
        };
        differs(ends[0]) != differs(ends[1])
    }

    fn twins(&self, left: usize, right: usize) -> bool {
        !self.stereo_atoms[left]
            && !self.stereo_atoms[right]
            && self.adjacency[left]
                .iter()
                .filter(|(atom, _)| *atom != right)
                .eq(self.adjacency[right]
                    .iter()
                    .filter(|(atom, _)| *atom != left))
    }

    fn consider(&mut self, colors: &[usize]) {
        let mut order = (0..colors.len()).collect::<Vec<_>>();
        order.sort_unstable_by_key(|&atom| colors[atom]);
        let certificate = order
            .iter()
            .map(|&atom| {
                let mut neighbors = self.adjacency[atom]
                    .iter()
                    .map(|&(other, bond)| (colors[other], bond))
                    .collect::<Vec<_>>();
                neighbors.sort_unstable();
                (self.initial[atom], neighbors)
            })
            .collect::<Vec<_>>();
        let mut stereo = self
            .stereo
            .iter()
            .map(|element| {
                let label = |atom: usize| colors.get(atom).copied().unwrap_or(atom);
                match element {
                    LabelStereo::Tetrahedral {
                        center,
                        carriers,
                        clockwise,
                    } => {
                        let mut carriers = carriers.iter().copied().map(label).collect::<Vec<_>>();
                        let odd = (0..carriers.len())
                            .flat_map(|i| (i + 1..carriers.len()).map(move |j| (i, j)))
                            .filter(|&(i, j)| carriers[i] > carriers[j])
                            .count()
                            % 2
                            != 0;
                        carriers.sort_unstable();
                        let mut value = vec![0, label(*center)];
                        value.extend(carriers);
                        value.push(usize::from(*clockwise == odd));
                        value
                    }
                    LabelStereo::DoubleBond {
                        left,
                        right,
                        left_carrier,
                        right_carrier,
                        together,
                    } => {
                        let mut endpoints = [label(*left), label(*right)];
                        endpoints.sort_unstable();
                        let inverted = self.ends_inverted(
                            colors,
                            [(*left, *left_carrier), (*right, *right_carrier)],
                        );
                        vec![
                            1,
                            endpoints[0],
                            endpoints[1],
                            usize::from(*together != inverted),
                        ]
                    }
                    // Exchanging the ends with their carriers keeps an
                    // allene's handedness, so sorted ends describe it.
                    LabelStereo::Allene {
                        center,
                        left,
                        right,
                        left_carrier,
                        right_carrier,
                        clockwise,
                    } => {
                        let mut ends = [label(*left), label(*right)];
                        ends.sort_unstable();
                        let inverted = self.ends_inverted(
                            colors,
                            [(*left, *left_carrier), (*right, *right_carrier)],
                        );
                        vec![
                            2,
                            label(*center),
                            ends[0],
                            ends[1],
                            usize::from(*clockwise != inverted),
                        ]
                    }
                }
            })
            .collect::<Vec<_>>();
        let mut groups = Vec::new();
        for (kind, members) in &self.groups {
            // A non-absolute group represents a correlated choice of a whole
            // configuration and its inverse, not independent choices per site.
            if *kind != StereoGroupKind::Absolute {
                let first = *members
                    .iter()
                    .min_by_key(|&&i| &stereo[i][..stereo[i].len() - 1])
                    .expect("validated nonempty group");
                if stereo[first].last() == Some(&1) {
                    for &i in members {
                        *stereo[i]
                            .last_mut()
                            .expect("a stereo label ends with its parity") ^= 1;
                    }
                }
            }
            let mut values = members
                .iter()
                .map(|&i| stereo[i][..stereo[i].len() - 1].to_vec())
                .collect::<Vec<_>>();
            values.sort();
            groups.push((*kind as u8, values));
        }
        groups.sort();
        stereo.sort_unstable();
        let certificate = (certificate, stereo, groups);
        if let Some((best, representative)) = &self.best {
            if *best == certificate {
                // Equal complete certificates prove a graph-and-stereo
                // automorphism. Reuse it to avoid equivalent subtrees.
                let mut permutation = vec![0; order.len()];
                for (&from, &to) in representative.iter().zip(&order) {
                    permutation[from] = to;
                }
                if permutation.iter().enumerate().any(|(from, &to)| from != to)
                    && !self.automorphisms.contains(&permutation)
                    && self
                        .automorphisms
                        .len()
                        .saturating_add(1)
                        .saturating_mul(order.len())
                        <= MAX_CANONICAL_PENDING_LABELS
                {
                    self.automorphisms.push(permutation);
                }
            }
        }
        if self
            .best
            .as_ref()
            .is_none_or(|(best, _)| certificate < *best)
        {
            self.best = Some((certificate, order));
        }
    }
}
