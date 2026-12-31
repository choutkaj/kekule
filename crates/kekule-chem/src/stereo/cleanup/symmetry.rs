//! Exact, bounded orientation-reversing graph automorphisms.
//!
//! Refinement only rules out mappings; equal colors are never a symmetry proof.
//! Hydrogen expansion is detached and preserves the owner's IDs and declarations.
use super::eligibility::{interchangeable_chalcogen, AtomIdentity};
use super::*;
use crate::descriptors::{dense_ranks, refine_infallibly};
use crate::perception::Perceived;
use kekule_core::diagnostics::{LimitExceeded, Resource};
use kekule_core::math::DisjointSets;
use kekule_core::stereo::AxisOrientation;
use kekule_core::stereo::DoubleBondOrientation;
use kekule_core::stereo::StereoCarrier;
use kekule_core::stereo::StereoElement;
use kekule_core::stereo::StereoElementKind;
use kekule_core::stereo::StereoGroupId;
use kekule_core::stereo::StereoGroupKind;
use kekule_core::stereo::TetrahedralOrientation;
use std::collections::{BTreeMap, BTreeSet};

const UNMAPPED: usize = usize::MAX;
const LONE_PAIR: usize = usize::MAX - 1;

struct AnalysisGraph {
    adjacency: Vec<Vec<(usize, u8)>>,
    colors: Vec<usize>,
    atoms: Vec<usize>,
    hydrogens: Vec<Option<usize>>,
    anchors: Vec<usize>,
}

impl AnalysisGraph {
    fn new(mol: Perceived<'_>, options: StereoSearchOptions) -> Result<Self, ChemistryError> {
        let size = mol.atom_count()
            + mol
                .atom_indices()
                .map(|id| usize::from(atom_hydrogen_count(mol, id)))
                .sum::<usize>();
        if size > options.max_atoms {
            return Err(crate::stereo::cleanup::error::limit_exceeded(
                LimitExceeded::new(Resource::Atoms, options.max_atoms, size),
            ));
        }
        // Terminal chalcogens that proton transfer and resonance interchange
        // (a phosphate's `=O`, `-OH`, `-O⁻`, `-O-Mg`) are one kind of vertex
        // with one kind of bond, and their hydrogens and metals are detached.
        let detached = |atom: AtomIndex| {
            let element = mol.atom(atom).expect("live atom").element();
            element.symbol() == "H" || element.is_metal()
        };
        let mut interchangeable = vec![None; mol.atom_count()];
        for id in mol.atom_indices() {
            let mut heavy = mol
                .neighbors(id)
                .expect("live atom")
                .filter(|&neighbor| !detached(neighbor));
            if let (Some(center), None) = (heavy.next(), heavy.next()) {
                interchangeable[id.index()] = interchangeable_chalcogen(mol, center, id);
            }
        }
        let mut atoms = vec![UNMAPPED; mol.atom_count()];
        let mut signatures = Vec::with_capacity(size);
        for (id, atom) in mol.atoms() {
            atoms[id.index()] = signatures.len();
            signatures.push((
                interchangeable[id.index()]
                    .clone()
                    .unwrap_or_else(|| AtomIdentity::of(atom)),
                mol.perception()
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(id))
                    == Some(true),
            ));
        }
        let mut adjacency = vec![Vec::new(); size];
        for (id, bond) in mol.bonds() {
            let (a, b) = (atoms[bond.a().index()], atoms[bond.b().index()]);
            let ends = [bond.a(), bond.b()].map(|atom| interchangeable[atom.index()].is_some());
            if ends.contains(&true) {
                if ![bond.a(), bond.b()].iter().any(|&atom| detached(atom)) {
                    adjacency[a].push((b, 8));
                    adjacency[b].push((a, 8));
                }
                continue;
            }
            let order = if matches!(bond.order(), BondOrder::Single | BondOrder::Double)
                && mol
                    .perception()
                    .aromaticity()
                    .map(|aromaticity| aromaticity.bond_is_aromatic(id))
                    == Some(true)
            {
                7
            } else {
                match bond.order() {
                    BondOrder::Zero => 0,
                    BondOrder::Single => 1,
                    BondOrder::Double => 2,
                    BondOrder::Triple => 3,
                    BondOrder::Quadruple => 4,
                    BondOrder::Dative => 5,
                }
            };
            adjacency[a].push((b, order));
            adjacency[b].push((a, if order == 5 { 6 } else { order }));
        }
        let mut hydrogens = vec![None; atoms.len()];
        for id in mol.atom_indices() {
            for _ in 0..atom_hydrogen_count(mol, id) {
                let hydrogen = signatures.len();
                hydrogens[id.index()].get_or_insert(hydrogen);
                signatures.push((AtomIdentity::hydrogen(), false));
                if interchangeable[id.index()].is_some() {
                    continue;
                }
                adjacency[atoms[id.index()]].push((hydrogen, 1));
                adjacency[hydrogen].push((atoms[id.index()], 1));
            }
        }
        // Unsupported axis/group dependencies must not supply a false proof.
        // Holding their explicit reference frame fixed is conservative.
        let mut anchors = Vec::new();
        for (_, element) in mol.stereo_elements() {
            if let StereoElementKind::Tetrahedral(stereo) = &element.kind {
                if unclassified_tetrahedral_geometry(mol, stereo.center) {
                    anchors.push(atoms[stereo.center.index()]);
                    anchors.extend(stereo.carriers.iter().filter_map(|carrier| match carrier {
                        StereoCarrier::Atom(id) => Some(atoms[id.index()]),
                        StereoCarrier::ImplicitHydrogen => hydrogens[stereo.center.index()],
                        StereoCarrier::ImplicitLonePair => None,
                    }));
                }
            }
            if let StereoElementKind::Axis(axis) = &element.kind {
                let bond = mol.bond(axis.axis).expect("validated axis");
                anchors.extend([atoms[bond.a().index()], atoms[bond.b().index()]]);
                anchors.extend(axis.carriers.iter().filter_map(|carrier| match carrier {
                    StereoCarrier::Atom(id) => Some(atoms[id.index()]),
                    _ => None,
                }));
            }
        }
        anchors.sort_unstable();
        anchors.dedup();
        Ok(Self {
            adjacency,
            colors: dense_ranks(&signatures),
            atoms,
            hydrogens,
            anchors,
        })
    }

    fn carrier(&self, center: AtomIndex, carrier: StereoCarrier) -> Option<usize> {
        match carrier {
            StereoCarrier::Atom(id) => Some(self.atoms[id.index()]),
            StereoCarrier::ImplicitHydrogen => self.hydrogens[center.index()],
            StereoCarrier::ImplicitLonePair => Some(LONE_PAIR),
        }
    }

    fn refined(&self, sites: &[Site], active: &[bool], focus: usize) -> Vec<usize> {
        let mut marks = vec![Vec::new(); self.colors.len()];
        for (i, site) in sites.iter().enumerate().filter(|(i, _)| active[*i]) {
            let mark = if i == focus || site.fixed {
                i + 3
            } else {
                site.focus.len()
            };
            for &atom in &site.focus {
                marks[atom].push(mark);
            }
        }
        for (i, &atom) in self.anchors.iter().enumerate() {
            marks[atom].push(sites.len() + i + 3);
        }
        let mut colors = dense_ranks(&self.colors.iter().copied().zip(marks).collect::<Vec<_>>());
        refine_infallibly(&mut colors, |colors| self.signatures(colors));
        colors
    }

    /// `colors` split by the colors of each vertex's neighbors, one bond
    /// away: a partition as fine as `colors` or finer.
    fn refined_once(&self, colors: &[usize]) -> Vec<usize> {
        dense_ranks(&self.signatures(colors))
    }

    /// Each vertex's color and its neighbors' bonds and colors.
    fn signatures(&self, colors: &[usize]) -> Vec<(usize, Vec<(u8, usize)>)> {
        self.adjacency
            .iter()
            .enumerate()
            .map(|(i, neighbors)| {
                let mut environment: Vec<_> = neighbors
                    .iter()
                    .map(|&(j, bond)| (bond, colors[j]))
                    .collect();
                environment.sort_unstable();
                (colors[i], environment)
            })
            .collect()
    }

    /// [`Self::possibly_tied`] for `sites`, refined by hashed signatures:
    /// a vertex's next color hashes its color with its neighbors' bonds and
    /// colors, in any order. Equal signatures hash alike, so each round's
    /// partition is at most as fine as the one [`Self::possibly_tied`]
    /// reaches in that round, and refining stops once a round splits no
    /// class: a site this finds told apart is told apart there too, and a
    /// collision can only leave a site tied.
    fn possibly_tied_hashed(&self, sites: &[Site]) -> Vec<bool> {
        fn mix(value: u64) -> u64 {
            // SplitMix64's finalizer.
            let value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            let value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            value ^ (value >> 31)
        }
        let classes = |colors: &[usize]| {
            let mut sorted = colors.to_vec();
            sorted.sort_unstable();
            sorted.dedup();
            sorted.len()
        };
        let mut tied = vec![true; sites.len()];
        let mut colors = self.colors.clone();
        let mut count = classes(&colors);
        loop {
            for (site, tied) in sites.iter().zip(&mut tied) {
                *tied = *tied && site.ties(&colors);
            }
            if !tied.contains(&true) {
                return tied;
            }
            let next: Vec<usize> = (self.adjacency.iter().enumerate())
                .map(|(i, neighbors)| {
                    let environment = neighbors.iter().fold(0u64, |sum, &(j, bond)| {
                        sum.wrapping_add(mix(((colors[j] as u64) << 8) | u64::from(bond)))
                    });
                    mix(mix(colors[i] as u64) ^ environment) as usize
                })
                .collect();
            let next_count = classes(&next);
            if next_count <= count {
                return tied;
            }
            colors = next;
            count = next_count;
        }
    }

    /// The sites whose carriers the constitution alone may not tell apart.
    /// Refinement only splits colors, and the colors of [`Self::refined`]
    /// start from these and split them further, so carriers that some round
    /// of refining the constitution tells apart are told apart there too,
    /// and their site cannot be reversed. Refining stops as soon as every
    /// site is told apart, which takes a few rounds where each center's
    /// ligands differ near it, as along a peptide.
    fn possibly_tied(&self, sites: &[Site]) -> Vec<bool> {
        let mut tied = vec![true; sites.len()];
        let mut colors = self.colors.clone();
        loop {
            for (site, tied) in sites.iter().zip(&mut tied) {
                *tied = *tied && site.ties(&colors);
            }
            if !tied.contains(&true) {
                return tied;
            }
            let next = self.refined_once(&colors);
            if next == colors {
                return tied;
            }
            colors = next;
        }
    }
}

struct Site {
    focus: Vec<usize>,
    carriers: Vec<Vec<usize>>,
    parity: Option<bool>,
    fixed: bool,
    group: Option<(StereoGroupId, StereoGroupKind)>,
}

fn odd_permutation(from: &[usize], to: &[usize]) -> Option<bool> {
    let permutation: Vec<_> = from
        .iter()
        .map(|atom| to.iter().position(|other| atom == other))
        .collect::<Option<_>>()?;
    Some(
        permutation
            .iter()
            .enumerate()
            .map(|(i, value)| {
                permutation[i + 1..]
                    .iter()
                    .filter(|other| *other < value)
                    .count()
            })
            .sum::<usize>()
            % 2
            != 0,
    )
}

impl Site {
    fn new(mol: &Topology, graph: &AnalysisGraph, candidate: &StereoCandidate) -> Self {
        let (focus, carriers, element) = match candidate {
            StereoCandidate::Tetrahedral { center, carriers } => (
                vec![graph.atoms[center.index()]],
                vec![carriers.iter().map(|&c| graph.carrier(*center, c).expect("eligible carrier")).collect()],
                mol.stereo_elements().find(|(_, element)| matches!(&element.kind, StereoElementKind::Tetrahedral(s) if s.center == *center)),
            ),
            StereoCandidate::DoubleBond { bond, left, right, left_carriers, right_carriers } => (
                vec![graph.atoms[left.index()], graph.atoms[right.index()]],
                end_carriers(graph, [(*left, left_carriers), (*right, right_carriers)]),
                mol.stereo_elements().find(|(_, element)| matches!(&element.kind, StereoElementKind::DoubleBond(s) if s.bond == *bond)),
            ),
            // An allene inverts, as a double bond does, when the carriers
            // at one end exchange, and keeps its handedness when the ends
            // exchange with their carriers.
            StereoCandidate::Allene { center, left, right, left_carriers, right_carriers } => (
                vec![graph.atoms[left.index()], graph.atoms[right.index()]],
                end_carriers(graph, [(*left, left_carriers), (*right, right_carriers)]),
                mol.stereo_elements().find(|(_, element)| matches!(&element.kind, StereoElementKind::Allene(s) if s.center == *center)),
            ),
        };
        let mut site = Self {
            focus,
            carriers,
            parity: None,
            fixed: true,
            group: None,
        };
        if let Some((id, element)) = element {
            site.parity = site.represented_parity(graph, element);
            site.group = mol.stereo_groups().find_map(|(group_id, group)| {
                (group.kind != StereoGroupKind::Absolute && group.members.contains(&id))
                    .then_some((group_id, group.kind))
            });
            site.fixed = site.parity.is_none();
        }
        site
    }

    fn represented_parity(&self, graph: &AnalysisGraph, element: &StereoElement) -> Option<bool> {
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                let carriers = stereo
                    .carriers
                    .iter()
                    .map(|&c| graph.carrier(stereo.center, c))
                    .collect::<Option<Vec<_>>>()?;
                Some(
                    (stereo.orientation? == TetrahedralOrientation::Clockwise)
                        ^ odd_permutation(&carriers, &self.carriers[0])?,
                )
            }
            StereoElementKind::DoubleBond(_) | StereoElementKind::Allene(_) => {
                let (mut parity, ends) = match &element.kind {
                    StereoElementKind::DoubleBond(stereo) => (
                        stereo.orientation? == DoubleBondOrientation::Opposite,
                        [
                            (stereo.left, stereo.left_carrier),
                            (stereo.right, stereo.right_carrier),
                        ],
                    ),
                    StereoElementKind::Allene(stereo) => (
                        stereo.orientation? == AxisOrientation::Clockwise,
                        [
                            (stereo.left, stereo.left_carrier),
                            (stereo.right, stereo.right_carrier),
                        ],
                    ),
                    _ => unreachable!("matched above"),
                };
                for (center, carrier) in ends {
                    let side = self
                        .focus
                        .iter()
                        .position(|&i| i == graph.atoms[center.index()])?;
                    parity ^= self.carriers[side]
                        .iter()
                        .position(|&i| Some(i) == graph.carrier(center, carrier))?
                        != 0;
                }
                Some(parity)
            }
            StereoElementKind::Axis(_) => None,
        }
    }

    /// Whether two carriers on one side have the same color.
    fn ties(&self, colors: &[usize]) -> bool {
        self.carriers.iter().any(|carriers| {
            let mut ranks: Vec<_> = carriers
                .iter()
                .map(|&i| if i == LONE_PAIR { LONE_PAIR } else { colors[i] })
                .collect();
            ranks.sort_unstable();
            ranks.windows(2).any(|pair| pair[0] == pair[1])
        })
    }

    fn ready(&self, mapping: &[usize]) -> bool {
        self.focus
            .iter()
            .chain(self.carriers.iter().flatten())
            .all(|&atom| atom == LONE_PAIR || mapping[atom] != UNMAPPED)
    }

    fn mapped_focus_matches(&self, target: &Self, mapping: &[usize]) -> bool {
        self.focus.len() == target.focus.len()
            && (self
                .focus
                .iter()
                .map(|&i| mapping[i])
                .eq(target.focus.iter().copied())
                || self
                    .focus
                    .iter()
                    .map(|&i| mapping[i])
                    .eq(target.focus.iter().rev().copied()))
    }

    fn mapped_parity(&self, target: &Self, mapping: &[usize]) -> Option<bool> {
        let reverse = mapping[self.focus[0]] != target.focus[0];
        let mut odd = false;
        for (side, carriers) in self.carriers.iter().enumerate() {
            let mapped: Vec<_> = carriers
                .iter()
                .map(|&i| if i == LONE_PAIR { i } else { mapping[i] })
                .collect();
            let target_side = if reverse { 1 - side } else { side };
            odd ^= odd_permutation(&mapped, &target.carriers[target_side])?;
        }
        Some(odd)
    }
}

/// The carriers of each end of a double bond or cumulene as analysis
/// vertices, a lone pair standing for the missing second one.
fn end_carriers(
    graph: &AnalysisGraph,
    ends: [(AtomIndex, &Vec<StereoCarrier>); 2],
) -> Vec<Vec<usize>> {
    ends.into_iter()
        .map(|(end, carriers)| {
            let mut nodes: Vec<_> = carriers
                .iter()
                .map(|&carrier| graph.carrier(end, carrier).expect("eligible carrier"))
                .collect();
            if nodes.len() == 1 {
                nodes.push(LONE_PAIR);
            }
            nodes
        })
        .collect()
}

pub(super) fn filter(
    mol: Perceived<'_>,
    candidates: Vec<StereoCandidate>,
    options: StereoSearchOptions,
) -> Result<Vec<StereoCandidate>, ChemistryError> {
    let graph = AnalysisGraph::new(mol, options)?;
    let mut sites: Vec<_> = candidates
        .iter()
        .map(|candidate| Site::new(&mol, &graph, candidate))
        .collect();
    // Keep a group fixed when some of its members are outside the classified
    // candidate families. A partial group must never prove a false symmetry.
    for (id, group) in mol.stereo_groups() {
        let classified = sites
            .iter()
            .filter(|s| s.group.is_some_and(|(g, _)| g == id) && s.parity.is_some())
            .count();
        if group.kind != StereoGroupKind::Absolute && classified != group.members.len() {
            for site in &mut sites {
                if site.group.is_some_and(|(g, _)| g == id) {
                    site.fixed = true;
                }
            }
        }
    }
    let cages = cage_components(mol, &candidates);
    let mut active = vec![true; sites.len()];
    let tied = graph.possibly_tied(&sites);
    let mut work = 0;
    loop {
        let mut removed = Vec::new();
        for focus in (0..sites.len()).filter(|&i| active[i] && tied[i]) {
            // The sites of a rigid cage invert only together, so the test of
            // one leaves the others free: the proof then covers the cage.
            let cage = cages[focus].map_or_else(Vec::new, |cage| {
                (0..sites.len())
                    .filter(|&i| i != focus && active[i] && cages[i] == Some(cage))
                    .collect()
            });
            let mut visible = active.clone();
            for &i in &cage {
                visible[i] = false;
            }
            let active = &visible;
            let colors = graph.refined(&sites, active, focus);
            let can_reverse = sites[focus].ties(&colors);
            if can_reverse
                && Search::new(&graph, &sites, active, focus, colors)
                    .reverses(&mut work, options.max_search_states)?
            {
                removed.push(focus);
                removed.extend(cage);
            }
        }
        if removed.is_empty() {
            break;
        }
        for i in removed {
            active[i] = false;
        }
    }
    Ok(candidates
        .into_iter()
        .zip(active)
        .filter_map(|(candidate, active)| active.then_some(candidate))
        .collect())
}

/// Whether [`filter`] keeps the candidates of `kept`, indices into
/// `candidates`, whatever its search would find, told without searching.
///
/// [`filter`] searches only from a site that [`AnalysisGraph::possibly_tied`]
/// leaves tied, computed once, and removes only such a site and the sites of
/// its cage. Each site's flag there depends on the constitution and its own
/// carriers alone, so computing it for a few sites gives their flags in the
/// whole computation. A site that is not tied, in no cage with a tied site,
/// therefore stays through every round. `false` when some site of `kept`, or
/// of a cage of one, is tied: the search then decides. The analysis graph
/// fails, as in [`filter`], beyond the bounds of `options`.
///
/// Ties are found by [`AnalysisGraph::possibly_tied_hashed`], which finds
/// every site [`AnalysisGraph::possibly_tied`] leaves tied. Cages are found
/// among `candidates` only when a tetrahedral site of `kept` could lie in
/// one ([`may_be_caged`]); `candidates` must then be every local candidate,
/// as [`filter`] receives them, and otherwise need hold only those of
/// `kept`.
pub(super) fn keeps_without_search(
    mol: Perceived<'_>,
    candidates: &[StereoCandidate],
    kept: &[usize],
    options: StereoSearchOptions,
) -> Result<bool, ChemistryError> {
    let graph = AnalysisGraph::new(mol, options)?;
    let caged = kept.iter().any(|&i| {
        matches!(candidates[i], StereoCandidate::Tetrahedral { center, .. } if may_be_caged(mol, center))
    });
    let cages = if caged {
        cage_components(mol, candidates)
    } else {
        vec![None; candidates.len()]
    };
    let mut checked = kept.to_vec();
    for &i in kept {
        if let Some(cage) = cages[i] {
            checked.extend((0..candidates.len()).filter(|&j| cages[j] == Some(cage)));
        }
    }
    checked.sort_unstable();
    checked.dedup();
    let sites: Vec<_> = (checked.iter())
        .map(|&i| Site::new(&mol, &graph, &candidates[i]))
        .collect();
    Ok(!graph.possibly_tied_hashed(&sites).contains(&true))
}

/// Groups the tetrahedral candidates whose configurations a small cage ties
/// together: two bridgeheads joined by three bridges, every two of which
/// close a ring of at most eight atoms, cannot turn one bridgehead inside
/// the cage (in/out isomerism needs larger rings), and two atoms joined by a
/// bond and two paths that close rings of at most four atoms cannot fuse
/// trans. Such a pair inverts only jointly; the relation is closed
/// transitively, so all bridgeheads of an adamantane or a cubane form one
/// cage. `None` for a candidate in no cage.
fn cage_components(mol: Perceived<'_>, candidates: &[StereoCandidate]) -> Vec<Option<usize>> {
    let membership = mol
        .perception()
        .rings()
        .map(|rings| rings.membership())
        .expect("prepared ring membership");
    let bridgeheads: Vec<_> = candidates
        .iter()
        .enumerate()
        .filter_map(|(i, candidate)| match candidate {
            StereoCandidate::Tetrahedral { center, .. }
                if in_three_ring_bonds(mol, membership, *center) =>
            {
                Some((i, *center))
            }
            _ => None,
        })
        .collect();
    let mut cages = DisjointSets::new(candidates.len());
    let mut caged = vec![false; candidates.len()];
    for (k, &(i, a)) in bridgeheads.iter().enumerate() {
        for &(j, b) in &bridgeheads[k + 1..] {
            if cage_pair(&mol, a, b) {
                caged[i] = true;
                caged[j] = true;
                cages.union_into(j, i);
            }
        }
    }
    (0..candidates.len())
        .map(|i| caged[i].then(|| cages.find(i)))
        .collect()
}

/// Whether `center` has at least three ring bonds, which a bridgehead of a
/// cage has ([`cage_components`]).
fn in_three_ring_bonds(
    mol: Perceived<'_>,
    membership: &crate::perception::rings::RingMembership,
    center: AtomIndex,
) -> bool {
    (mol.incident_bonds(center).expect("live center"))
        .filter(|(id, _)| membership.bond_in_ring(*id))
        .count()
        >= 3
}

/// Whether a tetrahedral candidate at `center` could lie in a cage.
pub(super) fn may_be_caged(mol: Perceived<'_>, center: AtomIndex) -> bool {
    let membership = (mol.perception().rings())
        .map(|rings| rings.membership())
        .expect("prepared ring membership");
    in_three_ring_bonds(mol, membership, center)
}

/// Whether `a` and `b` are the bridgeheads of a cage whose rings forbid
/// inverting one of them alone; see [`cage_components`].
pub(super) fn cage_pair(mol: &Topology, a: AtomIndex, b: AtomIndex) -> bool {
    const LARGEST_RING: usize = 8;
    const LARGEST_FUSED_RING: usize = 4;
    let bonded = mol.bond_between(a, b).is_some();
    let longest = if bonded {
        LARGEST_FUSED_RING - 2
    } else {
        LARGEST_RING - 3
    };
    // Interior atoms of the simple paths from `a` to `b`.
    let mut paths: Vec<Vec<AtomIndex>> = Vec::new();
    let mut stack: Vec<(AtomIndex, Vec<AtomIndex>)> = vec![(a, Vec::new())];
    while let Some((atom, interior)) = stack.pop() {
        for (_, bond) in mol.incident_bonds(atom).expect("live atom") {
            if matches!(bond.order(), BondOrder::Zero | BondOrder::Dative) {
                continue;
            }
            let next = bond.other_atom(atom).expect("the bond joins the atom");
            if next == b {
                if !interior.is_empty() {
                    paths.push(interior.clone());
                }
            } else if next != a && !interior.contains(&next) && interior.len() < longest {
                let mut extended = interior.clone();
                extended.push(next);
                stack.push((next, extended));
            }
        }
    }
    let disjoint = |p: &[AtomIndex], q: &[AtomIndex]| p.iter().all(|atom| !q.contains(atom));
    if bonded {
        return paths
            .iter()
            .enumerate()
            .any(|(i, p)| paths[i + 1..].iter().any(|q| disjoint(p, q)));
    }
    let fits =
        |p: &[AtomIndex], q: &[AtomIndex]| p.len() + q.len() + 2 <= LARGEST_RING && disjoint(p, q);
    paths.iter().enumerate().any(|(i, p)| {
        paths[i + 1..]
            .iter()
            .enumerate()
            .any(|(j, q)| fits(p, q) && paths[i + j + 2..].iter().any(|r| fits(p, r) && fits(q, r)))
    })
}

struct Search<'a> {
    graph: &'a AnalysisGraph,
    sites: &'a [Site],
    active: &'a [bool],
    focus: usize,
    colors: Vec<usize>,
    classes: BTreeMap<usize, Vec<usize>>,
    mapping: Vec<usize>,
    used: Vec<bool>,
    priority: Vec<u8>,
    twins: Vec<usize>,
}

struct Frame {
    atom: usize,
    choices: Vec<usize>,
    next: usize,
}

impl<'a> Search<'a> {
    fn new(
        graph: &'a AnalysisGraph,
        sites: &'a [Site],
        active: &'a [bool],
        focus: usize,
        colors: Vec<usize>,
    ) -> Self {
        let mut classes = BTreeMap::<_, Vec<_>>::new();
        for (atom, &color) in colors.iter().enumerate() {
            classes.entry(color).or_default().push(atom);
        }
        let mut mapping = vec![UNMAPPED; colors.len()];
        let mut used = vec![false; colors.len()];
        for class in classes.values().filter(|class| class.len() == 1) {
            mapping[class[0]] = class[0];
            used[class[0]] = true;
        }
        let mut priority = vec![2; colors.len()];
        for (i, site) in sites.iter().enumerate().filter(|(i, _)| active[*i]) {
            for &atom in site.focus.iter().chain(site.carriers.iter().flatten()) {
                if atom != LONE_PAIR {
                    priority[atom] = priority[atom].min(u8::from(i != focus));
                }
            }
        }
        for &atom in &graph.anchors {
            priority[atom] = priority[atom].min(1);
        }
        // Swapping same-colored vertices with identical typed neighborhoods is
        // an automorphism. Exclude all stereo reference vertices: only then can
        // these swaps be composed with a solution without changing its parity.
        let twins = dense_ranks(
            &graph
                .adjacency
                .iter()
                .enumerate()
                .map(|(i, neighbors)| {
                    let mut neighbors = neighbors.clone();
                    neighbors.sort_unstable();
                    (colors[i], neighbors, (priority[i] < 2).then_some(i))
                })
                .collect::<Vec<_>>(),
        );
        Self {
            graph,
            sites,
            active,
            focus,
            colors,
            classes,
            mapping,
            used,
            priority,
            twins,
        }
    }

    fn stereo_matches(&self) -> bool {
        let mut groups = BTreeMap::new();
        let mut inverse_groups = BTreeMap::new();
        for (i, site) in self
            .sites
            .iter()
            .enumerate()
            .filter(|(i, _)| self.active[*i])
        {
            if !site.ready(&self.mapping) {
                continue;
            }
            if i == self.focus || site.fixed {
                if !site.mapped_focus_matches(site, &self.mapping)
                    || site.mapped_parity(site, &self.mapping) != Some(i == self.focus)
                {
                    return false;
                }
                if let Some((id, _)) = site.group {
                    if groups
                        .insert(id, (id, false))
                        .is_some_and(|v| v != (id, false))
                        || inverse_groups.insert(id, id).is_some_and(|v| v != id)
                    {
                        return false;
                    }
                }
            } else {
                let Some(target) = self.sites.iter().enumerate().find_map(|(j, target)| {
                    (self.active[j]
                        && !target.fixed
                        && site.mapped_focus_matches(target, &self.mapping))
                    .then_some(target)
                }) else {
                    return false;
                };
                let Some(parity) = site.mapped_parity(target, &self.mapping) else {
                    return false;
                };
                let unfixed = "a site that is not fixed has a parity";
                let delta = site.parity.expect(unfixed) ^ parity ^ target.parity.expect(unfixed);
                match (site.group, target.group) {
                    (None, None) if !delta => {}
                    (Some((source, kind)), Some((dest, target_kind))) if kind == target_kind => {
                        if groups
                            .insert(source, (dest, delta))
                            .is_some_and(|v| v != (dest, delta))
                            || inverse_groups
                                .insert(dest, source)
                                .is_some_and(|v| v != source)
                        {
                            return false;
                        }
                    }
                    _ => return false,
                }
            }
        }
        true
    }

    fn feasible(&self, atom: usize, target: usize) -> bool {
        let mut source_open = Vec::new();
        for &(neighbor, bond) in &self.graph.adjacency[atom] {
            if self.mapping[neighbor] == UNMAPPED {
                source_open.push((bond, self.colors[neighbor]));
            } else if !self.graph.adjacency[target].contains(&(self.mapping[neighbor], bond)) {
                return false;
            }
        }
        let mut target_open: Vec<_> = self.graph.adjacency[target]
            .iter()
            .filter(|(i, _)| !self.used[*i])
            .map(|&(i, bond)| (bond, self.colors[i]))
            .collect();
        source_open.sort_unstable();
        target_open.sort_unstable();
        source_open == target_open
    }

    fn frame(&self) -> Option<Frame> {
        let atom = (0..self.mapping.len())
            .filter(|&i| self.mapping[i] == UNMAPPED)
            .min_by_key(|&i| {
                (
                    self.priority[i],
                    self.classes[&self.colors[i]]
                        .iter()
                        .filter(|&&j| !self.used[j])
                        .count(),
                    std::cmp::Reverse(
                        self.graph.adjacency[i]
                            .iter()
                            .filter(|(j, _)| self.mapping[*j] != UNMAPPED)
                            .count(),
                    ),
                )
            })?;
        let mut seen = BTreeSet::new();
        Some(Frame {
            atom,
            // Unused target twins are interchangeable while fixing every
            // existing assignment, so retain one representative per class.
            choices: self.classes[&self.colors[atom]]
                .iter()
                .copied()
                .filter(|&target| !self.used[target] && seen.insert(self.twins[target]))
                .collect(),
            next: 0,
        })
    }

    fn reverses(mut self, work: &mut usize, limit: usize) -> Result<bool, ChemistryError> {
        if !self.stereo_matches() {
            return Ok(false);
        }
        let Some(first) = self.frame() else {
            return Ok(true);
        };
        let mut stack = vec![first];
        while let Some(frame) = stack.last_mut() {
            let atom = frame.atom;
            if self.mapping[atom] != UNMAPPED {
                self.used[self.mapping[atom]] = false;
                self.mapping[atom] = UNMAPPED;
            }
            let mut assigned = false;
            while frame.next < frame.choices.len() {
                let target = frame.choices[frame.next];
                frame.next += 1;
                if self.used[target] {
                    continue;
                }
                *work += 1;
                if *work > limit {
                    return Err(crate::stereo::cleanup::error::limit_exceeded(
                        LimitExceeded::new(Resource::SearchStates, limit, *work),
                    ));
                }
                if !self.feasible(atom, target) {
                    continue;
                }
                self.mapping[atom] = target;
                self.used[target] = true;
                if self.stereo_matches() {
                    assigned = true;
                    break;
                }
                self.mapping[atom] = UNMAPPED;
                self.used[target] = false;
            }
            if assigned {
                if let Some(next) = self.frame() {
                    stack.push(next);
                } else {
                    return Ok(true);
                }
            } else {
                stack.pop();
            }
        }
        Ok(false)
    }
}
