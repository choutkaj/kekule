//! Ring membership and deterministic ring-basis perception.
//!
//! Ring perception installs derived state and never changes represented
//! bond orders.
use crate::diagnostics::ChemistryError;
use crate::perception::Perception;
use crate::perception::PerceptionStep;
use kekule_core::diagnostics::{LimitExceeded, Resource};
use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};

use kekule_core::molecule::BondOrder;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::BondIndex;
use kekule_core::topology::Topology;

pub(crate) fn compute_ring_membership(mol: &Topology) -> RingMembership {
    let mut graph = vec![Vec::<(AtomIndex, BondIndex)>::new(); mol.atom_count()];
    let mut live_bonds = Vec::new();
    for (bond_id, bond) in mol.bonds() {
        if matches!(bond.order(), BondOrder::Zero | BondOrder::Dative) {
            continue;
        }
        graph[bond.a().index()].push((bond.b(), bond_id));
        graph[bond.b().index()].push((bond.a(), bond_id));
        live_bonds.push(bond_id);
    }

    let mut discovery = vec![None; mol.atom_count()];
    let mut low = vec![0usize; mol.atom_count()];
    let mut bridge = vec![false; mol.bond_count()];
    let mut time = 0usize;
    for atom_id in mol.atom_indices() {
        if discovery[atom_id.index()].is_none() {
            ring_dfs_iterative(
                atom_id,
                &graph,
                &mut discovery,
                &mut low,
                &mut bridge,
                &mut time,
            );
        }
    }

    let mut membership = RingMembership {
        atom_flags: vec![false; mol.atom_count()],
        bond_flags: vec![false; mol.bond_count()],
    };
    for bond_id in live_bonds {
        if !bridge[bond_id.index()] {
            let bond = mol.bond(bond_id).expect("live bond should be readable");
            membership.bond_flags[bond_id.index()] = true;
            membership.atom_flags[bond.a().index()] = true;
            membership.atom_flags[bond.b().index()] = true;
        }
    }
    membership
}

pub(crate) fn bond_in_ring_smaller_than(
    mol: &Topology,
    bond_id: BondIndex,
    ring_size: usize,
) -> bool {
    let Some(bond) = mol.bond(bond_id) else {
        return false;
    };
    if ring_size <= 1 || matches!(bond.order(), BondOrder::Zero | BondOrder::Dative) {
        return false;
    }
    let max_path_edges = ring_size - 2;
    let mut seen = vec![false; mol.atom_count()];
    let mut queue = VecDeque::from([(bond.a(), 0usize)]);
    seen[bond.a().index()] = true;
    while let Some((atom, depth)) = queue.pop_front() {
        if atom == bond.b() {
            return true;
        }
        if depth == max_path_edges {
            continue;
        }
        let Some(incident) = mol.incident_bonds(atom) else {
            continue;
        };
        for (next_bond, next) in incident
            .filter(|(_, edge)| !matches!(edge.order(), BondOrder::Zero | BondOrder::Dative))
            .map(|(next_bond, edge)| {
                (
                    next_bond,
                    edge.other_atom(atom).expect("the bond joins the atom"),
                )
            })
        {
            if next_bond == bond_id || seen.get(next.index()).copied().unwrap_or(true) {
                continue;
            }
            seen[next.index()] = true;
            queue.push_back((next, depth + 1));
        }
    }
    false
}

fn ring_dfs_iterative(
    start: AtomIndex,
    graph: &[Vec<(AtomIndex, BondIndex)>],
    discovery: &mut [Option<usize>],
    low: &mut [usize],
    bridge: &mut [bool],
    time: &mut usize,
) {
    struct Frame {
        atom: AtomIndex,
        parent_bond: Option<BondIndex>,
        next_edge: usize,
    }

    discovery[start.index()] = Some(*time);
    low[start.index()] = *time;
    *time += 1;
    let mut stack = vec![Frame {
        atom: start,
        parent_bond: None,
        next_edge: 0,
    }];
    while let Some(frame) = stack.last_mut() {
        if frame.next_edge >= graph[frame.atom.index()].len() {
            let finished = stack.pop().expect("bridge DFS frame should exist");
            if let (Some(parent), Some(parent_bond)) = (stack.last(), finished.parent_bond) {
                low[parent.atom.index()] = low[parent.atom.index()].min(low[finished.atom.index()]);
                if low[finished.atom.index()]
                    > discovery[parent.atom.index()].expect("parent atom is discovered")
                {
                    bridge[parent_bond.index()] = true;
                }
            }
            continue;
        }

        let atom = frame.atom;
        let parent_bond = frame.parent_bond;
        let (neighbor, bond_id) = graph[atom.index()][frame.next_edge];
        frame.next_edge += 1;
        if Some(bond_id) == parent_bond {
            continue;
        }
        if discovery[neighbor.index()].is_none() {
            discovery[neighbor.index()] = Some(*time);
            low[neighbor.index()] = *time;
            *time += 1;
            stack.push(Frame {
                atom: neighbor,
                parent_bond: Some(bond_id),
                next_edge: 0,
            });
        } else {
            low[atom.index()] =
                low[atom.index()].min(discovery[neighbor.index()].expect("neighbor discovered"));
        }
    }
}

/// The ring state [`perceive_rings`] derives and installs.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum RingPerceptionScope {
    /// Graph-theoretic cycle membership only, excluding zero and dative bonds.
    ///
    /// This linear-time traversal is independent of the model's selected
    /// rings, never consults the resource bounds, and cannot fail.
    Membership,
    /// Membership and the RDKit-like Figueras ring basis with symmetric
    /// alternatives. This is the default.
    #[default]
    Basis,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
/// What ring perception installs, and resource bounds for selecting a ring
/// basis.
///
/// Total work includes search workspace initialization, search visits,
/// candidate generation, recovery graph and path copies, repeated recovery
/// bond scans, and ring comparisons during pruning and symmetrization.
///
/// [`Default`] gives fixed bounds. The default perception profile, which
/// [`Perception::perceive`](crate::perception::Perception::perceive) installs,
/// uses [`Self::for_molecule`], whose bounds grow with the molecule.
pub struct RingPerceptionOptions {
    /// The ring state to install.
    pub scope: RingPerceptionScope,
    /// Maximum atom storage slots, including deleted atoms.
    pub max_atoms: usize,
    /// Maximum bond storage slots, including deleted bonds.
    pub max_bonds: usize,
    /// Maximum candidate cycles generated while selecting the basis.
    pub max_candidates: usize,
    /// Maximum breadth-first path expansions across all candidate searches.
    pub max_path_expansions: usize,
    /// Maximum equivalent shortest paths recorded across all candidate
    /// searches.
    pub max_equivalent_shortest_paths: usize,
    /// Maximum atoms in one candidate cycle.
    pub max_cycle_size: usize,
    /// Maximum total work, as itemized above.
    pub max_total_work: usize,
}

impl RingPerceptionOptions {
    /// The [`Default`] bound of [`Self::max_atoms`].
    pub const DEFAULT_MAX_ATOMS: usize = 1_000_000;
    /// The [`Default`] bound of [`Self::max_bonds`].
    pub const DEFAULT_MAX_BONDS: usize = 2_000_000;
    /// The [`Default`] bound of [`Self::max_candidates`].
    pub const DEFAULT_MAX_CANDIDATES: usize = 100_000;
    /// The [`Default`] bound of [`Self::max_path_expansions`].
    pub const DEFAULT_MAX_PATH_EXPANSIONS: usize = 2_000_000;
    /// The [`Default`] bound of [`Self::max_equivalent_shortest_paths`].
    pub const DEFAULT_MAX_EQUIVALENT_SHORTEST_PATHS: usize = 100_000;
    /// The [`Default`] bound of [`Self::max_cycle_size`].
    pub const DEFAULT_MAX_CYCLE_SIZE: usize = 4_096;
    /// The [`Default`] bound of [`Self::max_total_work`].
    pub const DEFAULT_MAX_TOTAL_WORK: usize = 5_000_000;
}

impl Default for RingPerceptionOptions {
    fn default() -> Self {
        Self {
            scope: RingPerceptionScope::Basis,
            max_atoms: Self::DEFAULT_MAX_ATOMS,
            max_bonds: Self::DEFAULT_MAX_BONDS,
            max_candidates: Self::DEFAULT_MAX_CANDIDATES,
            max_path_expansions: Self::DEFAULT_MAX_PATH_EXPANSIONS,
            max_equivalent_shortest_paths: Self::DEFAULT_MAX_EQUIVALENT_SHORTEST_PATHS,
            max_cycle_size: Self::DEFAULT_MAX_CYCLE_SIZE,
            max_total_work: Self::DEFAULT_MAX_TOTAL_WORK,
        }
    }
}

impl RingPerceptionOptions {
    /// Membership-only perception; see [`RingPerceptionScope::Membership`].
    pub fn membership_only() -> Self {
        Self {
            scope: RingPerceptionScope::Membership,
            ..Self::default()
        }
    }

    /// The bounds the default perception profile uses for a graph with
    /// `atoms` atom and `bonds` bond storage slots.
    pub(crate) fn for_graph(atoms: usize, bonds: usize) -> Self {
        let size = atoms.saturating_add(bonds);
        let default = Self::default();
        Self {
            scope: default.scope,
            max_atoms: default.max_atoms.max(atoms),
            max_bonds: default.max_bonds.max(bonds),
            max_candidates: default.max_candidates.max(size.saturating_mul(4)),
            max_path_expansions: default.max_path_expansions.max(size.saturating_mul(64)),
            max_equivalent_shortest_paths: default
                .max_equivalent_shortest_paths
                .max(size.saturating_mul(4)),
            max_cycle_size: default.max_cycle_size,
            max_total_work: default.max_total_work.max(size.saturating_mul(1_000)),
        }
    }

    /// The bounds the default perception profile uses for `molecule`.
    ///
    /// These are the [`Default`] bounds, raised so that every size and work
    /// bound grows linearly with its atom and bond storage slots: no
    /// molecule is too large to perceive, and the bounds stop only searches
    /// that grow faster than the molecule. The maximum cycle size is a
    /// chemistry bound and is kept. Explicitly supplied options are always
    /// absolute.
    pub fn for_molecule(molecule: &Topology) -> Self {
        Self::for_graph(molecule.atom_count(), molecule.bond_count())
    }
}

/// Installs ring perception: cycle membership and, unless `options` selects
/// [`RingPerceptionScope::Membership`], the RDKit-like Figueras rings and
/// symmetric alternatives. Read the result through the molecule's
/// [`Perception::rings`](crate::perception::Perception::rings) section.
///
/// Cycle membership is a linear-time traversal, independent of the selected
/// rings. Incomplete candidate searches use deterministic depth-first cycles.
/// This selected-ring model does not promise a mathematical minimum or
/// full-rank cycle basis. Zero and dative bonds are excluded throughout.
///
/// The bounds in `options` limit every search phase and ring comparison; pass
/// [`RingPerceptionOptions::for_molecule`] for the default profile's bounds,
/// which grow with the molecule. Successful perception preserves valence and
/// clears aromaticity and dependent stereo; membership-only perception also
/// clears the ring set. Failure leaves `perception` unchanged, and bound
/// failures never store partial state.
///
/// # Errors
///
/// A [`ChemistryError`] of step [`Rings`](PerceptionStep::Rings):
/// [`ChemistryErrorKind::TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
/// when `perception` was computed for another topology layout. Otherwise only
/// basis perception fails:
/// [`ChemistryErrorKind::Limit`](crate::diagnostics::ChemistryErrorKind::Limit)
/// when a bound of `options` is exceeded, and
/// [`ChemistryErrorKind::IncompleteRingCoverage`](crate::diagnostics::ChemistryErrorKind::IncompleteRingCoverage)
/// when even the fallback basis leaves a cyclic bond uncovered.
pub fn perceive_rings(
    mol: &Topology,
    perception: &mut Perception,
    options: &RingPerceptionOptions,
) -> Result<(), ChemistryError> {
    let options = *options;
    perception.check_fits(mol, PerceptionStep::Rings)?;
    perceive_rings_unchecked(mol, perception, options)
}

/// [`perceive_rings`] for a `perception` known to fit `mol`.
pub(crate) fn perceive_rings_unchecked(
    mol: &Topology,
    perception: &mut Perception,
    options: RingPerceptionOptions,
) -> Result<(), ChemistryError> {
    if options.scope == RingPerceptionScope::Membership {
        let membership = compute_ring_membership(mol);
        perception.install_ring_membership(membership);
        return Ok(());
    }
    let mut tracker = RingWorkTracker::new(options, mol.atom_count(), mol.bond_count())?;
    let membership = compute_ring_membership(mol);
    let (mut rings, mut extras) = figueras_sssr_candidates(mol, &membership, &mut tracker)?;
    if !uncovered_ring_bonds(mol, &membership, &rings).is_empty() {
        // RDKit can exceptionally omit a cyclic bond even after reaching its
        // candidate count. Keep true cycle membership and the installed ring
        // coverage invariant rather than copying that target defect.
        tracker.used_fallback = true;
        rings = depth_first_ring_basis(mol, &mut tracker)?;
        extras.clear();
        let uncovered_bonds = uncovered_ring_bonds(mol, &membership, &rings);
        if !uncovered_bonds.is_empty() {
            return Err(crate::perception::error::incomplete_ring_coverage(
                uncovered_bonds,
            ));
        }
    }
    let rings = symmetrize_ring_set(rings, extras, mol.bond_count(), &mut tracker)?;
    let rings = RingSet::from_rings(rings);
    perception.install_ring_basis(
        membership,
        if tracker.used_fallback {
            RingBasisState::with_depth_first_fallback(rings)
        } else {
            RingBasisState::new(rings)
        },
    );
    Ok(())
}

struct ActiveRingGraph {
    adjacency: Vec<Vec<(AtomIndex, BondIndex)>>,
    active_bonds: Vec<bool>,
    atom_degrees: Vec<usize>,
    /// Bonds on at least one cycle. Smallest-ring searches traverse only these:
    /// every cycle through a root lies within the root's biconnected component,
    /// so bridges never contribute, while degrees keep the full active graph.
    ring_bonds: Vec<bool>,
}

impl ActiveRingGraph {
    fn new(mol: &Topology) -> Self {
        Self::with_ring_bonds(mol, &compute_ring_membership(mol))
    }

    fn with_ring_bonds(mol: &Topology, membership: &RingMembership) -> Self {
        let mut adjacency = vec![Vec::new(); mol.atom_count()];
        let mut active_bonds = vec![false; mol.bond_count()];
        let mut atom_degrees = vec![0usize; mol.atom_count()];
        for (bond_id, bond) in mol.bonds() {
            if matches!(bond.order(), BondOrder::Zero | BondOrder::Dative) {
                continue;
            }
            adjacency[bond.a().index()].push((bond.b(), bond_id));
            adjacency[bond.b().index()].push((bond.a(), bond_id));
            active_bonds[bond_id.index()] = true;
            atom_degrees[bond.a().index()] += 1;
            atom_degrees[bond.b().index()] += 1;
        }
        Self {
            adjacency,
            active_bonds,
            atom_degrees,
            ring_bonds: membership.bond_flags.clone(),
        }
    }

    fn active_neighbors(
        &self,
        atom: AtomIndex,
    ) -> impl Iterator<Item = (AtomIndex, BondIndex)> + '_ {
        self.adjacency[atom.index()]
            .iter()
            .copied()
            .filter(|(_, bond)| self.active_bonds[bond.index()])
    }

    /// Active neighbors across ring bonds, in adjacency order.
    fn active_ring_neighbors(
        &self,
        atom: AtomIndex,
    ) -> impl Iterator<Item = (AtomIndex, BondIndex)> + '_ {
        self.active_neighbors(atom)
            .filter(|(_, bond)| self.ring_bonds[bond.index()])
    }

    fn trim_atom(&mut self, atom: AtomIndex, changed: &mut VecDeque<AtomIndex>) {
        for index in 0..self.adjacency[atom.index()].len() {
            let (other, bond) = self.adjacency[atom.index()][index];
            if !self.active_bonds[bond.index()] {
                continue;
            }
            if self.atom_degrees[other.index()] <= 2 {
                changed.push_back(other);
            }
            self.deactivate(bond, atom, other);
        }
    }

    /// Deactivates the active bonds of `atom` without trimming further atoms,
    /// recording each so that [`Self::restore`] can undo it.
    fn trim_atom_undoably(
        &mut self,
        atom: AtomIndex,
        trimmed: &mut Vec<(BondIndex, AtomIndex, AtomIndex)>,
    ) {
        for index in 0..self.adjacency[atom.index()].len() {
            let (other, bond) = self.adjacency[atom.index()][index];
            if self.active_bonds[bond.index()] {
                self.deactivate(bond, atom, other);
                trimmed.push((bond, atom, other));
            }
        }
    }

    /// Reactivates the bonds that [`Self::trim_atom_undoably`] recorded.
    fn restore(&mut self, trimmed: &mut Vec<(BondIndex, AtomIndex, AtomIndex)>) {
        for (bond, atom, other) in trimmed.drain(..).rev() {
            self.active_bonds[bond.index()] = true;
            self.atom_degrees[atom.index()] += 1;
            self.atom_degrees[other.index()] += 1;
        }
    }

    fn deactivate(&mut self, bond: BondIndex, atom: AtomIndex, other: AtomIndex) {
        self.active_bonds[bond.index()] = false;
        self.atom_degrees[other.index()] = self.atom_degrees[other.index()].saturating_sub(1);
        self.atom_degrees[atom.index()] = self.atom_degrees[atom.index()].saturating_sub(1);
    }
}

fn figueras_sssr_candidates(
    mol: &Topology,
    membership: &RingMembership,
    tracker: &mut RingWorkTracker,
) -> Result<(Vec<Ring>, Vec<Ring>), ChemistryError> {
    let mut graph = ActiveRingGraph::with_ring_bonds(mol, membership);
    let fragments = active_fragments(mol, &graph);
    let mut seen_invariants = BTreeSet::<Vec<AtomIndex>>::new();
    let mut all_sssr = Vec::new();
    let mut all_extras = Vec::new();
    let mut discovered = RingMembership {
        atom_flags: vec![false; mol.atom_count()],
        bond_flags: vec![false; mol.bond_count()],
    };

    for fragment in fragments {
        if fragment.len() < 3 {
            continue;
        }
        let active_degree_sum = fragment
            .iter()
            .map(|atom| graph.atom_degrees[atom.index()])
            .sum::<usize>();
        let expected = (active_degree_sum / 2 + 1).saturating_sub(fragment.len());
        if expected == 0 {
            continue;
        }

        let mut changed = fragment
            .iter()
            .copied()
            .filter(|atom| graph.atom_degrees[atom.index()] < 2)
            .collect::<VecDeque<_>>();
        let mut done = vec![false; mol.atom_count()];
        let mut atoms_done = 0usize;
        let mut fragment_candidates = Vec::<Ring>::new();

        while atoms_done <= fragment.len().saturating_sub(3) {
            while let Some(atom) = changed.pop_front() {
                if done[atom.index()] {
                    continue;
                }
                done[atom.index()] = true;
                atoms_done += 1;
                graph.trim_atom(atom, &mut changed);
            }

            let d2_nodes = pick_degree_two_nodes(&fragment, &graph);
            if !d2_nodes.is_empty() {
                find_rings_from_degree_two_nodes(
                    &d2_nodes,
                    &mut graph,
                    &mut fragment_candidates,
                    &mut seen_invariants,
                    &mut discovered,
                    tracker,
                )?;
                for atom in d2_nodes {
                    if !done[atom.index()] {
                        done[atom.index()] = true;
                        atoms_done += 1;
                    }
                    graph.trim_atom(atom, &mut changed);
                }
            } else if atoms_done <= fragment.len().saturating_sub(3) {
                let Some(root) = fragment
                    .iter()
                    .copied()
                    .find(|atom| graph.atom_degrees[atom.index()] == 3)
                else {
                    break;
                };
                find_rings_from_degree_three_node(
                    root,
                    &graph,
                    &mut fragment_candidates,
                    &mut seen_invariants,
                    tracker,
                )?;
                if !done[root.index()] {
                    done[root.index()] = true;
                    atoms_done += 1;
                }
                graph.trim_atom(root, &mut changed);
            }
        }

        if fragment_candidates.len() < expected {
            recover_connecting_cycles(
                mol,
                &fragment,
                &mut fragment_candidates,
                &mut seen_invariants,
                &mut discovered,
                tracker,
            )?;
            if fragment_candidates.len() < expected {
                // RDKit falls back for the whole graph when Figueras cannot
                // reach the fragment's cyclomatic count. Preserve that model
                // choice instead of substituting a different shortest basis.
                tracker.used_fallback = true;
                return Ok((depth_first_ring_basis(mol, tracker)?, Vec::new()));
            }
        }
        let (kept, extras) = if fragment_candidates.len() > expected {
            remove_extra_rings(fragment_candidates, mol.bond_count(), tracker)?
        } else {
            (fragment_candidates, Vec::new())
        };
        all_sssr.extend(kept);
        all_extras.extend(extras);
    }

    // Candidate search uses the full active graph like RDKit. True membership
    // remains authoritative for the caller's final coverage validation.
    debug_assert!(all_sssr
        .iter()
        .flat_map(|ring| &ring.bonds)
        .all(|bond| membership.bond_in_ring(*bond)));
    Ok((all_sssr, all_extras))
}

fn active_fragments(mol: &Topology, graph: &ActiveRingGraph) -> Vec<Vec<AtomIndex>> {
    let mut seen = vec![false; mol.atom_count()];
    let mut fragments = Vec::new();
    for start in mol.atom_indices() {
        if seen[start.index()] {
            continue;
        }
        seen[start.index()] = true;
        let mut stack = vec![start];
        let mut fragment = Vec::new();
        while let Some(atom) = stack.pop() {
            fragment.push(atom);
            for (neighbor, _) in graph.active_neighbors(atom) {
                if !seen[neighbor.index()] {
                    seen[neighbor.index()] = true;
                    stack.push(neighbor);
                }
            }
        }
        fragment.sort();
        fragments.push(fragment);
    }
    fragments
}

fn pick_degree_two_nodes(fragment: &[AtomIndex], graph: &ActiveRingGraph) -> Vec<AtomIndex> {
    let mut forbidden = vec![false; graph.atom_degrees.len()];
    let mut roots = Vec::new();
    for root in fragment.iter().copied() {
        if graph.atom_degrees[root.index()] != 2 || forbidden[root.index()] {
            continue;
        }
        roots.push(root);
        forbidden[root.index()] = true;
        let mut stack = vec![root];
        while let Some(atom) = stack.pop() {
            for (neighbor, _) in graph.active_neighbors(atom) {
                if !forbidden[neighbor.index()] && graph.atom_degrees[neighbor.index()] == 2 {
                    forbidden[neighbor.index()] = true;
                    stack.push(neighbor);
                }
            }
        }
    }
    roots
}

fn find_rings_from_degree_two_nodes(
    roots: &[AtomIndex],
    graph: &mut ActiveRingGraph,
    candidates: &mut Vec<Ring>,
    seen_invariants: &mut BTreeSet<Vec<AtomIndex>>,
    discovered: &mut RingMembership,
    tracker: &mut RingWorkTracker,
) -> Result<(), ChemistryError> {
    let mut duplicate_roots = BTreeMap::<Vec<AtomIndex>, Vec<AtomIndex>>::new();
    let mut duplicate_map = BTreeMap::<AtomIndex, Vec<AtomIndex>>::new();

    for root in roots {
        let atom_rings = smallest_rings_bfs(*root, graph, &BTreeSet::new(), tracker)?;
        for atoms in &atom_rings {
            let invariant = ring_invariant(atoms);
            let prior_roots = duplicate_roots.entry(invariant.clone()).or_default();
            if seen_invariants.insert(invariant) {
                let ring = atom_ring_to_ring(atoms, graph, tracker)?;
                mark_discovered_ring(&ring, discovered);
                candidates.push(ring);
            } else {
                for other in prior_roots.iter().copied() {
                    duplicate_map.entry(*root).or_default().push(other);
                    duplicate_map.entry(other).or_default().push(*root);
                }
            }
            prior_roots.push(*root);
        }
        if atom_rings.is_empty() {
            let mut changed = VecDeque::from([*root]);
            while let Some(atom) = changed.pop_front() {
                graph.trim_atom(atom, &mut changed);
            }
        }
    }

    recover_duplicate_degree_two_candidates(
        graph,
        &duplicate_roots,
        &duplicate_map,
        candidates,
        seen_invariants,
        tracker,
    )
}

fn recover_duplicate_degree_two_candidates(
    graph: &mut ActiveRingGraph,
    duplicate_roots: &BTreeMap<Vec<AtomIndex>, Vec<AtomIndex>>,
    duplicate_map: &BTreeMap<AtomIndex, Vec<AtomIndex>>,
    candidates: &mut Vec<Ring>,
    seen_invariants: &mut BTreeSet<Vec<AtomIndex>>,
    tracker: &mut RingWorkTracker,
) -> Result<(), ChemistryError> {
    for roots in duplicate_roots.values() {
        if roots.len() <= 1 {
            continue;
        }
        let mut recovered = Vec::<Vec<AtomIndex>>::new();
        let mut minimum_size = usize::MAX;
        let mut trimmed = Vec::new();
        for root in roots {
            // Search from each root without the roots that found the same
            // ring, then restore them for the next root.
            let duplicates = duplicate_map.get(root).map_or(&[][..], Vec::as_slice);
            tracker.add_work(
                duplicates
                    .iter()
                    .map(|duplicate| graph.adjacency[duplicate.index()].len())
                    .sum(),
            )?;
            for duplicate in duplicates {
                graph.trim_atom_undoably(*duplicate, &mut trimmed);
            }
            let atom_rings = smallest_rings_bfs(*root, graph, &BTreeSet::new(), tracker);
            graph.restore(&mut trimmed);
            for atoms in atom_rings? {
                minimum_size = minimum_size.min(atoms.len());
                recovered.push(atoms);
            }
        }
        for atoms in recovered
            .into_iter()
            .filter(|atoms| atoms.len() == minimum_size)
        {
            if seen_invariants.insert(ring_invariant(&atoms)) {
                candidates.push(atom_ring_to_ring(&atoms, graph, tracker)?);
            }
        }
    }
    Ok(())
}

fn find_rings_from_degree_three_node(
    root: AtomIndex,
    graph: &ActiveRingGraph,
    candidates: &mut Vec<Ring>,
    seen_invariants: &mut BTreeSet<Vec<AtomIndex>>,
    tracker: &mut RingWorkTracker,
) -> Result<(), ChemistryError> {
    let smallest = smallest_rings_bfs(root, graph, &BTreeSet::new(), tracker)?;
    store_unique_atom_rings(&smallest, graph, candidates, seen_invariants, tracker)?;
    if smallest.len() >= 3 {
        return Ok(());
    }
    let neighbors = graph
        .active_neighbors(root)
        .map(|(atom, _)| atom)
        .take(3)
        .collect::<Vec<_>>();
    if neighbors.len() < 3 {
        return Ok(());
    }

    if smallest.len() == 2 {
        if let Some(common) = neighbors
            .iter()
            .copied()
            .find(|neighbor| smallest[0].contains(neighbor) && smallest[1].contains(neighbor))
        {
            let forbidden = BTreeSet::from([common]);
            let rings = smallest_rings_bfs(root, graph, &forbidden, tracker)?;
            store_unique_atom_rings(&rings, graph, candidates, seen_invariants, tracker)?;
        }
    } else if smallest.len() == 1 {
        let absent = neighbors
            .iter()
            .copied()
            .filter(|neighbor| !smallest[0].contains(neighbor))
            .collect::<Vec<_>>();
        if absent.len() == 1 {
            let included = neighbors
                .iter()
                .copied()
                .filter(|neighbor| *neighbor != absent[0])
                .collect::<Vec<_>>();
            for forbidden_neighbor in included.into_iter().rev() {
                let forbidden = BTreeSet::from([forbidden_neighbor]);
                let rings = smallest_rings_bfs(root, graph, &forbidden, tracker)?;
                store_unique_atom_rings(&rings, graph, candidates, seen_invariants, tracker)?;
            }
        }
    }
    Ok(())
}

fn store_unique_atom_rings(
    rings: &[Vec<AtomIndex>],
    graph: &ActiveRingGraph,
    candidates: &mut Vec<Ring>,
    seen_invariants: &mut BTreeSet<Vec<AtomIndex>>,
    tracker: &mut RingWorkTracker,
) -> Result<(), ChemistryError> {
    for atoms in rings {
        if seen_invariants.insert(ring_invariant(atoms)) {
            candidates.push(atom_ring_to_ring(atoms, graph, tracker)?);
        }
    }
    Ok(())
}

fn smallest_rings_bfs(
    root: AtomIndex,
    graph: &ActiveRingGraph,
    forbidden: &BTreeSet<AtomIndex>,
    tracker: &mut RingWorkTracker,
) -> Result<Vec<Vec<AtomIndex>>, ChemistryError> {
    const WHITE: u8 = 0;
    const GRAY: u8 = 1;
    const BLACK: u8 = 2;
    // The workspace holds only reached atoms, so a search costs what it
    // visits rather than the size of the molecule.
    let mut colors = HashMap::<AtomIndex, u8>::with_capacity(forbidden.len() + 16);
    tracker.add_work(forbidden.len())?;
    for atom in forbidden {
        colors.insert(*atom, BLACK);
    }
    let mut parents = HashMap::<AtomIndex, AtomIndex>::new();
    let mut depths = HashMap::<AtomIndex, usize>::new();
    let color =
        |colors: &HashMap<AtomIndex, u8>, atom: AtomIndex| *colors.get(&atom).unwrap_or(&WHITE);
    let mut queue = VecDeque::from([root]);
    let mut rings = Vec::new();
    let mut current_size = usize::MAX;
    while let Some(current) = queue.pop_front() {
        colors.insert(current, BLACK);
        let depth = depths.get(&current).copied().unwrap_or(0).saturating_add(1);
        if depth > current_size {
            break;
        }
        for (neighbor, _) in graph.active_ring_neighbors(current) {
            tracker.record_path_expansion()?;
            if color(&colors, neighbor) == BLACK || parents.get(&current) == Some(&neighbor) {
                continue;
            }
            if color(&colors, neighbor) == WHITE {
                tracker.add_work(1)?;
                parents.insert(neighbor, current);
                colors.insert(neighbor, GRAY);
                depths.insert(neighbor, depth);
                queue.push_back(neighbor);
                continue;
            }

            let mut ring = vec![neighbor];
            let mut parent = parents.get(&neighbor).copied();
            while let Some(atom) = parent {
                if atom == root {
                    break;
                }
                ring.push(atom);
                parent = parents.get(&atom).copied();
            }
            ring.insert(0, current);
            parent = parents.get(&current).copied();
            while let Some(atom) = parent {
                if ring.contains(&atom) {
                    ring.clear();
                    break;
                }
                ring.insert(0, atom);
                parent = parents.get(&atom).copied();
            }
            if ring.len() > 1 {
                if ring.len() <= current_size {
                    tracker.check(
                        Resource::RingSize,
                        ring.len(),
                        tracker.options.max_cycle_size,
                    )?;
                    tracker.record_shortest_path()?;
                    current_size = ring.len();
                    rings.push(ring);
                } else {
                    return Ok(rings);
                }
            }
        }
    }
    Ok(rings)
}

fn ring_invariant(atoms: &[AtomIndex]) -> Vec<AtomIndex> {
    let mut invariant = atoms.to_vec();
    invariant.sort();
    invariant.dedup();
    invariant
}

fn atom_ring_to_ring(
    atoms: &[AtomIndex],
    graph: &ActiveRingGraph,
    tracker: &mut RingWorkTracker,
) -> Result<Ring, ChemistryError> {
    let mut bonds = Vec::with_capacity(atoms.len());
    for index in 0..atoms.len() {
        let left = atoms[index];
        let right = atoms[(index + 1) % atoms.len()];
        let bond = graph.adjacency[left.index()]
            .iter()
            .find_map(|(neighbor, bond)| (*neighbor == right).then_some(*bond))
            .expect("BFS ring edges must exist in the molecular graph");
        bonds.push(bond);
    }
    bonds.sort();
    tracker.record_candidate()?;
    Ok(Ring {
        atoms: atoms.to_vec(),
        bonds,
    })
}

fn remove_extra_rings(
    mut rings: Vec<Ring>,
    bond_slots: usize,
    tracker: &mut RingWorkTracker,
) -> Result<(Vec<Ring>, Vec<Ring>), ChemistryError> {
    rings.sort_by_key(|ring| ring.bonds.len());
    let mut available = vec![true; rings.len()];
    let mut keep = vec![false; rings.len()];
    let mut union = vec![false; bond_slots];

    for index in 0..rings.len() {
        tracker.add_work(rings[index].bonds.len())?;
        if ring_is_subset_of(&rings[index], &union) {
            available[index] = false;
        }
        if !available[index] {
            continue;
        }
        add_ring_to_union(&rings[index], &mut union);
        keep[index] = true;
        let mut consider = BTreeSet::new();
        for other in index + 1..rings.len() {
            tracker.add_work(1)?;
            if available[other] && rings[other].bonds.len() == rings[index].bonds.len() {
                consider.insert(other);
            }
        }
        while !consider.is_empty() {
            let mut best = None;
            let mut best_overlap = None;
            for other in consider.iter().copied() {
                tracker.add_work(rings[other].bonds.len())?;
                let overlap = rings[other]
                    .bonds
                    .iter()
                    .filter(|bond| union[bond.index()])
                    .count();
                if best_overlap.is_none_or(|current| overlap > current) {
                    best = Some(other);
                    best_overlap = Some(overlap);
                }
            }
            let best = best.expect("nonempty candidate set has a best overlap");
            consider.remove(&best);
            if ring_is_subset_of(&rings[best], &union) {
                available[best] = false;
            } else {
                keep[best] = true;
                available[best] = false;
                add_ring_to_union(&rings[best], &mut union);
            }
        }
    }

    let mut kept = Vec::new();
    let mut extras = Vec::new();
    for (index, ring) in rings.into_iter().enumerate() {
        if keep[index] {
            kept.push(ring);
        } else {
            extras.push(ring);
        }
    }
    Ok((kept, extras))
}

fn ring_is_subset_of(ring: &Ring, union: &[bool]) -> bool {
    ring.bonds.iter().all(|bond| union[bond.index()])
}

fn add_ring_to_union(ring: &Ring, union: &mut [bool]) {
    for bond in &ring.bonds {
        union[bond.index()] = true;
    }
}

fn mark_discovered_ring(ring: &Ring, membership: &mut RingMembership) {
    for atom in &ring.atoms {
        membership.atom_flags[atom.index()] = true;
    }
    for bond in &ring.bonds {
        membership.bond_flags[bond.index()] = true;
    }
}

fn recover_connecting_cycles(
    mol: &Topology,
    fragment: &[AtomIndex],
    rings: &mut Vec<Ring>,
    invariants: &mut BTreeSet<Vec<AtomIndex>>,
    discovered: &mut RingMembership,
    tracker: &mut RingWorkTracker,
) -> Result<(), ChemistryError> {
    let graph = ActiveRingGraph::new(mol);
    let fragment_atoms = fragment.iter().copied().collect::<BTreeSet<_>>();
    let mut dead = vec![false; mol.bond_count()];
    loop {
        tracker.add_work(mol.bond_count())?;
        let candidate = mol.bonds().find(|(id, bond)| {
            graph.active_bonds[id.index()]
                && fragment_atoms.contains(&bond.a())
                && !dead[id.index()]
                && !discovered.bond_in_ring(*id)
                && discovered.atom_in_ring(bond.a())
                && discovered.atom_in_ring(bond.b())
        });
        let Some((bond_id, bond)) = candidate else {
            return Ok(());
        };
        let mut queue = VecDeque::from([vec![bond.a()]]);
        let mut recovered = None;
        'search: while let Some(path) = queue.pop_front() {
            let current = *path.last().expect("search path is nonempty");
            for (neighbor, _) in graph.active_neighbors(current) {
                tracker.record_path_expansion()?;
                if neighbor == bond.b() {
                    if current == bond.a() {
                        continue;
                    }
                    let mut atoms = path.clone();
                    atoms.push(neighbor);
                    if invariants.contains(&ring_invariant(&atoms)) {
                        continue;
                    }
                    tracker.check(
                        Resource::RingSize,
                        atoms.len(),
                        tracker.options.max_cycle_size,
                    )?;
                    tracker.record_shortest_path()?;
                    recovered = Some(atom_ring_to_ring(&atoms, &graph, tracker)?);
                    break 'search;
                }
                if discovered.atom_in_ring(neighbor) && !path.contains(&neighbor) {
                    tracker.check(
                        Resource::RingSize,
                        path.len() + 1,
                        tracker.options.max_cycle_size,
                    )?;
                    // Bound copied path storage as well as adjacency visits.
                    tracker.add_work(path.len() + 1)?;
                    let mut next = path.clone();
                    next.push(neighbor);
                    queue.push_back(next);
                }
            }
        }
        if let Some(ring) = recovered {
            invariants.insert(ring_invariant(&ring.atoms));
            mark_discovered_ring(&ring, discovered);
            rings.push(ring);
        } else {
            dead[bond_id.index()] = true;
        }
    }
}

fn depth_first_ring_basis(
    mol: &Topology,
    tracker: &mut RingWorkTracker,
) -> Result<Vec<Ring>, ChemistryError> {
    struct Frame {
        atom: AtomIndex,
        parent: Option<AtomIndex>,
        next_edge: usize,
    }
    let graph = ActiveRingGraph::new(mol);
    let mut colors = vec![0; mol.atom_count()];
    let mut positions = vec![0; mol.atom_count()];
    let mut rings = Vec::new();
    let mut stack = Vec::<Frame>::new();
    for root in mol.atom_indices() {
        if colors[root.index()] != 0 {
            continue;
        }
        if graph.atom_degrees[root.index()] < 2 {
            colors[root.index()] = 2;
            continue;
        }
        colors[root.index()] = 1;
        positions[root.index()] = 0;
        stack.push(Frame {
            atom: root,
            parent: None,
            next_edge: 0,
        });
        while let Some(frame) = stack.last_mut() {
            if frame.next_edge == graph.adjacency[frame.atom.index()].len() {
                colors[frame.atom.index()] = 2;
                stack.pop();
                continue;
            }
            let atom = frame.atom;
            let parent = frame.parent;
            let (neighbor, _) = graph.adjacency[atom.index()][frame.next_edge];
            frame.next_edge += 1;
            tracker.record_path_expansion()?;
            if colors[neighbor.index()] == 0 {
                if graph.atom_degrees[neighbor.index()] < 2 {
                    colors[neighbor.index()] = 2;
                    continue;
                }
                colors[neighbor.index()] = 1;
                positions[neighbor.index()] = stack.len();
                stack.push(Frame {
                    atom: neighbor,
                    parent: Some(atom),
                    next_edge: 0,
                });
            } else if colors[neighbor.index()] == 1 && parent != Some(neighbor) {
                let atoms = stack[positions[neighbor.index()]..]
                    .iter()
                    .rev()
                    .map(|frame| frame.atom)
                    .collect::<Vec<_>>();
                tracker.check(
                    Resource::RingSize,
                    atoms.len(),
                    tracker.options.max_cycle_size,
                )?;
                tracker.add_work(atoms.len())?;
                rings.push(atom_ring_to_ring(&atoms, &graph, tracker)?);
            }
        }
    }
    Ok(rings)
}

fn uncovered_ring_bonds(
    mol: &Topology,
    membership: &RingMembership,
    rings: &[Ring],
) -> Vec<BondIndex> {
    let covered = rings
        .iter()
        .flat_map(|ring| ring.bonds.iter().copied())
        .collect::<BTreeSet<_>>();
    mol.bond_indices()
        .filter(|bond| membership.bond_in_ring(*bond) && !covered.contains(bond))
        .collect()
}

struct RingWorkTracker {
    used_fallback: bool,
    options: RingPerceptionOptions,
    candidate_cycles: usize,
    equivalent_shortest_paths: usize,
    path_expansions: usize,
    total_work: usize,
}

impl RingWorkTracker {
    fn new(
        options: RingPerceptionOptions,
        atom_count: usize,
        bond_count: usize,
    ) -> Result<Self, ChemistryError> {
        let total_work = atom_count.saturating_add(bond_count);
        let tracker = Self {
            used_fallback: false,
            options,
            candidate_cycles: 0,
            equivalent_shortest_paths: 0,
            path_expansions: 0,
            total_work,
        };
        tracker.check(Resource::Atoms, atom_count, options.max_atoms)?;
        tracker.check(Resource::Bonds, bond_count, options.max_bonds)?;
        tracker.check(Resource::Work, total_work, options.max_total_work)?;
        Ok(tracker)
    }

    fn check(
        &self,
        resource: Resource,
        observed: usize,
        limit: usize,
    ) -> Result<(), ChemistryError> {
        LimitExceeded::check(resource, limit, observed)
            .map_err(|limit| PerceptionStep::Rings.limit(limit))
    }

    fn add_work(&mut self, amount: usize) -> Result<(), ChemistryError> {
        self.total_work = self.total_work.saturating_add(amount);
        self.check(Resource::Work, self.total_work, self.options.max_total_work)
    }

    fn record_path_expansion(&mut self) -> Result<(), ChemistryError> {
        self.path_expansions = self.path_expansions.saturating_add(1);
        self.check(
            Resource::PathExpansions,
            self.path_expansions,
            self.options.max_path_expansions,
        )?;
        self.add_work(1)
    }

    fn record_shortest_path(&mut self) -> Result<(), ChemistryError> {
        self.equivalent_shortest_paths = self.equivalent_shortest_paths.saturating_add(1);
        self.check(
            Resource::ShortestPaths,
            self.equivalent_shortest_paths,
            self.options.max_equivalent_shortest_paths,
        )?;
        self.add_work(1)
    }

    fn record_candidate(&mut self) -> Result<(), ChemistryError> {
        self.candidate_cycles = self.candidate_cycles.saturating_add(1);
        self.check(
            Resource::CandidateCycles,
            self.candidate_cycles,
            self.options.max_candidates,
        )?;
        self.add_work(1)
    }
}

fn sssr_bond_counts(sssr: &[Ring], bond_slots: usize) -> Vec<usize> {
    let mut bond_counts = vec![0usize; bond_slots];
    for ring in sssr {
        for bond in &ring.bonds {
            bond_counts[bond.index()] = bond_counts[bond.index()].saturating_add(1);
        }
    }
    bond_counts
}

fn symmetrize_ring_set(
    mut rings: Vec<Ring>,
    extras: Vec<Ring>,
    bond_slots: usize,
    tracker: &mut RingWorkTracker,
) -> Result<Vec<Ring>, ChemistryError> {
    let basis_len = rings.len();
    let bond_counts = sssr_bond_counts(&rings, bond_slots);
    let mut selected_bonds = rings
        .iter()
        .map(|ring| ring.bonds.clone())
        .collect::<BTreeSet<_>>();
    for extra in extras {
        // Only the original SSSR can witness a replacement. Previously added
        // symmetric rings must not recursively justify further additions.
        for ring in &rings[..basis_len] {
            tracker.add_work(1)?;
            if ring.bonds.len() != extra.bonds.len() {
                continue;
            }
            tracker.add_work(ring.bonds.len().saturating_mul(extra.bonds.len()))?;
            if can_replace_one_sssr_ring(&extra, ring, &bond_counts) {
                if selected_bonds.insert(extra.bonds.clone()) {
                    rings.push(extra);
                }
                break;
            }
        }
    }
    Ok(rings)
}

fn can_replace_one_sssr_ring(extra: &Ring, ring: &Ring, bond_counts: &[usize]) -> bool {
    if ring.bonds.len() != extra.bonds.len() {
        return false;
    }
    let mut shares_bond = false;
    for bond in &ring.bonds {
        let included = extra.bonds.contains(bond);
        shares_bond |= included;
        if bond_counts[bond.index()] == 1 && !included {
            return false;
        }
    }
    shares_bond
}

pub(crate) fn ordered_atom_pair(a: AtomIndex, b: AtomIndex) -> (AtomIndex, AtomIndex) {
    if a <= b {
        (a, b)
    } else {
        (b, a)
    }
}

/// The ring-set selection of
/// [`PerceptionOptions::rings`](crate::perception::PerceptionOptions::rings).
///
/// Whether the selection fell back to depth-first cycles is recorded
/// in the result, by [`RingBasisState::used_depth_first_fallback`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum RingBasisModel {
    /// RDKit-like Figueras selection and symmetrization. When the candidate
    /// search is incomplete, a deterministic depth-first cycle fallback
    /// chooses the rings instead.
    ///
    /// This follows the selected-ring model rather than promising a minimum
    /// cycle basis or that the selected rings span the complete cycle space.
    #[default]
    FiguerasSssrLike,
}

/// Cycle membership indexed by a molecule's atom and bond IDs.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RingMembership {
    pub(crate) atom_flags: Vec<bool>,
    pub(crate) bond_flags: Vec<bool>,
}

impl RingMembership {
    /// Ring membership with one flag per atom and bond ID.
    #[cfg(test)]
    pub(crate) fn from_flags(atom_flags: Vec<bool>, bond_flags: Vec<bool>) -> Self {
        Self {
            atom_flags,
            bond_flags,
        }
    }

    /// Whether an atom is in a ring; `false` for an ID beyond the flags.
    pub fn atom_in_ring(&self, atom: AtomIndex) -> bool {
        self.atom_flags.get(atom.index()).copied().unwrap_or(false)
    }

    /// Whether a bond is in a ring; `false` for an ID beyond the flags.
    pub fn bond_in_ring(&self, bond: BondIndex) -> bool {
        self.bond_flags.get(bond.index()).copied().unwrap_or(false)
    }

    /// Ring atoms in ascending ID order.
    pub fn ring_atom_indices(&self) -> impl Iterator<Item = AtomIndex> + '_ {
        (0..=u32::MAX)
            .zip(self.atom_flags.iter())
            .filter_map(|(raw, in_ring)| in_ring.then_some(AtomIndex::new(raw)))
    }

    /// Ring bonds in ascending ID order.
    pub fn ring_bond_indices(&self) -> impl Iterator<Item = BondIndex> + '_ {
        (0..=u32::MAX)
            .zip(self.bond_flags.iter())
            .filter_map(|(raw, in_ring)| in_ring.then_some(BondIndex::new(raw)))
    }
}

/// One ring in an installed deterministic selected ring set.
///
/// An installed ring is one simple cycle of at least three atoms, with as many
/// bonds as atoms.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Ring {
    pub(crate) atoms: Vec<AtomIndex>,
    pub(crate) bonds: Vec<BondIndex>,
}

impl Ring {
    /// A ring of `atoms` in order around the cycle and `bonds` in ascending ID
    /// order, checked when its [`Perception`] is installed on a molecule.
    pub const fn new(atoms: Vec<AtomIndex>, bonds: Vec<BondIndex>) -> Self {
        Self { atoms, bonds }
    }

    /// The ring atoms; perception lists them in order around the cycle.
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.atoms
    }

    /// The ring bonds; perception lists them in ascending ID order.
    pub fn bonds(&self) -> &[BondIndex] {
        &self.bonds
    }
}

/// A deterministic selected ring set, as a perception holds it.
///
/// The RDKit-like model adds symmetric alternatives to its Figueras selection
/// and may fall back to depth-first cycles. The result is not guaranteed to be
/// a minimum cycle basis or to span the complete cycle space. Cycle membership
/// is available separately through [`RingMembership`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RingSet {
    pub(crate) rings: Vec<Ring>,
}

impl RingSet {
    /// Constructs a detached selected ring set.
    ///
    /// Ring references and graph coherence are checked when the containing
    /// [`Perception`] is installed on a molecule.
    pub fn from_rings(rings: Vec<Ring>) -> Self {
        Self { rings }
    }

    /// The selected rings.
    pub fn rings(&self) -> &[Ring] {
        &self.rings
    }

    /// The number of selected rings.
    pub fn len(&self) -> usize {
        self.rings.len()
    }

    /// Whether no rings are selected, as for an acyclic molecule.
    pub fn is_empty(&self) -> bool {
        self.rings.is_empty()
    }
}

/// One installed ring basis and whether the depth-first fallback replaced an
/// incomplete candidate search.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingBasisState {
    pub(crate) depth_first_fallback: bool,
    pub(crate) rings: RingSet,
}

/// Installed ring membership and, when requested, a selected ring basis.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingPerception {
    pub(crate) membership: RingMembership,
    pub(crate) basis: Option<RingBasisState>,
}

impl RingPerception {
    /// Returns complete ring membership over stable atom and bond slots.
    pub const fn membership(&self) -> &RingMembership {
        &self.membership
    }

    /// Returns the selected ring basis and its provenance, when installed.
    pub const fn basis(&self) -> Option<&RingBasisState> {
        self.basis.as_ref()
    }

    /// Returns the installed deterministic ring basis, when present.
    pub const fn ring_set(&self) -> Option<&RingSet> {
        match &self.basis {
            Some(basis) => Some(&basis.rings),
            None => None,
        }
    }
}

impl RingBasisState {
    /// A ring basis selected from a complete candidate search.
    pub(crate) const fn new(rings: RingSet) -> Self {
        Self {
            depth_first_fallback: false,
            rings,
        }
    }

    /// A ring basis whose incomplete candidate search fell back to
    /// deterministic depth-first cycles.
    pub(crate) const fn with_depth_first_fallback(rings: RingSet) -> Self {
        Self {
            depth_first_fallback: true,
            rings,
        }
    }

    /// Whether the candidate search was incomplete and the depth-first
    /// fallback chose the rings. A fallback basis is unsuitable for MDL
    /// aromaticity and exact SMARTS ring counts.
    pub const fn used_depth_first_fallback(&self) -> bool {
        self.depth_first_fallback
    }

    /// Returns the selected deterministic ring set.
    pub const fn ring_set(&self) -> &RingSet {
        &self.rings
    }

    /// Whether the selected rings follow the SSSR-like selection that MDL
    /// aromaticity and SMARTS ring counts require.
    pub(crate) const fn is_sssr_like(&self) -> bool {
        !self.depth_first_fallback
    }
}

#[cfg(test)]
mod tests;
