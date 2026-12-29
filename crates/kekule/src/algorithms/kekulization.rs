//! The one Kekulé-matching kernel, and the localization of source-aromatic
//! bonds that interpreters and standardization run before publishing.
//!
//! A Kekulé form pairs every atom that needs a double bond with a neighbor
//! that needs one too, over the bonds whose orders the form chooses: a
//! perfect matching of those atoms. [`search_matchings`] finds them by
//! depth-first search, with the order of atoms and of each atom's partners
//! set by the caller, so that each caller keeps its own deterministic choice
//! of form.
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::fmt;
use std::ops::ControlFlow;

use crate::failure::{LimitExceeded, Resource};
use crate::molecule::{Atom, BondOrder, Graph, ImplicitHydrogens, SlotLiveness};
use crate::topology::TopologyEditor;
use crate::topology::{AtomIndex, BondIndex};

/// The atom that a branch of [`search_matchings`] pairs next.
#[derive(Debug, Clone, Copy)]
pub(crate) enum MatchOrder<'a> {
    /// The first unpaired atom of this sequence. A branch whose sequence ends
    /// with atoms unpaired fails.
    Sequence(&'a [usize]),
    /// The unpaired atom with the fewest unpaired neighbors, the lowest
    /// index among equals.
    FewestChoices,
}

/// One step of [`search_matchings`], for callers that bound the search.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SearchStep {
    /// A branch is taken up, the first one included.
    Branch,
    /// A branch pairs one more atom with its first partner.
    Continue,
    /// A branch leaves an alternative partner for later.
    Fork,
}

/// Searches the perfect matchings of the atoms of `demand` over `neighbors`,
/// which holds each atom's `(neighbor, edge)` pairs in the order partners are
/// tried. A partner must be in `demand` too.
///
/// `charge` sees every step before it is taken and stops the search with its
/// error. `found` receives the edges of each matching, in the order they were
/// chosen, and ends the search with [`ControlFlow::Break`]. Matchings come in
/// depth-first order: an atom's first partner before its second.
pub(crate) fn search_matchings<E>(
    neighbors: &[Vec<(usize, usize)>],
    demand: Vec<bool>,
    order: MatchOrder<'_>,
    mut charge: impl FnMut(SearchStep) -> Result<(), E>,
    mut found: impl FnMut(&[usize]) -> ControlFlow<()>,
) -> Result<(), E> {
    #[derive(Clone)]
    struct Branch {
        unpaired: Vec<bool>,
        left: usize,
        /// The position in a [`MatchOrder::Sequence`] to look from.
        next: usize,
        edges: Vec<usize>,
    }
    let left = demand.iter().filter(|needed| **needed).count();
    let mut stack = vec![Branch {
        unpaired: demand,
        left,
        next: 0,
        edges: Vec::new(),
    }];
    'branches: while let Some(mut branch) = stack.pop() {
        charge(SearchStep::Branch)?;
        loop {
            let atom = match order {
                MatchOrder::Sequence(sequence) => {
                    while (sequence.get(branch.next)).is_some_and(|&atom| !branch.unpaired[atom]) {
                        branch.next += 1;
                    }
                    let atom = sequence.get(branch.next).copied();
                    branch.next += 1;
                    atom
                }
                MatchOrder::FewestChoices => (0..branch.unpaired.len())
                    .filter(|&atom| branch.unpaired[atom])
                    .min_by_key(|&atom| {
                        (neighbors[atom].iter())
                            .filter(|(neighbor, _)| branch.unpaired[*neighbor])
                            .count()
                    }),
            };
            let Some(atom) = atom else {
                if branch.left == 0 && found(&branch.edges).is_break() {
                    return Ok(());
                }
                continue 'branches;
            };
            branch.unpaired[atom] = false;
            branch.left -= 1;
            let choices = (neighbors[atom].iter())
                .filter(|(neighbor, _)| branch.unpaired[*neighbor])
                .copied()
                .collect::<Vec<_>>();
            let Some(&(partner, edge)) = choices.first() else {
                continue 'branches;
            };
            for &(other, edge) in choices[1..].iter().rev() {
                charge(SearchStep::Fork)?;
                let mut fork = branch.clone();
                fork.unpaired[other] = false;
                fork.left -= 1;
                fork.edges.push(edge);
                stack.push(fork);
            }
            branch.unpaired[partner] = false;
            branch.left -= 1;
            branch.edges.push(edge);
            charge(SearchStep::Continue)?;
        }
    }
    Ok(())
}

/// The first matching of [`search_matchings`], or `None` when there is none.
pub(crate) fn first_matching<E>(
    neighbors: &[Vec<(usize, usize)>],
    demand: Vec<bool>,
    order: MatchOrder<'_>,
    charge: impl FnMut(SearchStep) -> Result<(), E>,
) -> Result<Option<Vec<usize>>, E> {
    let mut first = None;
    search_matchings(neighbors, demand, order, charge, |edges| {
        first = Some(edges.to_vec());
        ControlFlow::Break(())
    })?;
    Ok(first)
}

/// The breadth-first order RDKit's Kekulize walks atoms in: from the first
/// unvisited of `roots`, each atom's unvisited `neighbors` in their order.
/// Only atoms reached from `roots` are in it.
pub(crate) fn breadth_first_sequence(
    neighbors: &[Vec<(usize, usize)>],
    roots: &[usize],
) -> Vec<usize> {
    let mut visited = vec![false; neighbors.len()];
    let mut queued = vec![false; neighbors.len()];
    let mut queue = VecDeque::new();
    let mut sequence = Vec::new();
    let mut next = 0;
    loop {
        let atom = match queue.pop_front() {
            Some(atom) => atom,
            None => {
                while roots.get(next).is_some_and(|&root| visited[root]) {
                    next += 1;
                }
                match roots.get(next) {
                    Some(&root) => root,
                    None => return sequence,
                }
            }
        };
        visited[atom] = true;
        sequence.push(atom);
        for &(neighbor, _) in &neighbors[atom] {
            if !visited[neighbor] && !queued[neighbor] {
                queued[neighbor] = true;
                queue.push_back(neighbor);
            }
        }
    }
}

/// At most this many matching states are examined for one component of
/// source-aromatic bonds.
const MAX_AROMATIC_LOCALIZATION_MATCHING_STATES: usize = 100_000;

/// Source-aromatic bonds that cannot be localized.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum AromaticLocalizationError {
    /// The component of `atom` has no Kekulé form under the fixed rules.
    NoKekuleForm(AtomIndex),
    /// Localizing the component of `atom` examined too many matching states.
    LimitExceeded {
        /// The first atom of the component being localized.
        atom: AtomIndex,
        /// The exceeded bound of examined matching states.
        limit: LimitExceeded,
    },
}

impl fmt::Display for AromaticLocalizationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoKekuleForm(atom) => {
                write!(f, "The aromatic bonds at {atom} cannot be localized.")
            }
            Self::LimitExceeded { atom, limit } => write!(
                f,
                "Localizing the aromatic bonds at {atom} exceeded its {}.",
                limit.describe()
            ),
        }
    }
}

impl std::error::Error for AromaticLocalizationError {}

/// Localize source-aromatic bonds before an interpreter publishes a molecule.
///
/// Interpreters identify each source-aromatic edge here by ID. Localization
/// alone decides the order of these bonds: each counts as one unit of valence
/// whatever order it holds, and ends single or double. This keeps source
/// syntax outside [`BondOrder`] while reusing the deterministic
/// representation-localization rules.
pub(crate) fn localize_source_aromatic_bonds(
    molecule: &mut TopologyEditor,
    aromatic_bonds: &BTreeSet<BondIndex>,
) -> Result<(), AromaticLocalizationError> {
    for component in source_aromatic_bond_components(molecule.graph(), aromatic_bonds) {
        if !try_localize_aromatic_component_with_limit(
            molecule,
            &component,
            aromatic_bonds,
            MAX_AROMATIC_LOCALIZATION_MATCHING_STATES,
        )? {
            return Err(AromaticLocalizationError::NoKekuleForm(component[0]));
        }
    }
    debug_assert!(aromatic_bonds.iter().all(|bond_id| molecule
        .bond(*bond_id)
        .is_some_and(|bond| matches!(bond.order, BondOrder::Single | BondOrder::Double))));
    Ok(())
}

/// Localize one imported aromatic-bond component using only represented state.
///
/// Aromatic source bonds contribute one unit of baseline valence. The fixed
/// rules below reserve source-form implicit hydrogens before matching atoms
/// that require one additional bond-order unit. They intentionally do not
/// consult installed perception or any selectable chemical model. The atom
/// with the fewest unpaired neighbors is paired first, with the lowest atom
/// and bond IDs first among equals.
fn try_localize_aromatic_component_with_limit(
    molecule: &mut TopologyEditor,
    component: &[AtomIndex],
    aromatic_bonds: &BTreeSet<BondIndex>,
    max_matching_states: usize,
) -> Result<bool, AromaticLocalizationError> {
    let component_atoms = component.iter().copied().collect::<BTreeSet<_>>();
    let slots = molecule.graph().atom_slot_count();
    let mut demand = vec![false; slots];
    let mut demanded = 0usize;
    for atom_id in component {
        let Some(atom) = molecule.atom(*atom_id) else {
            return Ok(false);
        };
        let mut baseline_bond_valence = 0usize;
        let mut stated_multiple_bond = false;
        for (bond_id, bond) in molecule.incident_bonds(*atom_id).into_iter().flatten() {
            let source_aromatic = aromatic_bonds.contains(&bond_id);
            baseline_bond_valence += if source_aromatic {
                1
            } else {
                represented_bond_valence(bond.order)
            };
            stated_multiple_bond |=
                !source_aromatic && matches!(bond.order, BondOrder::Double | BondOrder::Triple);
        }
        let Some(target_valence) =
            aromatic_localization_target_valence(atom, baseline_bond_valence)
        else {
            return Ok(false);
        };
        let explicit_valence =
            baseline_bond_valence.saturating_add(usize::from(atom.hydrogens.represented_count()));
        let inferred_hydrogens = source_aromatic_inferred_hydrogens(
            atom,
            explicit_valence,
            stated_multiple_bond,
            target_valence,
        );
        let occupied_valence = explicit_valence
            .saturating_add(inferred_hydrogens)
            .saturating_add(usize::from(
                atom.radical.map_or(0, |radical| radical.electron_count()),
            ));
        match target_valence.checked_sub(occupied_valence) {
            Some(0) => {}
            Some(1) => {
                demand[atom_id.index()] = true;
                demanded += 1;
            }
            _ => return Ok(false),
        }
    }
    if !demanded.is_multiple_of(2) {
        return Ok(false);
    }

    let component_bonds = molecule
        .bonds()
        .filter(|(bond_id, bond)| {
            aromatic_bonds.contains(bond_id)
                && component_atoms.contains(&bond.a())
                && component_atoms.contains(&bond.b())
        })
        .map(|(bond_id, bond)| (bond_id, bond.a(), bond.b()))
        .collect::<Vec<_>>();
    let mut neighbors = vec![Vec::new(); slots];
    for &(bond_id, a, b) in &component_bonds {
        if demand[a.index()] && demand[b.index()] {
            neighbors[a.index()].push((b.index(), bond_id.index()));
            neighbors[b.index()].push((a.index(), bond_id.index()));
        }
    }
    for atom_neighbors in &mut neighbors {
        atom_neighbors.sort_unstable();
    }

    let mut examined_states = 0usize;
    let matching = first_matching(&neighbors, demand, MatchOrder::FewestChoices, |step| {
        if step == SearchStep::Fork {
            return Ok(());
        }
        examined_states = examined_states.saturating_add(1);
        if examined_states > max_matching_states {
            return Err(AromaticLocalizationError::LimitExceeded {
                atom: component[0],
                limit: LimitExceeded::new(
                    Resource::SearchStates,
                    max_matching_states,
                    examined_states,
                ),
            });
        }
        Ok(())
    })?;
    let Some(matching) = matching else {
        return Ok(false);
    };

    let selected_double_bonds = matching.into_iter().collect::<BTreeSet<_>>();
    let graph = molecule.graph_mut();
    for (bond_id, ..) in component_bonds {
        graph
            .bond_mut(bond_id)
            .expect("component bond is live")
            .order = if selected_double_bonds.contains(&bond_id.index()) {
            BondOrder::Double
        } else {
            BondOrder::Single
        };
    }
    Ok(true)
}

fn source_aromatic_bond_components<L: SlotLiveness>(
    molecule: &Graph<L>,
    aromatic_bonds: &BTreeSet<BondIndex>,
) -> Vec<Vec<AtomIndex>> {
    let mut adjacency = BTreeMap::<AtomIndex, Vec<AtomIndex>>::new();
    for (_, bond) in molecule
        .bonds()
        .filter(|(bond_id, _)| aromatic_bonds.contains(bond_id))
    {
        adjacency.entry(bond.a()).or_default().push(bond.b());
        adjacency.entry(bond.b()).or_default().push(bond.a());
    }
    for neighbors in adjacency.values_mut() {
        neighbors.sort_unstable();
    }

    let mut components = Vec::new();
    let mut visited = BTreeSet::new();
    for start in adjacency.keys().copied() {
        if !visited.insert(start) {
            continue;
        }
        let mut component = Vec::new();
        let mut stack = vec![start];
        while let Some(atom_id) = stack.pop() {
            component.push(atom_id);
            if let Some(neighbors) = adjacency.get(&atom_id) {
                for neighbor in neighbors.iter().rev().copied() {
                    if visited.insert(neighbor) {
                        stack.push(neighbor);
                    }
                }
            }
        }
        component.sort_unstable();
        components.push(component);
    }
    components
}

fn represented_bond_valence(order: BondOrder) -> usize {
    match order {
        BondOrder::Zero | BondOrder::Dative => 0,
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
    }
}

/// The hydrogens of a source-aromatic atom without a hydrogen declaration:
/// those that complete its aromatic valence, which counts each aromatic bond
/// once. Where the atom's localization `target_valence` keeps one unit more
/// for a pi bond, a double or triple bond the source states is that pi bond,
/// so `c1=cc=cc=c1` is benzene. Otherwise the stated bond already fills the
/// atom, as at the charged carbon of a phenyl cation or anion. A positive
/// nitrogen with two ring bonds takes a hydrogen, as pyridinium does; a
/// positive chalcogen takes none, as pyrylium's oxygen does.
fn source_aromatic_inferred_hydrogens(
    atom: &Atom,
    explicit_valence: usize,
    stated_multiple_bond: bool,
    target_valence: usize,
) -> usize {
    if !atom.hydrogens.is_inferred() {
        return 0;
    }
    let target = match atom.element.symbol() {
        "B" | "C" => 3,
        "N" if atom.formal_charge > 0 => 3,
        "N" | "O" | "S" | "Se" | "Te" => 2,
        _ => return 0,
    };
    let stated_pi_bond = stated_multiple_bond && target_valence == target + 1;
    (target + usize::from(stated_pi_bond)).saturating_sub(explicit_valence)
}

fn aromatic_localization_target_valence(
    atom: &Atom,
    baseline_bond_valence: usize,
) -> Option<usize> {
    let target = match (atom.element.symbol(), atom.formal_charge) {
        ("B", -1) => 4,
        ("B", 0) => 3,
        ("B", 1) => 2,
        ("C", -1 | 1) => 3,
        ("C", 0) if atom.hydrogens == ImplicitHydrogens::Fixed(0) && baseline_bond_valence == 2 => {
            3
        }
        ("C", 0) => 4,
        ("N" | "P" | "As", -1) => 2,
        ("N" | "P" | "As", 0) => 3,
        ("N" | "P" | "As", 1) => 4,
        ("O" | "S" | "Se" | "Te", -1) => 1,
        ("O" | "S" | "Se" | "Te", 0) => 2,
        ("O" | "S" | "Se" | "Te", 1) => 3,
        _ => return None,
    };
    Some(target)
}

#[cfg(test)]
mod tests;
