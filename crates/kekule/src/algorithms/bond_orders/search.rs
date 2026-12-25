//! The exact search for the cheapest assignment of bond orders in one group
//! of atoms joined by bonds whose order is open.
//!
//! The penalty of an assignment is a sum over bonds, of each chosen order,
//! and over atoms, of each atom's state given the sum of its bond orders. A
//! dynamic programme decides the bonds in a breadth-first order of the
//! atoms. Its states are the sums reached so far at the atoms that still
//! have undecided bonds, the frontier, and the total charge, so its work is
//! the number of bonds times the number of states, which a molecular graph
//! keeps small: the frontier of a chain is one atom, and that of a fused
//! ring system a few.

/// One bond whose order is open.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct OpenBond {
    /// Its atoms, as indices into the group.
    pub(super) atoms: [usize; 2],
    /// The penalty of the orders one to three; `None` for an order the bond
    /// cannot have.
    pub(super) costs: [Option<f64>; 3],
}

/// One choice of an atom's state: its charge and penalty.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Choice {
    pub(super) charge: i8,
    pub(super) cost: f64,
}

/// One group of atoms and the open bonds that join them.
#[derive(Debug, Clone)]
pub(super) struct Group {
    pub(super) bonds: Vec<OpenBond>,
    /// Per atom and per valence its multiple bonds add, the choices of its
    /// state, cheapest first and one per charge. An empty list forbids that
    /// valence.
    pub(super) choices: Vec<Vec<Vec<Choice>>>,
}

/// The cheapest assignment of one group at one total charge.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Assignment {
    pub(super) cost: f64,
    pub(super) charge: i32,
    /// The order of each open bond.
    pub(super) orders: Vec<u8>,
    /// Per atom, the valence its multiple bonds add and the index of its
    /// choice.
    pub(super) atoms: Vec<(u8, u8)>,
}

/// The search met more states than it may hold.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct StateLimit {
    pub(crate) states: usize,
}

const SLOT_BITS: u32 = 2;
const SLOTS: usize = 56;
const CHARGE_SHIFT: u32 = 112;
const CHARGE_ZERO: i32 = 1 << 15;

#[derive(Debug, Clone, Copy)]
struct Entry {
    key: u128,
    cost: f64,
    back: u32,
    choice: u16,
}

#[derive(Debug, Clone, Copy)]
struct Step {
    bond: usize,
    atoms: [usize; 2],
    slots: [usize; 2],
    closes: [bool; 2],
}

fn slot_value(key: u128, slot: usize) -> u8 {
    ((key >> (slot as u32 * SLOT_BITS)) & 0b11) as u8
}

fn with_slot(key: u128, slot: usize, value: u8) -> u128 {
    let shift = slot as u32 * SLOT_BITS;
    (key & !(0b11_u128 << shift)) | (u128::from(value) << shift)
}

fn key_charge(key: u128) -> i32 {
    (key >> CHARGE_SHIFT) as i32 - CHARGE_ZERO
}

fn with_charge(key: u128, charge: i32) -> u128 {
    let mask = (1_u128 << CHARGE_SHIFT) - 1;
    (key & mask) | (((charge + CHARGE_ZERO) as u128) << CHARGE_SHIFT)
}

/// The order in which the bonds are decided, with the frontier slot of each
/// atom; `None` when the frontier outgrows the slots.
fn plan(group: &Group) -> Option<Vec<Step>> {
    let atom_count = group.choices.len();
    let mut incident = vec![Vec::new(); atom_count];
    for (index, bond) in group.bonds.iter().enumerate() {
        for atom in bond.atoms {
            incident[atom].push(index);
        }
    }
    let mut remaining = incident.iter().map(Vec::len).collect::<Vec<_>>();
    let mut decided = vec![false; group.bonds.len()];
    let mut slot_of = vec![usize::MAX; atom_count];
    let mut free_slots = (0..SLOTS).rev().collect::<Vec<_>>();
    let mut visited = vec![false; atom_count];
    let mut steps = Vec::with_capacity(group.bonds.len());
    let mut queue = std::collections::VecDeque::new();
    let mut starts = (0..atom_count).collect::<Vec<_>>();
    starts.sort_by_key(|&atom| (incident[atom].len(), atom));
    for start in starts {
        if visited[start] {
            continue;
        }
        visited[start] = true;
        queue.push_back(start);
        while let Some(atom) = queue.pop_front() {
            for &bond in &incident[atom] {
                if decided[bond] {
                    continue;
                }
                decided[bond] = true;
                let pair = group.bonds[bond].atoms;
                let mut step = Step {
                    bond,
                    atoms: pair,
                    slots: [usize::MAX; 2],
                    closes: [false; 2],
                };
                for (side, end) in pair.into_iter().enumerate() {
                    if !visited[end] {
                        visited[end] = true;
                        queue.push_back(end);
                    }
                    if slot_of[end] == usize::MAX {
                        slot_of[end] = free_slots.pop()?;
                    }
                    step.slots[side] = slot_of[end];
                    remaining[end] -= 1;
                    step.closes[side] = remaining[end] == 0;
                }
                for (side, end) in pair.into_iter().enumerate() {
                    if step.closes[side] {
                        free_slots.push(slot_of[end]);
                        free_slots.sort_unstable_by(|a, b| b.cmp(a));
                    }
                }
                steps.push(step);
            }
        }
    }
    Some(steps)
}

/// One way to decide the bond of a step from one state.
struct Transition {
    /// The state it leads to.
    key: u128,
    /// The penalty of the order and of the states of the atoms it closes.
    cost: f64,
    /// The order and the choices of the closed atoms, packed.
    choice: u16,
    /// What the multiple bonds of each atom of the bond add to its valence
    /// once this one is decided.
    sums: [u8; 2],
    /// The choice of each atom the step closes.
    options: [usize; 2],
}

/// Calls `visit` with every way to decide the bond of `step` from the state
/// `from`.
fn transitions(
    group: &Group,
    step: &Step,
    from: u128,
    every_charge: bool,
    mut visit: impl FnMut(Transition),
) {
    let bond = &group.bonds[step.bond];
    let sums = [0, 1].map(|side| slot_value(from, step.slots[side]));
    for (order_index, order_cost) in bond.costs.iter().enumerate() {
        let Some(order_cost) = *order_cost else {
            continue;
        };
        let added = order_index as u8;
        let next = [sums[0] + added, sums[1] + added];
        if (0..2).any(|side| usize::from(next[side]) >= group.choices[step.atoms[side]].len()) {
            continue;
        }
        let mut key = from;
        let mut lists: [&[Choice]; 2] = [&[], &[]];
        let mut feasible = true;
        for side in 0..2 {
            if step.closes[side] {
                key = with_slot(key, step.slots[side], 0);
                let list = &group.choices[step.atoms[side]][usize::from(next[side])];
                feasible &= !list.is_empty();
                lists[side] = if every_charge || list.is_empty() {
                    list
                } else {
                    &list[..1]
                };
            } else {
                key = with_slot(key, step.slots[side], next[side]);
            }
        }
        if !feasible {
            continue;
        }
        let none = [Choice {
            charge: 0,
            cost: 0.0,
        }];
        let left: &[Choice] = if step.closes[0] { lists[0] } else { &none };
        let right: &[Choice] = if step.closes[1] { lists[1] } else { &none };
        for (left_index, left_choice) in left.iter().enumerate() {
            for (right_index, right_choice) in right.iter().enumerate() {
                let charge = key_charge(key)
                    + i32::from(left_choice.charge)
                    + i32::from(right_choice.charge);
                visit(Transition {
                    key: if every_charge {
                        with_charge(key, charge)
                    } else {
                        key
                    },
                    cost: order_cost + left_choice.cost + right_choice.cost,
                    choice: (order_index as u16)
                        | ((left_index as u16) << 2)
                        | ((right_index as u16) << 6),
                    sums: next,
                    options: [left_index, right_index],
                });
            }
        }
    }
}

/// The states after each step, each with its lowest penalty and the
/// transition that reaches it, in the order of their keys.
///
/// With a `guide`, a state is kept only where its penalty and the lowest
/// penalty from it to the end are within `bound` together, so that every
/// state kept lies on an assignment within the bound and none of those is
/// lost.
fn forward(
    group: &Group,
    steps: &[Step],
    every_charge: bool,
    max_states: usize,
    bound: f64,
    guide: Option<&Guide>,
) -> Result<Vec<Vec<Entry>>, StateLimit> {
    let mut layers: Vec<Vec<Entry>> = Vec::with_capacity(steps.len() + 1);
    layers.push(vec![Entry {
        key: with_charge(0, 0),
        cost: 0.0,
        back: 0,
        choice: 0,
    }]);
    let mut candidates: Vec<Entry> = Vec::new();
    for (layer, step) in steps.iter().enumerate() {
        let previous = layers.last().expect("the first layer exists");
        candidates.clear();
        for (index, entry) in previous.iter().enumerate() {
            transitions(group, step, entry.key, every_charge, |transition| {
                let cost = entry.cost + transition.cost;
                let rest = match guide {
                    None => 0.0,
                    Some(guide) => guide.rest(layer + 1, transition.key),
                };
                if cost + rest <= bound {
                    candidates.push(Entry {
                        key: transition.key,
                        cost,
                        back: index as u32,
                        choice: transition.choice,
                    });
                }
            });
        }
        candidates.sort_by(|a, b| {
            a.key
                .cmp(&b.key)
                .then(a.cost.total_cmp(&b.cost))
                .then(a.back.cmp(&b.back))
                .then(a.choice.cmp(&b.choice))
        });
        candidates.dedup_by_key(|entry| entry.key);
        if candidates.len() > max_states {
            return Err(StateLimit {
                states: candidates.len(),
            });
        }
        layers.push(candidates.clone());
    }
    Ok(layers)
}

/// The lowest penalty from each state to the end, whatever the total charge.
struct Guide {
    layers: Vec<Vec<Entry>>,
    rest: Vec<Vec<f64>>,
}

impl Guide {
    /// The guide of `group`: the search for its cheapest assignment, and
    /// from each of its states the lowest penalty of what is left.
    fn new(group: &Group, steps: &[Step], max_states: usize) -> Result<Self, StateLimit> {
        let layers = forward(group, steps, false, max_states, f64::INFINITY, None)?;
        let rest = backward(group, steps, &layers, false, None);
        Ok(Self { layers, rest })
    }

    /// The lowest penalty from the state `key` after `layer` steps to the
    /// end; infinite where no assignment passes through it.
    fn rest(&self, layer: usize, key: u128) -> f64 {
        // The states of the guide carry no charge.
        let key = with_charge(key, 0);
        self.layers[layer]
            .binary_search_by(|other| other.key.cmp(&key))
            .map_or(f64::INFINITY, |index| self.rest[layer][index])
    }
}

/// For each state of each layer the lowest penalty from it to the end. Into
/// `lowest`, for each atom, added valence and choice, the lowest penalty of
/// an assignment through `layers` in which the atom takes that choice.
fn backward(
    group: &Group,
    steps: &[Step],
    layers: &[Vec<Entry>],
    every_charge: bool,
    mut lowest: Option<&mut Vec<Vec<Vec<f64>>>>,
) -> Vec<Vec<f64>> {
    let mut rest = vec![Vec::new(); layers.len()];
    rest[steps.len()] = vec![0.0; layers[steps.len()].len()];
    for (layer, step) in steps.iter().enumerate().rev() {
        let next = &layers[layer + 1];
        let mut here = vec![f64::INFINITY; layers[layer].len()];
        for (index, entry) in layers[layer].iter().enumerate() {
            transitions(group, step, entry.key, every_charge, |transition| {
                let Ok(target) = next.binary_search_by(|other| other.key.cmp(&transition.key))
                else {
                    // A state the bound dropped.
                    return;
                };
                let after = transition.cost + rest[layer + 1][target];
                here[index] = here[index].min(after);
                if let Some(lowest) = lowest.as_deref_mut() {
                    for side in 0..2 {
                        if step.closes[side] {
                            let slot = &mut lowest[step.atoms[side]]
                                [usize::from(transition.sums[side])][transition.options[side]];
                            *slot = slot.min(entry.cost + after);
                        }
                    }
                }
            });
        }
        rest[layer] = here;
    }
    rest
}

/// The states of the search for every total charge within `bound`.
fn bounded(
    group: &Group,
    steps: &[Step],
    max_states: usize,
    bound: f64,
) -> Result<Vec<Vec<Entry>>, StateLimit> {
    if bound.is_finite() {
        let guide = Guide::new(group, steps, max_states)?;
        forward(group, steps, true, max_states, bound, Some(&guide))
    } else {
        forward(group, steps, true, max_states, bound, None)
    }
}

/// For each atom, each valence its multiple bonds add and each of its
/// choices, the lowest penalty of an assignment of `group` in which the atom
/// takes that choice, at any total charge. Where none within `bound` does,
/// the value is above the bound or infinite.
///
/// One pass forward and one back give every one of them, where solving the
/// group again with a choice forbidden would give one.
pub(super) fn marginals(
    group: &Group,
    max_states: usize,
    bound: f64,
) -> Result<Vec<Vec<Vec<f64>>>, StateLimit> {
    let steps = plan(group).ok_or(StateLimit { states: usize::MAX })?;
    let layers = bounded(group, &steps, max_states, bound)?;
    let mut lowest = group
        .choices
        .iter()
        .map(|by_excess| {
            by_excess
                .iter()
                .map(|choices| vec![f64::INFINITY; choices.len()])
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    backward(group, &steps, &layers, true, Some(&mut lowest));
    Ok(lowest)
}

/// The cheapest assignment of `group` for each total charge it can reach
/// within `bound`, or for the cheapest one only unless `every_charge`.
/// Equal penalties resolve to the lower orders on the bonds decided first.
pub(super) fn solve(
    group: &Group,
    every_charge: bool,
    max_states: usize,
    bound: f64,
) -> Result<Vec<Assignment>, StateLimit> {
    let steps = plan(group).ok_or(StateLimit { states: usize::MAX })?;
    let layers = if every_charge {
        bounded(group, &steps, max_states, bound)?
    } else {
        forward(group, &steps, false, max_states, bound, None)?
    };
    let last = layers.last().expect("the first layer exists");
    let mut assignments = Vec::with_capacity(last.len());
    for (index, entry) in last.iter().enumerate() {
        let mut orders = vec![1_u8; group.bonds.len()];
        let mut options = vec![0_u8; group.choices.len()];
        let mut charge = 0_i32;
        let mut at = index;
        for (layer, step) in steps.iter().enumerate().rev() {
            let entry = layers[layer + 1][at];
            orders[step.bond] = (entry.choice & 0b11) as u8 + 1;
            for side in 0..2 {
                if step.closes[side] {
                    options[step.atoms[side]] = ((entry.choice >> (2 + 4 * side)) & 0b1111) as u8;
                }
            }
            at = entry.back as usize;
        }
        let mut sums = vec![0_u8; group.choices.len()];
        for (bond, &order) in group.bonds.iter().zip(&orders) {
            for atom in bond.atoms {
                sums[atom] += order - 1;
            }
        }
        let atoms = sums
            .iter()
            .zip(&options)
            .enumerate()
            .map(|(atom, (&sum, &option))| {
                charge +=
                    i32::from(group.choices[atom][usize::from(sum)][usize::from(option)].charge);
                (sum, option)
            })
            .collect();
        assignments.push(Assignment {
            cost: entry.cost,
            charge,
            orders,
            atoms,
        });
    }
    assignments.sort_by(|a, b| {
        a.cost
            .total_cmp(&b.cost)
            .then(a.charge.abs().cmp(&b.charge.abs()))
            .then(a.charge.cmp(&b.charge))
    });
    Ok(assignments)
}

/// The slack of penalty comparisons.
pub(super) const COST_TOLERANCE: f64 = 1.0e-9;

/// The assignments of a group of one atom and no bond, cheapest first.
pub(super) fn lone_atom(group: &Group) -> Vec<Assignment> {
    let mut assignments = group.choices[0][0]
        .iter()
        .enumerate()
        .map(|(index, choice)| Assignment {
            cost: choice.cost,
            charge: i32::from(choice.charge),
            orders: Vec::new(),
            atoms: vec![(0, index as u8)],
        })
        .collect::<Vec<_>>();
    assignments.sort_by(|a, b| a.cost.total_cmp(&b.cost));
    assignments
}

/// The assignments of every group by total charge, enough of them to hold
/// the cheapest combination that reaches `target` and every combination
/// within `margin` of it.
///
/// Every total charge of a large group is costly to search and seldom
/// needed, so each group is searched within a slack of its cheapest
/// assignment first, one of `slacks` after another. A combination that
/// leaves a group's table costs more than the cheapest of all groups and
/// the slack together; one found below that is therefore the cheapest
/// there is. The last slack should be infinite: the tables of a finite one
/// may lack a combination that exists.
pub(super) fn solve_for_total(
    groups: &[&Group],
    target: i32,
    margin: f64,
    max_states: usize,
    slacks: &[f64],
) -> Result<Vec<Vec<Assignment>>, StateLimit> {
    let lowest = groups
        .iter()
        .map(|group| {
            Ok(if group.bonds.is_empty() {
                lone_atom(group)
            } else {
                solve(group, false, max_states, f64::INFINITY)?
            }
            .first()
            .map_or(0.0, |assignment| assignment.cost))
        })
        .collect::<Result<Vec<f64>, StateLimit>>()?;
    let floor = lowest.iter().sum::<f64>();
    let margin = if margin > 0.0 { margin } else { 0.0 };
    let mut tables = Vec::new();
    for &slack in slacks {
        tables = groups
            .iter()
            .zip(&lowest)
            .map(|(group, lowest)| {
                if group.bonds.is_empty() {
                    Ok(lone_atom(group))
                } else {
                    solve(group, true, max_states, lowest + slack + COST_TOLERANCE)
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        let found = combine(&tables, Some(target)).is_some_and(|picks| {
            let cost = tables
                .iter()
                .zip(&picks)
                .map(|(table, &pick)| table[pick].cost)
                .sum::<f64>();
            cost + margin <= floor + slack
        });
        if found {
            break;
        }
    }
    Ok(tables)
}

/// For each table the index of the assignment to take: the cheapest of
/// each, or the cheapest combination that reaches `target`. `None` when no
/// combination reaches it.
pub(super) fn combine(tables: &[Vec<Assignment>], target: Option<i32>) -> Option<Vec<usize>> {
    let Some(target) = target else {
        return Some(vec![0; tables.len()]);
    };
    // Cheapest penalty per reached charge, with the choice that reached it.
    let mut reached: Vec<std::collections::BTreeMap<i32, (f64, usize, i32)>> = Vec::new();
    let mut current = std::collections::BTreeMap::from([(0_i32, (0.0_f64, 0_usize, 0_i32))]);
    for table in tables {
        let mut next = std::collections::BTreeMap::new();
        for (&charge, &(cost, ..)) in &current {
            for (index, assignment) in table.iter().enumerate() {
                let total = charge + assignment.charge;
                let candidate = (cost + assignment.cost, index, charge);
                let better = next
                    .get(&total)
                    .is_none_or(|&(best, ..): &(f64, usize, i32)| candidate.0 < best);
                if better {
                    next.insert(total, candidate);
                }
            }
        }
        reached.push(next.clone());
        current = next;
    }
    // With no table, as when no atom is assigned, only a target of zero is
    // reached.
    if !current.contains_key(&target) {
        return None;
    }
    let mut picks = vec![0; tables.len()];
    let mut charge = target;
    for (part, table) in reached.iter().enumerate().rev() {
        let &(_, index, previous) = table.get(&charge)?;
        picks[part] = index;
        charge = previous;
    }
    Some(picks)
}
