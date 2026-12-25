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

/// The cheapest assignment of `group` for each total charge it can reach,
/// or for the cheapest one only unless `every_charge`. Equal penalties
/// resolve to the lower orders on the bonds decided first.
pub(super) fn solve(
    group: &Group,
    every_charge: bool,
    max_states: usize,
) -> Result<Vec<Assignment>, StateLimit> {
    let steps = plan(group).ok_or(StateLimit { states: usize::MAX })?;
    let mut layers: Vec<Vec<Entry>> = Vec::with_capacity(steps.len() + 1);
    layers.push(vec![Entry {
        key: with_charge(0, 0),
        cost: 0.0,
        back: 0,
        choice: 0,
    }]);
    let mut candidates: Vec<Entry> = Vec::new();
    for step in &steps {
        let previous = layers.last().expect("the first layer exists");
        candidates.clear();
        let bond = &group.bonds[step.bond];
        for (index, entry) in previous.iter().enumerate() {
            let sums = [0, 1].map(|side| slot_value(entry.key, step.slots[side]));
            for (order_index, order_cost) in bond.costs.iter().enumerate() {
                let Some(order_cost) = *order_cost else {
                    continue;
                };
                let added = order_index as u8;
                let next = [sums[0] + added, sums[1] + added];
                if (0..2)
                    .any(|side| usize::from(next[side]) >= group.choices[step.atoms[side]].len())
                {
                    continue;
                }
                let mut key = entry.key;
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
                let base = entry.cost + order_cost;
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
                        candidates.push(Entry {
                            key: if every_charge {
                                with_charge(key, charge)
                            } else {
                                key
                            },
                            cost: base + left_choice.cost + right_choice.cost,
                            back: index as u32,
                            choice: (order_index as u16)
                                | ((left_index as u16) << 2)
                                | ((right_index as u16) << 6),
                        });
                    }
                }
            }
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
