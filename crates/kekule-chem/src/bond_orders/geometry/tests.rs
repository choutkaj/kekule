use std::collections::BTreeMap;

use super::search::{combine, marginals, solve, solve_for_total, Choice, Group, OpenBond};

/// A sequence of numbers that is the same for the same seed.
struct Sequence(u64);

impl Sequence {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, bound: usize) -> usize {
        (self.next() % bound as u64) as usize
    }

    fn cost(&mut self) -> f64 {
        self.below(64) as f64 / 4.0
    }
}

/// A connected group of `atoms` atoms with rings, whose bonds lack some
/// orders and whose atoms lack some valences.
fn random_group(sequence: &mut Sequence, atoms: usize) -> Group {
    let mut pairs = Vec::new();
    for atom in 1..atoms {
        pairs.push([sequence.below(atom), atom]);
    }
    for _ in 0..sequence.below(4) {
        let (a, b) = (sequence.below(atoms), sequence.below(atoms));
        let pair = [a.min(b), a.max(b)];
        if a != b && !pairs.contains(&pair) {
            pairs.push(pair);
        }
    }
    let bonds = pairs
        .into_iter()
        .map(|atoms| {
            let mut costs = [Some(sequence.cost()), None, None];
            for cost in &mut costs[1..] {
                if sequence.below(3) > 0 {
                    *cost = Some(sequence.cost());
                }
            }
            OpenBond { atoms, costs }
        })
        .collect();
    let choices = (0..atoms)
        .map(|_| {
            (0..1 + sequence.below(4))
                .map(|excess| {
                    // The valence without multiple bonds is always allowed,
                    // so that every group has an assignment.
                    if excess > 0 && sequence.below(4) == 0 {
                        return Vec::new();
                    }
                    let mut charges = vec![0_i8];
                    if sequence.below(2) == 0 {
                        charges.push(1);
                    }
                    if sequence.below(3) == 0 {
                        charges.push(-1);
                    }
                    let mut choices = charges
                        .into_iter()
                        .map(|charge| Choice {
                            charge,
                            cost: sequence.cost(),
                        })
                        .collect::<Vec<_>>();
                    choices.sort_by(|a, b| a.cost.total_cmp(&b.cost));
                    choices
                })
                .collect()
        })
        .collect();
    Group { bonds, choices }
}

/// The lowest penalty of each total charge, by trying every assignment.
fn exhaustive(group: &Group) -> BTreeMap<i32, f64> {
    exhaustive_with_states(group).0
}

/// The lowest penalty of each total charge and, for each atom, added valence
/// and choice, of the assignments in which the atom takes that choice.
fn exhaustive_with_states(group: &Group) -> (BTreeMap<i32, f64>, Vec<Vec<Vec<f64>>>) {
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
    let mut best = BTreeMap::new();
    let mut orders = vec![1_u8; group.bonds.len()];
    'orders: loop {
        let mut bond_cost = Some(0.0);
        let mut excess = vec![0_usize; group.choices.len()];
        for (bond, &order) in group.bonds.iter().zip(&orders) {
            bond_cost = bond_cost
                .zip(bond.costs[usize::from(order) - 1])
                .map(|(a, b)| a + b);
            for atom in bond.atoms {
                excess[atom] += usize::from(order) - 1;
            }
        }
        let states = excess
            .iter()
            .zip(&group.choices)
            .map(|(&excess, choices)| choices.get(excess).filter(|choices| !choices.is_empty()))
            .collect::<Option<Vec<_>>>();
        if let (Some(bond_cost), Some(states)) = (bond_cost, states) {
            // Every combination of one choice per atom.
            let mut picks = vec![0_usize; states.len()];
            'picks: loop {
                let (cost, charge) = picks.iter().zip(&states).fold(
                    (bond_cost, 0_i32),
                    |(cost, charge), (&pick, choices)| {
                        (
                            cost + choices[pick].cost,
                            charge + i32::from(choices[pick].charge),
                        )
                    },
                );
                let entry = best.entry(charge).or_insert(f64::INFINITY);
                *entry = entry.min(cost);
                for (atom, &pick) in picks.iter().enumerate() {
                    let slot = &mut lowest[atom][excess[atom]][pick];
                    *slot = slot.min(cost);
                }
                for (pick, choices) in picks.iter_mut().zip(&states) {
                    *pick += 1;
                    if *pick < choices.len() {
                        continue 'picks;
                    }
                    *pick = 0;
                }
                break;
            }
        }
        for order in &mut orders {
            *order += 1;
            if *order <= 3 {
                continue 'orders;
            }
            *order = 1;
        }
        return (best, lowest);
    }
}

/// The penalty of an assignment, recomputed from the group.
fn penalty(group: &Group, orders: &[u8], atoms: &[(u8, u8)]) -> (f64, i32) {
    let bonds = group
        .bonds
        .iter()
        .zip(orders)
        .map(|(bond, &order)| bond.costs[usize::from(order) - 1].expect("an order the bond has"))
        .sum::<f64>();
    atoms.iter().zip(&group.choices).fold(
        (bonds, 0),
        |(cost, charge), (&(excess, pick), choices)| {
            let choice = choices[usize::from(excess)][usize::from(pick)];
            (cost + choice.cost, charge + i32::from(choice.charge))
        },
    )
}

#[test]
fn the_search_finds_the_minimum_of_every_total_charge() {
    let mut sequence = Sequence(0x9E37_79B9_7F4A_7C15);
    for _ in 0..300 {
        let atoms = 2 + sequence.below(5);
        let group = random_group(&mut sequence, atoms);
        let expected = exhaustive(&group);
        let found = solve(&group, true, 1 << 20, f64::INFINITY).unwrap();
        // One assignment per total charge the group can reach.
        let mut charges = found
            .iter()
            .map(|assignment| assignment.charge)
            .collect::<Vec<_>>();
        charges.sort_unstable();
        assert_eq!(
            charges,
            expected.keys().copied().collect::<Vec<_>>(),
            "{group:?}"
        );
        for assignment in &found {
            let lowest = expected[&assignment.charge];
            assert!((assignment.cost - lowest).abs() < 1e-9, "{group:?}");
            // The assignment is one that has this penalty and charge.
            let (cost, charge) = penalty(&group, &assignment.orders, &assignment.atoms);
            assert!((cost - lowest).abs() < 1e-9, "{group:?}");
            assert_eq!(charge, assignment.charge);
            for (atom, &(excess, _)) in assignment.atoms.iter().enumerate() {
                let sum = group
                    .bonds
                    .iter()
                    .zip(&assignment.orders)
                    .filter(|(bond, _)| bond.atoms.contains(&atom))
                    .map(|(_, &order)| order - 1)
                    .sum::<u8>();
                assert_eq!(excess, sum);
            }
        }
        // Without every charge, the one result is the cheapest of them.
        let cheapest = solve(&group, false, 1 << 20, f64::INFINITY).unwrap();
        let lowest = expected.values().copied().fold(f64::INFINITY, f64::min);
        assert_eq!(cheapest.len(), 1);
        assert!((cheapest[0].cost - lowest).abs() < 1e-9, "{group:?}");
    }
}

#[test]
fn the_search_stops_at_its_state_limit_and_repeats_itself() {
    let mut sequence = Sequence(0x2545_F491_4F6C_DD1D);
    let group = random_group(&mut sequence, 6);
    let limit = solve(&group, true, 1, f64::INFINITY).unwrap_err();
    assert!(limit.states > 1);
    let first = solve(&group, true, 1 << 20, f64::INFINITY).unwrap();
    assert_eq!(first, solve(&group, true, 1 << 20, f64::INFINITY).unwrap());
}

#[test]
fn a_bound_keeps_the_assignments_within_it() {
    let mut sequence = Sequence(0xD1B5_4A32_D192_ED03);
    for _ in 0..200 {
        let atoms = 2 + sequence.below(5);
        let group = random_group(&mut sequence, atoms);
        let expected = exhaustive(&group);
        let lowest = expected.values().copied().fold(f64::INFINITY, f64::min);
        let bound = lowest + 3.0;
        let found = solve(&group, true, 1 << 20, bound).unwrap();
        let within = expected
            .iter()
            .filter(|&(_, &cost)| cost <= bound)
            .collect::<Vec<_>>();
        assert_eq!(found.len(), within.len(), "{group:?}");
        for assignment in &found {
            assert!((assignment.cost - expected[&assignment.charge]).abs() < 1e-9);
        }
        // The cheapest is the first, as without a bound.
        assert!((found[0].cost - lowest).abs() < 1e-9);
    }
}

#[test]
fn one_pass_gives_the_lowest_penalty_of_every_state_of_every_atom() {
    let mut sequence = Sequence(0xA076_1D64_78BD_642F);
    for _ in 0..200 {
        let atoms = 2 + sequence.below(5);
        let group = random_group(&mut sequence, atoms);
        let (totals, expected) = exhaustive_with_states(&group);
        let found = marginals(&group, 1 << 20, f64::INFINITY).unwrap();
        assert_eq!(found.len(), expected.len());
        for (found, expected) in found
            .iter()
            .flatten()
            .flatten()
            .zip(expected.iter().flatten().flatten())
        {
            assert!(
                (found - expected).abs() < 1e-9 || (found.is_infinite() && expected.is_infinite()),
                "{found} {expected} {group:?}"
            );
        }
        // Under a bound, the states within it keep their penalty, and the
        // others are beyond it.
        let bound = totals.values().copied().fold(f64::INFINITY, f64::min) + 2.0;
        let bounded = marginals(&group, 1 << 20, bound).unwrap();
        for (found, expected) in bounded
            .iter()
            .flatten()
            .flatten()
            .zip(expected.iter().flatten().flatten())
        {
            if *expected <= bound {
                assert!(
                    (found - expected).abs() < 1e-9,
                    "{found} {expected} {group:?}"
                );
            } else {
                assert!(*found > bound, "{found} {expected} {group:?}");
            }
        }
    }
}

#[test]
fn a_stated_total_is_reached_as_cheaply_within_a_slack_as_without_one() {
    let mut sequence = Sequence(0x9E37_79B9_7F4A_7C15);
    let mut widened = 0;
    for round in 0..200 {
        let groups = (0..1 + sequence.below(3))
            .map(|_| {
                let atoms = 2 + sequence.below(4);
                random_group(&mut sequence, atoms)
            })
            .collect::<Vec<_>>();
        let references = groups.iter().collect::<Vec<_>>();
        let every = groups
            .iter()
            .map(|group| solve(group, true, 1 << 20, f64::INFINITY).unwrap())
            .collect::<Vec<_>>();
        let cost = |tables: &[Vec<_>], target: i32| {
            combine(tables, Some(target)).map(|picks| {
                tables
                    .iter()
                    .zip(&picks)
                    .map(|(table, &pick): (&Vec<super::search::Assignment>, _)| table[pick].cost)
                    .sum::<f64>()
            })
        };
        let target = round % 7 - 3;
        let expected = cost(&every, target);
        // Slacks small enough that the first seldom suffices.
        let tables = solve_for_total(
            &references,
            target,
            0.5,
            1 << 20,
            &[0.5, 3.0, f64::INFINITY],
        )
        .unwrap();
        let found = cost(&tables, target);
        match (expected, found) {
            (None, None) => {}
            (Some(expected), Some(found)) => {
                assert!((expected - found).abs() < 1e-9, "{expected} {found}");
            }
            other => panic!("{other:?}"),
        }
        widened += usize::from(
            tables.iter().map(Vec::len).sum::<usize>() < every.iter().map(Vec::len).sum(),
        );
    }
    // The slack did leave total charges out in some rounds.
    assert!(widened > 20, "{widened}");
}

#[test]
fn no_table_reaches_no_total_but_zero() {
    assert_eq!(combine(&[], Some(0)), Some(Vec::new()));
    assert_eq!(combine(&[], Some(1)), None);
    assert_eq!(combine(&[], None), Some(Vec::new()));
}
