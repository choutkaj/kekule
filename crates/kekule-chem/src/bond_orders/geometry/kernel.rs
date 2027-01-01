//! Assignment of bond orders, formal charges and hydrogen counts to atoms
//! with coordinates and known connectivity, over plain arrays.

use super::chemistry::{allowed_valences, is_metal};
use super::reference::{pair_lengths, saturated_floor};
use super::search::{
    combine, lone_atom, marginals, solve, solve_for_total, Assignment, Choice, Group, OpenBond,
    StateLimit, COST_TOLERANCE,
};
use super::shape::{angle, out_of_plane, pyramidality, torsion, Shape};
use super::states::{
    deficit, largest_excess, states, takes_part, AtomContext, AtomState, LENGTH_ERROR,
};
use kekule_core::math::Point3;

/// One atom of the input.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct InputAtom {
    /// Atomic number.
    pub(crate) z: u8,
    /// Position in ångström.
    pub(crate) position: Point3,
    /// Whether its charge, hydrogens and bonds are assigned. Other atoms
    /// keep `charge` and the orders of their bonds.
    pub(crate) assign: bool,
    /// The charge it has now.
    pub(crate) charge: i8,
    /// A charge assignment must keep.
    pub(crate) stated_charge: Option<i8>,
    /// The penalty of each implicit hydrogen it takes: zero where the model
    /// has no hydrogens, infinite where its hydrogens are all it has.
    pub(crate) hydrogen_penalty: f64,
    /// What its geometry weighs against valence and charge: one where the
    /// geometry must decide its valence, and less where its explicit
    /// hydrogens do and the geometry only chooses between assignments that
    /// fit them.
    pub(crate) geometry_weight: f64,
}

/// How a bond of the input takes part.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum InputOrder {
    /// Its order is assigned.
    Open,
    /// It keeps the valence it adds to each atom: zero for coordination.
    Fixed(u8),
}

/// What steers assignment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Settings {
    /// The sum of all formal charges the result must have.
    pub(crate) total_charge: Option<i32>,
    /// The penalty within which other assignments are reported.
    pub(crate) margin: f64,
    /// The most states the search may hold at once.
    pub(crate) max_states: usize,
    /// Whether the oxygens of oxoacids of phosphorus, sulfur, arsenic and
    /// selenium, and those of nitric acid, take no hydrogen where the model
    /// has none.
    pub(crate) ionize_oxoacids: bool,
}

/// An assignment that differs from the chosen one in some atom's hydrogens
/// or in the total charge.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Alternative {
    /// Its penalty less the chosen assignment's.
    pub(crate) penalty: f64,
    /// The atoms whose charge or implicit hydrogens differ, with both.
    pub(crate) atoms: Vec<(usize, i8, u8)>,
    /// The bonds whose order differs, with the order.
    pub(crate) bonds: Vec<(usize, u8)>,
    /// Whether it is the assignment without the multiple bonds between
    /// carbons that length and shape disagree on, which is listed whatever
    /// its penalty.
    pub(crate) disputed: bool,
}

/// What assignment found.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Output {
    /// The order of each bond: one to three for an open bond, and the stated
    /// valence of a fixed one.
    pub(crate) orders: Vec<u8>,
    /// The formal charge of each atom.
    pub(crate) charges: Vec<i8>,
    /// The implicit hydrogens of each assigned atom.
    pub(crate) hydrogens: Vec<u8>,
    /// Whether each atom was assigned.
    pub(crate) assigned: Vec<bool>,
    /// The assigned atoms left in no valence their element allows.
    pub(crate) unresolved: Vec<usize>,
    /// The geometry of each atom.
    pub(crate) shapes: Vec<Shape>,
    /// The length of each bond in ångström.
    pub(crate) lengths: Vec<f64>,
    /// The penalty of the assignment.
    pub(crate) penalty: f64,
    /// Other assignments within the margin, cheapest first.
    pub(crate) alternatives: Vec<Alternative>,
    /// Whether the stated total charge was reached.
    pub(crate) total_charge_met: bool,
    /// The oxygens without a hydrogen atom whose one neighbour is a carbon
    /// that stands as a saturated one: hydroxyl groups whose hydrogen the
    /// model lacks, or alkoxides.
    pub(crate) bare_hydroxyls: Vec<usize>,
}

/// The penalty of the single and the double bond of a carbon and an oxygen
/// that are bonded to nothing else, where their distance allows a triple
/// bond.
const MONOXIDE_PRIOR: f64 = 3.0;

/// The length, in ångström, from which a bond between two carbons is as long
/// as a single bond between unsaturated ones.
const SINGLE_CARBON_BOND: f64 = 1.48;

/// The penalty of a double bond from a carbon to a nitrogen that has no
/// other neighbour.
const IMINE_PRIOR: f64 = 1.0;

/// The penalty of a double bond from a carbon to a carbon that has no other
/// neighbour.
const METHYLIDENE_PRIOR: f64 = 3.0;

/// One independent part of the problem: a group of atoms joined by open
/// bonds, or a single atom without any.
#[derive(Debug, Clone)]
struct Part {
    /// The atoms, as input indices.
    atoms: Vec<usize>,
    /// The open bonds, as input indices.
    bonds: Vec<usize>,
    group: Group,
    /// The states behind each choice of `group`.
    states: Vec<Vec<Vec<AtomState>>>,
}

fn squared_excess(value: f64, scale: f64) -> f64 {
    if value > 0.0 {
        (value / scale).powi(2)
    } else {
        0.0
    }
}

struct Problem<'a> {
    atoms: &'a [InputAtom],
    bonds: &'a [([usize; 2], InputOrder)],
    settings: &'a Settings,
    neighbours: Vec<Vec<(usize, usize)>>,
    lengths: Vec<f64>,
    contexts: Vec<Option<AtomContext>>,
    shapes: Vec<Shape>,
}

impl<'a> Problem<'a> {
    fn new(
        atoms: &'a [InputAtom],
        bonds: &'a [([usize; 2], InputOrder)],
        settings: &'a Settings,
    ) -> Self {
        let mut neighbours = vec![Vec::new(); atoms.len()];
        let mut lengths = Vec::with_capacity(bonds.len());
        for (index, &([a, b], _)) in bonds.iter().enumerate() {
            neighbours[a].push((b, index));
            neighbours[b].push((a, index));
            lengths.push(
                (atoms[a].position - atoms[b].position)
                    .norm_squared()
                    .sqrt(),
            );
        }
        let mut problem = Self {
            atoms,
            bonds,
            settings,
            neighbours,
            lengths,
            contexts: Vec::new(),
            shapes: Vec::new(),
        };
        problem.shapes = (0..atoms.len()).map(|atom| problem.shape(atom)).collect();
        problem.contexts = (0..atoms.len()).map(|atom| problem.context(atom)).collect();
        for atom in 0..atoms.len() {
            let acidic = problem.is_acidic(atom);
            let oxide = problem.is_oxide(atom);
            let oxoacid = settings.ionize_oxoacids && problem.is_oxoacid(atom);
            let monoxide = problem.is_monoxide(atom);
            if let Some(context) = &mut problem.contexts[atom] {
                context.acidic = acidic;
                context.oxide = oxide;
                context.oxoacid = oxoacid;
                context.monoxide = monoxide;
            }
        }
        problem
    }

    fn is_heavy(&self, atom: usize) -> bool {
        self.atoms[atom].z != 1
    }

    fn shape(&self, atom: usize) -> Shape {
        let position = |atom: usize| self.atoms[atom].position;
        let around = &self.neighbours[atom];
        let mut shape = Shape {
            neighbours: around.len(),
            ..Shape::default()
        };
        match around.as_slice() {
            [(a, _), (b, _)] => {
                shape.angle = angle(position(atom), position(*a), position(*b));
                shape.small_ring = self.in_small_ring(atom);
                if self.is_heavy(*a) && self.is_heavy(*b) {
                    for (near, far) in [(*a, *b), (*b, *a)] {
                        let eclipsed = self.neighbours[near].iter().any(|&(next, _)| {
                            next != atom
                                && next != far
                                && self.is_heavy(next)
                                && torsion(
                                    position(next),
                                    position(near),
                                    position(atom),
                                    position(far),
                                )
                                .is_some_and(|torsion| torsion.abs() < 15.0)
                        });
                        shape.eclipsed += u8::from(eclipsed);
                    }
                }
            }
            [(a, _), (b, _), (c, _)] => {
                shape.pyramidality =
                    pyramidality(position(atom), [position(*a), position(*b), position(*c)]);
            }
            _ => {}
        }
        shape
    }

    /// Whether `atom` lies in a ring of three to five atoms.
    fn in_small_ring(&self, atom: usize) -> bool {
        // Every atom within two bonds, with the neighbour it was reached
        // through and whether it is that neighbour itself.
        let mut reached: Vec<(usize, usize, bool)> = Vec::new();
        for &(first, _) in &self.neighbours[atom] {
            reached.push((first, first, true));
            for &(second, _) in &self.neighbours[first] {
                if second != atom {
                    reached.push((second, first, false));
                }
            }
        }
        let bonded = |a: usize, b: usize| self.neighbours[a].iter().any(|&(other, _)| other == b);
        reached
            .iter()
            .enumerate()
            .any(|(index, &(a, through_a, near_a))| {
                reached[index + 1..].iter().any(|&(b, through_b, near_b)| {
                    through_a != through_b && (a == b || (!near_a && !near_b && bonded(a, b)))
                })
            })
    }

    fn context(&self, atom: usize) -> Option<AtomContext> {
        let input = &self.atoms[atom];
        if !input.assign || !takes_part(input.z) {
            return None;
        }
        let mut context = AtomContext {
            z: input.z,
            sigma: 0,
            shape: self.shapes[atom],
            free_bonds: Vec::new(),
            metals: 0,
            heavy: 0,
            hydrogen_penalty: input.hydrogen_penalty,
            stated_charge: input.stated_charge,
            acidic: false,
            oxide: false,
            oxoacid: false,
            monoxide: false,
            terminal_oxygens: self.neighbours[atom]
                .iter()
                .filter(|&&(other, _)| {
                    self.atoms[other].z == 8 && self.neighbours[other].len() == 1
                })
                .count() as u8,
            weight: input.geometry_weight,
        };
        for &(other, bond) in &self.neighbours[atom] {
            let other_z = self.atoms[other].z;
            match self.bonds[bond].1 {
                InputOrder::Open => {
                    context.sigma += 1;
                    if other_z != 1 {
                        context.free_bonds.push((other_z, self.lengths[bond]));
                    }
                }
                InputOrder::Fixed(valence) => context.sigma += valence,
            }
            if is_metal(other_z) {
                context.metals += 1;
            } else if other_z != 1 {
                context.heavy += 1;
            }
        }
        Some(context)
    }

    /// Whether `atom` is a terminal atom whose anion is an acid's: on a
    /// heteroatom, or on a carbon that can hold a multiple bond. A carbon
    /// that may lack hydrogen atoms and stands as a saturated one holds
    /// none: it lacks a hydrogen.
    fn is_acidic(&self, atom: usize) -> bool {
        let Some(context) = &self.contexts[atom] else {
            return false;
        };
        if context.heavy != 1 {
            return false;
        }
        self.neighbours[atom].iter().any(|&(other, _)| {
            let z = self.atoms[other].z;
            z != 1
                && !is_metal(z)
                && (z != 6
                    || self.contexts[other].as_ref().is_some_and(|context| {
                        largest_excess(context) >= 1
                            && !(may_lack_hydrogens(context) && self.looks_saturated(other))
                    }))
        })
    }

    /// Whether `atom` is an oxygen without a hydrogen atom whose one
    /// neighbour is a carbon that stands as a saturated one: a hydroxyl
    /// group whose hydrogen the model lacks, or an alkoxide.
    fn is_bare_hydroxyl(&self, atom: usize) -> bool {
        self.contexts[atom]
            .as_ref()
            .is_some_and(|context| context.z == 8 && context.stated_charge.is_none())
            && matches!(
                self.neighbours[atom].as_slice(),
                [(carbon, _)] if self.atoms[*carbon].z == 6 && self.looks_saturated(*carbon)
            )
    }

    /// Whether `atom` may be drawn with five bonds: it has a terminal
    /// oxygen, sulfur or nitrogen neighbour, or it is the linear middle
    /// atom of an azide or a diazo group.
    fn is_oxide(&self, atom: usize) -> bool {
        if self.atoms[atom].z != 7 {
            return false;
        }
        let linear = self.shapes[atom].angle.is_some_and(|angle| angle > 150.0);
        linear
            || self.neighbours[atom].iter().any(|&(other, _)| {
                matches!(self.atoms[other].z, 7 | 8 | 16 | 34)
                    && self.contexts[other]
                        .as_ref()
                        .is_some_and(|context| context.heavy == 1 && context.metals == 0)
            })
    }

    /// Whether `atom` is an oxygen of an oxoacid of phosphorus, sulfur,
    /// arsenic or selenium, or of nitric acid, whose hydrogens the model
    /// lacks: a terminal oxygen on one of those elements, or one of three
    /// terminal oxygens that are all a nitrogen holds, with no hydrogen
    /// atom and no stated charge.
    fn is_oxoacid(&self, atom: usize) -> bool {
        let Some(context) = &self.contexts[atom] else {
            return false;
        };
        // A nitro group, a nitrite and a nitramine have a nitrogen with
        // fewer oxygens, and a nitrate ester has no hydrogen to lose: none
        // is a strong acid.
        let nitrate = |nitrogen: usize| {
            self.neighbours[nitrogen].len() == 3
                && self.neighbours[nitrogen].iter().all(|&(other, _)| {
                    self.atoms[other].z == 8 && self.neighbours[other].len() == 1
                })
        };
        context.z == 8
            && context.heavy == 1
            && context.metals == 0
            && context.hydrogen_penalty == 0.0
            && context.stated_charge.is_none()
            && self.neighbours[atom].iter().all(|&(other, _)| {
                // Its one neighbour, which is no hydrogen.
                match self.atoms[other].z {
                    15 | 16 | 33 | 34 => true,
                    7 => nitrate(other),
                    _ => false,
                }
            })
    }

    /// Whether `atom` is the carbon or the oxygen of a pair that is bonded
    /// to nothing else but metals, as carbon monoxide is, and takes its
    /// state from its geometry.
    fn is_monoxide(&self, atom: usize) -> bool {
        let alone = |atom: usize| {
            self.contexts[atom].as_ref().is_some_and(|context| {
                context.heavy == 1
                    && context.stated_charge.is_none()
                    && self.neighbours[atom]
                        .iter()
                        .all(|&(other, _)| self.atoms[other].z != 1)
            })
        };
        alone(atom)
            && self.neighbours[atom].iter().any(|&(other, _)| {
                matches!((self.atoms[atom].z, self.atoms[other].z), (6, 8) | (8, 6)) && alone(other)
            })
    }

    /// Whether the shape of a carbon says it holds a multiple bond: it is
    /// flat among three neighbours, or its two bonds open wider than a
    /// tetrahedral carbon's or are both eclipsed.
    fn looks_unsaturated(&self, atom: usize) -> bool {
        let shape = &self.shapes[atom];
        shape.pyramidality.is_some_and(|value| value < 0.5)
            || shape.angle.is_some_and(|angle| angle > 117.0)
            || (shape.eclipsed == 2 && !shape.small_ring)
    }

    /// Whether the shape of a carbon says it holds no multiple bond: it has
    /// two neighbours or more and does not look unsaturated.
    fn looks_saturated(&self, atom: usize) -> bool {
        self.shapes[atom].neighbours >= 2 && !self.looks_unsaturated(atom)
    }

    /// Whether length and shape disagree on a bond of `order` between two
    /// carbons: it is as short as a multiple bond while neither carbon
    /// looks unsaturated, it is as long as a single bond, or it is triple
    /// while the bonds of neither carbon are in line.
    fn is_disputed(&self, bond: usize, order: u8) -> bool {
        let ([a, b], input) = self.bonds[bond];
        let in_line = |atom: usize| self.shapes[atom].angle.is_none_or(|angle| angle > 150.0);
        input == InputOrder::Open
            && self.atoms[a].z == 6
            && self.atoms[b].z == 6
            && (self.lengths[bond] >= SINGLE_CARBON_BOND
                || !(self.looks_unsaturated(a) || self.looks_unsaturated(b))
                || (order >= 3 && !(in_line(a) || in_line(b))))
    }

    /// Whether the atom's explicit hydrogens leave it short of its valence,
    /// so that it needs a multiple bond whatever its bond lengths are.
    fn needs_multiple_bond(&self, atom: usize, by: u8) -> bool {
        self.contexts[atom].as_ref().is_some_and(|context| {
            context.hydrogen_penalty > 0.0
                && matches!(context.z, 6 | 7 | 8 | 16)
                && deficit(context) >= by
        })
    }

    /// The penalties of the orders an open bond may take, or `None` when it
    /// can only be single.
    fn open_bond(&self, bond: usize) -> Option<[Option<f64>; 3]> {
        let ([a, b], order) = self.bonds[bond];
        if order != InputOrder::Open {
            return None;
        }
        let (left, right) = (self.contexts[a].as_ref()?, self.contexts[b].as_ref()?);
        let capacity = largest_excess(left).min(largest_excess(right));
        if capacity == 0 {
            return None;
        }
        let mut window = pair_lengths(left.z, right.z)?;
        // A nitrogen with two neighbours holds a nitroso group's short
        // double bond to oxygen, not an amine oxide's long one.
        let nitroso = |nitrogen: &AtomContext, oxygen: &AtomContext| {
            nitrogen.z == 7 && oxygen.z == 8 && nitrogen.shape.neighbours <= 2
        };
        if nitroso(left, right) || nitroso(right, left) {
            window.double_max = window.double_max.min(1.28);
        }
        let weight = self.atoms[a]
            .geometry_weight
            .max(self.atoms[b].geometry_weight);
        let error = LENGTH_ERROR / weight.sqrt();
        let length = self.lengths[bond];
        let mut costs = [None; 3];
        costs[0] = Some(weight * squared_excess(window.double_min + 0.04 - length, LENGTH_ERROR));
        // A hydroxyl group whose hydrogen the model may lack keeps its
        // single bond at the length of one: two hydrogens that are no atoms
        // do not make a carbonyl group of it.
        let hydroxyl = (self.is_bare_hydroxyl(a) || self.is_bare_hydroxyl(b))
            && may_lack_hydrogens(left)
            && may_lack_hydrogens(right)
            && saturated_floor(6, 8).is_some_and(|floor| length >= floor);
        let mut stretched = false;
        if (length <= window.double_max + 3.5 * error
            || (self.needs_multiple_bond(a, 1) && self.needs_multiple_bond(b, 1)))
            && !hydroxyl
        {
            let mut lengths = squared_excess(length - window.double_max, LENGTH_ERROR)
                + squared_excess(window.double_min - length, 0.03);
            // The rules below weigh readings that differ in implicit
            // hydrogens, so they hold where the atoms may take them.
            let takes_hydrogens = |context: &AtomContext| context.hydrogen_penalty.is_finite();
            // Over the model coordinates of the dictionary, two of three
            // double bonds read between carbons this far apart outside a
            // ring are single, and one in twenty in a ring.
            let needed = self.needs_multiple_bond(a, 1) && self.needs_multiple_bond(b, 1);
            stretched = left.z == 6
                && right.z == 6
                && length >= SINGLE_CARBON_BOND
                && !needed
                && takes_hydrogens(left)
                && takes_hydrogens(right)
                && !self.in_ring(a, b);
            // An amine and a methyl group are far more common than an imine
            // and a methylidene group, which errors of a model make of them.
            let terminal = |context: &AtomContext| context.heavy == 1 && context.metals == 0;
            let bent =
                |context: &AtomContext| !context.shape.angle.is_some_and(|angle| angle > 150.0);
            for (carbon, other) in [(left, right), (right, left)] {
                if carbon.z == 6
                    && terminal(other)
                    && takes_hydrogens(other)
                    && !terminal(carbon)
                    && bent(carbon)
                {
                    lengths += match other.z {
                        6 => METHYLIDENE_PRIOR,
                        7 => IMINE_PRIOR,
                        _ => 0.0,
                    };
                }
            }
            if !stretched {
                costs[1] = Some(weight * (lengths + self.twist(a, b)));
            }
        }
        let linear = |atom: usize| self.neighbours[atom].len() <= 2;
        if capacity >= 2
            && window.triple_max > 0.0
            && linear(a)
            && linear(b)
            && (length <= window.triple_max + 3.0 * error
                || (self.needs_multiple_bond(a, 2) && self.needs_multiple_bond(b, 2)))
        {
            costs[2] = Some(weight * squared_excess(length - window.triple_max, 0.03));
        }
        // Two atoms cannot tell carbon monoxide from formaldehyde or
        // methanol but by their distance, and structures hold carbon
        // monoxide far more often: it is read up to 1.20 Å.
        if costs[2].is_some() && left.monoxide {
            for cost in costs.iter_mut().take(2).flatten() {
                *cost += weight * MONOXIDE_PRIOR;
            }
        }
        // A stretched bond stays in the search with its single order alone,
        // so that the bonds are decided in the order they were without the
        // rule and equal penalties resolve as they did.
        (costs[1].is_some() || costs[2].is_some() || stretched).then_some(costs)
    }

    /// Whether the bond between `a` and `b` closes a ring of at most eight
    /// atoms.
    fn in_ring(&self, a: usize, b: usize) -> bool {
        let mut reached = vec![a];
        let mut frontier = vec![a];
        for _ in 0..7 {
            let mut next = Vec::new();
            for &atom in &frontier {
                for &(other, _) in &self.neighbours[atom] {
                    if (atom == a && other == b) || reached.contains(&other) {
                        continue;
                    }
                    if other == b {
                        return true;
                    }
                    reached.push(other);
                    next.push(other);
                }
            }
            frontier = next;
        }
        false
    }

    /// The penalty of a double bond between `a` and `b` for the torsions
    /// about it that are far from planar.
    fn twist(&self, a: usize, b: usize) -> f64 {
        let position = |atom: usize| self.atoms[atom].position;
        let mut worst: f64 = 0.0;
        for &(left, _) in &self.neighbours[a] {
            for &(right, _) in &self.neighbours[b] {
                if left == b || right == a || left == right {
                    continue;
                }
                if let Some(torsion) =
                    torsion(position(left), position(a), position(b), position(right))
                {
                    worst = worst.max(out_of_plane(torsion));
                }
            }
        }
        squared_excess(worst - 10.0, 12.0).min(16.0)
    }

    /// The independent parts: groups of atoms joined by open bonds that may
    /// be multiple, and every other assigned atom alone.
    fn parts(&self) -> Vec<Part> {
        let costs = (0..self.bonds.len())
            .map(|bond| self.open_bond(bond))
            .collect::<Vec<_>>();
        let mut group_of = vec![usize::MAX; self.atoms.len()];
        let mut parts: Vec<Part> = Vec::new();
        for start in 0..self.atoms.len() {
            if self.contexts[start].is_none() || group_of[start] != usize::MAX {
                continue;
            }
            let index = parts.len();
            let mut atoms = vec![start];
            group_of[start] = index;
            let mut next = 0;
            while next < atoms.len() {
                let atom = atoms[next];
                next += 1;
                for &(other, bond) in &self.neighbours[atom] {
                    if costs[bond].is_some() && group_of[other] == usize::MAX {
                        group_of[other] = index;
                        atoms.push(other);
                    }
                }
            }
            atoms.sort_unstable();
            let local = |atom: usize| atoms.binary_search(&atom).expect("an atom of the group");
            let mut bonds = Vec::new();
            let mut open = Vec::new();
            for (bond, costs) in costs.iter().enumerate() {
                let (Some(costs), [a, b]) = (costs, self.bonds[bond].0) else {
                    continue;
                };
                if group_of[a] == index {
                    bonds.push(bond);
                    open.push(OpenBond {
                        atoms: [local(a), local(b)],
                        costs: *costs,
                    });
                }
            }
            let mut degree = vec![0_u8; atoms.len()];
            for bond in &open {
                let most = if bond.costs[2].is_some() { 2 } else { 1 };
                for atom in bond.atoms {
                    degree[atom] = degree[atom].saturating_add(most);
                }
            }
            let states = atoms
                .iter()
                .zip(&degree)
                .map(|(&atom, &degree)| {
                    let context = self.contexts[atom].as_ref().expect("an assigned atom");
                    let most = largest_excess(context).min(degree).min(3);
                    (0..=most)
                        .map(|excess| one_per_charge(states(context, excess)))
                        .collect()
                })
                .collect::<Vec<Vec<Vec<AtomState>>>>();
            let group = Group {
                bonds: open,
                choices: choices(&states),
            };
            parts.push(Part {
                atoms,
                bonds,
                group,
                states,
            });
        }
        parts
    }
}

/// Whether the hydrogens of the atom are atoms of which the model may lack
/// some: an implicit hydrogen has a penalty, and is not ruled out.
fn may_lack_hydrogens(context: &AtomContext) -> bool {
    context.hydrogen_penalty > 0.0 && context.hydrogen_penalty.is_finite()
}

/// The cheapest state of each charge, cheapest first.
fn one_per_charge(states: Vec<AtomState>) -> Vec<AtomState> {
    let mut kept: Vec<AtomState> = Vec::new();
    for state in states {
        if kept.iter().all(|other| other.charge != state.charge) {
            kept.push(state);
        }
    }
    kept
}

fn choices(states: &[Vec<Vec<AtomState>>]) -> Vec<Vec<Vec<Choice>>> {
    states
        .iter()
        .map(|by_excess| {
            by_excess
                .iter()
                .map(|states| {
                    states
                        .iter()
                        .map(|state| Choice {
                            charge: state.charge,
                            cost: state.cost,
                        })
                        .collect()
                })
                .collect()
        })
        .collect()
}

/// The cheapest assignment of one part and, within the margin of it, the
/// cheapest of each other total charge; cheapest first.
fn solve_part(part: &Part, settings: &Settings) -> Result<Vec<Assignment>, StateLimit> {
    if part.group.bonds.is_empty() {
        return Ok(lone_atom(&part.group));
    }
    let cheapest = solve(&part.group, false, settings.max_states, f64::INFINITY)?;
    if settings.margin.is_nan() || settings.margin <= 0.0 {
        return Ok(cheapest);
    }
    // The bound keeps the states near those of the cheapest assignment
    // alone.
    let Some(lowest) = cheapest.first().map(|assignment| assignment.cost) else {
        return Ok(cheapest);
    };
    solve(
        &part.group,
        true,
        settings.max_states,
        lowest + settings.margin + COST_TOLERANCE,
    )
}

/// How far above its cheapest assignment each part is searched for the
/// total charges a stated total may need, one attempt after another.
const CHARGE_SLACKS: [f64; 4] = [16.0, 64.0, 256.0, f64::INFINITY];

/// The orders, charges and hydrogens that the picked assignments give.
struct Draft {
    orders: Vec<u8>,
    charges: Vec<i8>,
    hydrogens: Vec<u8>,
    resolved: Vec<bool>,
    penalty: f64,
}

fn draft(
    problem: &Problem<'_>,
    parts: &[Part],
    tables: &[Vec<Assignment>],
    picks: &[usize],
) -> Draft {
    let mut draft = Draft {
        orders: problem
            .bonds
            .iter()
            .map(|&(_, order)| match order {
                InputOrder::Open => 1,
                InputOrder::Fixed(valence) => valence,
            })
            .collect(),
        charges: problem.atoms.iter().map(|atom| atom.charge).collect(),
        hydrogens: vec![0; problem.atoms.len()],
        resolved: vec![true; problem.atoms.len()],
        penalty: 0.0,
    };
    for ((part, table), &pick) in parts.iter().zip(tables).zip(picks) {
        let assignment = &table[pick];
        draft.penalty += assignment.cost;
        for (&bond, &order) in part.bonds.iter().zip(&assignment.orders) {
            draft.orders[bond] = order;
        }
        for ((&atom, &(excess, option)), states) in
            part.atoms.iter().zip(&assignment.atoms).zip(&part.states)
        {
            let state = states[usize::from(excess)][usize::from(option)];
            draft.charges[atom] = state.charge;
            draft.hydrogens[atom] = state.hydrogens;
            draft.resolved[atom] = state.resolved;
        }
    }
    separate_charges(problem, &mut draft);
    draft
}

/// Writes the valences the search allows beyond the valence model, a
/// nitrogen with five bonds or a halogen with more than one, with separated
/// charges: a multiple bond gives up one order, its atom takes +1 and the
/// other −1, oxygen before sulfur, nitrogen and carbon, and terminal atoms
/// first.
fn separate_charges(problem: &Problem<'_>, draft: &mut Draft) {
    for atom in 0..problem.atoms.len() {
        if problem.contexts[atom].is_none() || !draft.resolved[atom] {
            continue;
        }
        let z = problem.atoms[atom].z;
        if !matches!(z, 7 | 17 | 35 | 53) {
            continue;
        }
        loop {
            let valence = problem.neighbours[atom]
                .iter()
                .map(|&(_, bond)| draft.orders[bond])
                .sum::<u8>()
                + draft.hydrogens[atom];
            let fits = allowed_valences(z, draft.charges[atom])
                .is_some_and(|allowed| allowed.contains(&valence));
            if fits {
                break;
            }
            let rank = |element: u8| match element {
                8 => 0,
                16 | 34 => 1,
                7 => 2,
                _ => 3,
            };
            let candidate = problem.neighbours[atom]
                .iter()
                .filter(|&&(other, bond)| {
                    problem.bonds[bond].1 == InputOrder::Open
                        && draft.orders[bond] >= 2
                        && problem.contexts[other].is_some()
                        && draft.charges[other] > -1
                })
                .min_by(|&&(a, bond_a), &&(b, bond_b)| {
                    let key = |other: usize, bond: usize| {
                        (
                            rank(problem.atoms[other].z),
                            problem.neighbours[other].len(),
                            // A triple bond gives up an order before a
                            // double bond does, as in an azide.
                            3 - draft.orders[bond].min(3),
                        )
                    };
                    key(a, bond_a)
                        .cmp(&key(b, bond_b))
                        .then(problem.lengths[bond_b].total_cmp(&problem.lengths[bond_a]))
                        .then(a.cmp(&b))
                });
            let Some(&(other, bond)) = candidate else {
                draft.resolved[atom] = false;
                break;
            };
            draft.orders[bond] -= 1;
            draft.charges[atom] += 1;
            draft.charges[other] -= 1;
        }
    }
}

/// Assigns bond orders, charges and hydrogens.
pub(crate) fn assign(
    atoms: &[InputAtom],
    bonds: &[([usize; 2], InputOrder)],
    settings: &Settings,
) -> Result<Output, StateLimit> {
    let problem = Problem::new(atoms, bonds, settings);
    let parts = problem.parts();
    // Charges of atoms that are not assigned count toward the total.
    let fixed = atoms
        .iter()
        .zip(&problem.contexts)
        .filter(|(_, context)| context.is_none())
        .map(|(atom, _)| i32::from(atom.charge))
        .sum::<i32>();
    let target = settings.total_charge.map(|total| total - fixed);
    let tables = match target {
        Some(target) => {
            let groups = parts.iter().map(|part| &part.group).collect::<Vec<_>>();
            solve_for_total(
                &groups,
                target,
                settings.margin,
                settings.max_states,
                &CHARGE_SLACKS,
            )?
        }
        None => parts
            .iter()
            .map(|part| solve_part(part, settings))
            .collect::<Result<Vec<_>, _>>()?,
    };
    let (picks, total_charge_met) = match combine(&tables, target) {
        Some(picks) => (picks, true),
        None => (vec![0; tables.len()], false),
    };
    let chosen = draft(&problem, &parts, &tables, &picks);
    let alternatives = alternatives(&problem, &parts, &tables, &picks, target, &chosen)?;
    let assigned = problem
        .contexts
        .iter()
        .map(Option::is_some)
        .collect::<Vec<_>>();
    let unresolved = (0..atoms.len())
        .filter(|&atom| assigned[atom] && !is_valent(&problem, &chosen, atom))
        .collect();
    let bare_hydroxyls = (0..atoms.len())
        .filter(|&atom| problem.is_bare_hydroxyl(atom))
        .collect();
    Ok(Output {
        orders: chosen.orders,
        charges: chosen.charges,
        hydrogens: chosen.hydrogens,
        assigned,
        unresolved,
        shapes: problem.shapes,
        lengths: problem.lengths,
        penalty: chosen.penalty,
        alternatives,
        total_charge_met,
        bare_hydroxyls,
    })
}

fn is_valent(problem: &Problem<'_>, draft: &Draft, atom: usize) -> bool {
    let valence = problem.neighbours[atom]
        .iter()
        .map(|&(_, bond)| draft.orders[bond])
        .sum::<u8>()
        + draft.hydrogens[atom];
    draft.resolved[atom]
        && allowed_valences(problem.atoms[atom].z, draft.charges[atom])
            .is_some_and(|allowed| allowed.contains(&valence))
}

/// The assignments within the margin that give some atom other hydrogens or
/// the whole another charge: for each atom, the cheapest assignment in which
/// it has another hydrogen count, and for each part, its other charges.
fn alternatives(
    problem: &Problem<'_>,
    parts: &[Part],
    tables: &[Vec<Assignment>],
    picks: &[usize],
    target: Option<i32>,
    chosen: &Draft,
) -> Result<Vec<Alternative>, StateLimit> {
    let margin = problem.settings.margin;
    let mut found: Vec<(f64, Draft, bool)> = Vec::new();
    let consider =
        |tables: &[Vec<Assignment>], picks: Vec<usize>, found: &mut Vec<(f64, Draft, bool)>| {
            let other = draft(problem, parts, tables, &picks);
            let penalty = other.penalty - chosen.penalty;
            let same = other.hydrogens == chosen.hydrogens
                && other.charges.iter().map(|&c| i32::from(c)).sum::<i32>()
                    == chosen.charges.iter().map(|&c| i32::from(c)).sum::<i32>();
            if penalty <= margin
                && !same
                && found.iter().all(|(_, known, _)| {
                    known.orders != other.orders
                        || known.charges != other.charges
                        || known.hydrogens != other.hydrogens
                })
            {
                found.push((penalty, other, false));
            }
        };
    // No margin, or one that is not a number, lists nothing within it; the
    // assignment without disputed bonds below does not depend on it.
    let searched = if margin.is_nan() || margin <= 0.0 {
        0
    } else {
        parts.len()
    };
    for (index, part) in parts.iter().enumerate().take(searched) {
        // Another total charge of this part.
        if target.is_none() {
            for other in 1..tables[index].len() {
                if tables[index][other].cost - tables[index][picks[index]].cost > margin {
                    break;
                }
                let mut picks = picks.to_vec();
                picks[index] = other;
                consider(tables, picks, &mut found);
            }
        }
        // Another hydrogen count of one atom. The lowest penalty of each
        // state of each atom says which atoms have one within the margin, so
        // that only those are solved again.
        let assignment = &tables[index][picks[index]];
        let others = (0..parts.len())
            .filter(|&other| other != index)
            .map(|other| tables[other][0].cost)
            .sum::<f64>();
        let chosen_cost = (0..parts.len())
            .map(|part| tables[part][picks[part]].cost)
            .sum::<f64>();
        let bound = chosen_cost - others + margin + COST_TOLERANCE;
        let marginal = if part.group.bonds.is_empty() {
            None
        } else {
            Some(marginals(&part.group, problem.settings.max_states, bound)?)
        };
        for (local, &(excess, option)) in assignment.atoms.iter().enumerate() {
            let state = part.states[local][usize::from(excess)][usize::from(option)];
            if problem.atoms[part.atoms[local]]
                .hydrogen_penalty
                .is_infinite()
            {
                continue;
            }
            if let Some(marginal) = &marginal {
                let within =
                    part.states[local]
                        .iter()
                        .zip(&marginal[local])
                        .any(|(states, lowest)| {
                            states.iter().zip(lowest).any(|(other, &lowest)| {
                                other.hydrogens != state.hydrogens && lowest <= bound
                            })
                        });
                if !within {
                    continue;
                }
            }
            let mut changed = part.clone();
            let mut any = false;
            for states in &mut changed.states[local] {
                states.retain(|other| other.hydrogens != state.hydrogens);
                any |= !states.is_empty();
            }
            if !any {
                continue;
            }
            changed.group.choices = choices(&changed.states);
            // Nothing dearer than the bound is within the margin, whatever
            // the other parts take.
            let table = if changed.group.bonds.is_empty() {
                if changed.group.choices[0][0].is_empty() {
                    continue;
                }
                lone_atom(&changed.group)
            } else {
                solve(
                    &changed.group,
                    target.is_some(),
                    problem.settings.max_states,
                    bound,
                )?
            };
            if table.is_empty()
                || table[0].cost - assignment.cost > margin + COST_TOLERANCE && target.is_none()
            {
                continue;
            }
            let mut changed_parts = parts.to_vec();
            changed_parts[index] = changed;
            let mut changed_tables = tables.to_vec();
            changed_tables[index] = table;
            let Some(changed_picks) = (match target {
                None => {
                    let mut picks = picks.to_vec();
                    picks[index] = 0;
                    Some(picks)
                }
                Some(_) => combine(&changed_tables, target),
            }) else {
                continue;
            };
            let other = draft(problem, &changed_parts, &changed_tables, &changed_picks);
            let penalty = other.penalty - chosen.penalty;
            if penalty <= margin
                && found.iter().all(|(_, known, _)| {
                    known.orders != other.orders
                        || known.charges != other.charges
                        || known.hydrogens != other.hydrogens
                })
            {
                found.push((penalty, other, false));
            }
        }
    }
    // The assignment without the multiple bonds between carbons that length
    // and shape disagree on, whatever it costs: a bond a model leaves too
    // short reads as double, and so does a long one between carbons a model
    // leaves flat. A search limit here leaves it out.
    let mut changed_parts = parts.to_vec();
    let mut changed_tables = tables.to_vec();
    let mut changed_picks = picks.to_vec();
    let mut any = false;
    for (index, part) in parts.iter().enumerate() {
        let disputed = part
            .bonds
            .iter()
            .zip(&tables[index][picks[index]].orders)
            .map(|(&bond, &order)| (problem.is_disputed(bond, order), order))
            .collect::<Vec<_>>();
        if !disputed
            .iter()
            .any(|&(disputed, order)| disputed && order >= 2)
        {
            continue;
        }
        let disputed = disputed
            .into_iter()
            .map(|(disputed, _)| disputed)
            .collect::<Vec<_>>();
        let changed = &mut changed_parts[index];
        for (bond, _) in changed
            .group
            .bonds
            .iter_mut()
            .zip(&disputed)
            .filter(|&(_, &disputed)| disputed)
        {
            bond.costs[1] = None;
            bond.costs[2] = None;
        }
        let max_states = problem.settings.max_states;
        let Ok(cheapest) = solve(&changed.group, false, max_states, f64::INFINITY) else {
            return Ok(listed(problem, chosen, found));
        };
        let Some(lowest) = cheapest.first().map(|assignment| assignment.cost) else {
            return Ok(listed(problem, chosen, found));
        };
        changed_tables[index] = if target.is_some() {
            // The other charges this part may need for the stated total.
            let bound = lowest + CHARGE_SLACKS[0] + COST_TOLERANCE;
            solve(&changed.group, true, max_states, bound).unwrap_or(cheapest)
        } else {
            cheapest
        };
        changed_picks[index] = 0;
        any = true;
    }
    let changed_picks = match target {
        None => Some(changed_picks),
        Some(_) => combine(&changed_tables, target),
    };
    if let Some(changed_picks) = changed_picks.filter(|_| any) {
        let other = draft(problem, &changed_parts, &changed_tables, &changed_picks);
        let penalty = other.penalty - chosen.penalty;
        let known = found.iter_mut().find(|(_, known, _)| {
            known.orders == other.orders
                && known.charges == other.charges
                && known.hydrogens == other.hydrogens
        });
        match known {
            Some(known) => known.2 = true,
            None if other.hydrogens != chosen.hydrogens => found.push((penalty, other, true)),
            None => {}
        }
    }
    Ok(listed(problem, chosen, found))
}

/// The alternatives found, cheapest first, as their differences from the
/// chosen assignment.
fn listed(
    problem: &Problem<'_>,
    chosen: &Draft,
    mut found: Vec<(f64, Draft, bool)>,
) -> Vec<Alternative> {
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    found
        .into_iter()
        .map(|(penalty, other, disputed)| Alternative {
            disputed,
            penalty,
            atoms: (0..problem.atoms.len())
                .filter(|&atom| {
                    other.charges[atom] != chosen.charges[atom]
                        || other.hydrogens[atom] != chosen.hydrogens[atom]
                })
                .map(|atom| (atom, other.charges[atom], other.hydrogens[atom]))
                .collect(),
            bonds: (0..problem.bonds.len())
                .filter(|&bond| other.orders[bond] != chosen.orders[bond])
                .map(|bond| (bond, other.orders[bond]))
                .collect(),
        })
        .collect()
}
