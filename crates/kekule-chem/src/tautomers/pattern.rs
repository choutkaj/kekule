//! Small connected patterns matched against a [`State`] of a [`Frame`].
//!
//! The public matcher works on a published molecule with installed
//! perception. Enumeration matches some forty patterns against every tautomer
//! it finds, on localized bonds, so it evaluates the same parsed expressions
//! over the compact state instead.
use super::frame::{Frame, State};
use crate::query::{AtomExpression, AtomPredicate, BondExpression, BondPredicate, QueryGraph};
use crate::smarts;
use kekule_core::molecule::BondOrder;

/// Which bonds a pattern sees.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum BondView {
    /// Every bond has its localized order; none is aromatic.
    Localized,
    /// Aromatic bonds are aromatic, neither single nor double.
    Perceived,
}

/// A connected pattern whose every atom but the first is bonded to an earlier
/// one.
#[derive(Debug)]
pub(super) struct Pattern {
    atoms: Vec<PatternAtom>,
    bonds: Vec<(usize, usize)>,
}

#[derive(Debug)]
struct PatternAtom {
    expression: AtomExpression,
    /// The subqueries of `expression`, compiled.
    recursive: Vec<(QueryGraph, Pattern)>,
    /// Bonds to earlier atoms.
    links: Vec<(usize, BondExpression)>,
}

impl Pattern {
    /// Compiles the SMARTS of a built-in table, which must be valid.
    pub(super) fn compile(text: &str) -> Self {
        let query = smarts::parse_str(text, Default::default()).expect("built-in SMARTS is valid");
        Self::from_query(&query)
    }

    fn from_query(query: &QueryGraph) -> Self {
        let mut atoms = query
            .atom_ids()
            .map(|id| {
                let expression = query.atom(id).expect("query atom").expression().clone();
                let recursive = expression
                    .predicates()
                    .into_iter()
                    .filter_map(|predicate| match predicate {
                        AtomPredicate::Recursive(query) => {
                            Some((query.as_ref().clone(), Self::from_query(query)))
                        }
                        _ => None,
                    })
                    .collect();
                PatternAtom {
                    expression,
                    recursive,
                    links: Vec::new(),
                }
            })
            .collect::<Vec<_>>();
        let mut bonds = Vec::new();
        for id in query.bond_ids() {
            let bond = query.bond(id).expect("query bond");
            let (a, b) = (bond.a().index(), bond.b().index());
            atoms[a.max(b)]
                .links
                .push((a.min(b), bond.expression().clone()));
            bonds.push((a, b));
        }
        debug_assert!(atoms.iter().skip(1).all(|atom| !atom.links.is_empty()));
        Self { atoms, bonds }
    }

    /// The pattern's bonds as pairs of pattern atoms, in pattern order.
    pub(super) fn bonds(&self) -> &[(usize, usize)] {
        &self.bonds
    }

    /// Every match, as the frame atom of each pattern atom, in ascending
    /// order.
    pub(super) fn matches(&self, frame: &Frame, state: &State, view: BondView) -> Vec<Vec<usize>> {
        let mut found = Vec::new();
        let mut mapping = Vec::with_capacity(self.atoms.len());
        for root in 0..frame.atom_count() {
            self.extend(frame, state, view, root, &mut mapping, &mut |atoms| {
                found.push(atoms.to_vec());
                false
            });
        }
        found
    }

    /// The matches that cover different sets of atoms.
    pub(super) fn count(&self, frame: &Frame, state: &State, view: BondView) -> usize {
        let mut sets = self.matches(frame, state, view);
        for set in &mut sets {
            set.sort_unstable();
        }
        sets.sort_unstable();
        sets.dedup();
        sets.len()
    }

    /// Whether the pattern matches with its atoms at `path`, on localized
    /// bonds.
    pub(super) fn matches_path(&self, frame: &Frame, state: &State, path: &[usize]) -> bool {
        self.atoms.iter().zip(path).all(|(atom, &at)| {
            atom.links.iter().all(|(earlier, expression)| {
                frame.bond_between(path[*earlier], at).is_some_and(|bond| {
                    bond_matches(expression, frame, state, BondView::Localized, bond)
                })
            }) && atom.matches(frame, state, BondView::Localized, at)
        })
    }

    /// The localized orders of the pattern's bonds, the first it allows of
    /// each.
    pub(super) fn orders(&self) -> Vec<BondOrder> {
        const ORDERS: [BondOrder; 3] = [BondOrder::Double, BondOrder::Single, BondOrder::Triple];
        self.bonds
            .iter()
            .map(|&(a, b)| {
                let links = &self.atoms[a.max(b)].links;
                let (_, expression) = (links.iter())
                    .find(|(earlier, _)| *earlier == a.min(b))
                    .expect("a bond links its later atom");
                ORDERS
                    .into_iter()
                    .find(|order| {
                        expression.evaluate_with(|predicate| match predicate {
                            BondPredicate::Order(expected) => expected == order,
                            BondPredicate::Aromatic(expected) => !expected,
                            _ => true,
                        })
                    })
                    .expect("a path bond is single, double or triple")
            })
            .collect()
    }

    /// The paths along which `state` may be what a transform with this
    /// pattern gives: the bonds of a path have the orders `product` in some
    /// Kekulé form as far as the bond alone tells, and its atoms can match
    /// once the last returns a hydrogen to the first.
    pub(super) fn product_paths(
        &self,
        frame: &Frame,
        state: &State,
        product: &[BondOrder],
        charge_changes: &[i8],
    ) -> Vec<Vec<usize>> {
        let mut found = Vec::new();
        let mut path = Vec::with_capacity(self.atoms.len());
        for root in 0..frame.atom_count() {
            self.extend_product(
                frame,
                state,
                (product, charge_changes),
                root,
                &mut path,
                &mut found,
            );
        }
        found
    }

    fn extend_product(
        &self,
        frame: &Frame,
        state: &State,
        (product, charge_changes): (&[BondOrder], &[i8]),
        candidate: usize,
        path: &mut Vec<usize>,
        found: &mut Vec<Vec<usize>>,
    ) {
        let place = path.len();
        let last = place + 1 == self.atoms.len();
        let hydrogens = match (place, last) {
            (0, _) => state.hydrogens[candidate].checked_add(1),
            (_, true) => state.hydrogens[candidate].checked_sub(1),
            _ => Some(state.hydrogens[candidate]),
        };
        let Some(hydrogens) = hydrogens else {
            return;
        };
        let charge = i32::from(state.charges[candidate])
            - charge_changes
                .get(place)
                .map_or(0, |change| i32::from(*change));
        let bonded = self.bonds.iter().zip(product).all(|(&(a, b), order)| {
            a.max(b) != place
                || frame
                    .bond_between(path[a.min(b)], candidate)
                    .is_some_and(|bond| state.aromatic_bonds[bond] || state.orders[bond] == *order)
        });
        if !bonded || !self.atoms[place].may_match(frame, candidate, hydrogens, charge) {
            return;
        }
        path.push(candidate);
        match self.atoms.get(place + 1) {
            None => found.push(path.clone()),
            Some(next) => {
                for &(neighbor, _) in frame.neighbors(path[next.links[0].0]) {
                    if !path.contains(&neighbor) {
                        self.extend_product(
                            frame,
                            state,
                            (product, charge_changes),
                            neighbor,
                            path,
                            found,
                        );
                    }
                }
            }
        }
        path.pop();
    }

    fn matches_at(&self, frame: &Frame, state: &State, view: BondView, root: usize) -> bool {
        self.extend(frame, state, view, root, &mut Vec::new(), &mut |_| true)
    }

    /// Maps the next pattern atom to `candidate` and searches on. Returns
    /// whether `visit` asked to stop.
    fn extend(
        &self,
        frame: &Frame,
        state: &State,
        view: BondView,
        candidate: usize,
        mapping: &mut Vec<usize>,
        visit: &mut dyn FnMut(&[usize]) -> bool,
    ) -> bool {
        let atom = &self.atoms[mapping.len()];
        if !atom.links.iter().all(|(earlier, expression)| {
            frame
                .bond_between(mapping[*earlier], candidate)
                .is_some_and(|bond| bond_matches(expression, frame, state, view, bond))
        }) || !atom.matches(frame, state, view, candidate)
        {
            return false;
        }
        mapping.push(candidate);
        let stop = match self.atoms.get(mapping.len()) {
            None => visit(mapping),
            Some(next) => {
                let anchor = mapping[next.links[0].0];
                (0..frame.neighbors(anchor).len()).any(|index| {
                    let (neighbor, _) = frame.neighbors(anchor)[index];
                    !mapping.contains(&neighbor)
                        && self.extend(frame, state, view, neighbor, mapping, visit)
                })
            }
        };
        mapping.pop();
        stop
    }
}

impl PatternAtom {
    /// Whether an atom with these hydrogens beyond its hydrogen neighbors and
    /// this charge can match in some environment.
    fn may_match(&self, frame: &Frame, atom: usize, hydrogens: u8, charge: i32) -> bool {
        let site = frame.site(atom);
        let equals = |count: usize, expected: u8| Some(count == usize::from(expected));
        let hydrogens = usize::from(hydrogens);
        let possible = self.expression.possible_with(|predicate| {
            Ok::<_, std::convert::Infallible>(match predicate {
                AtomPredicate::Element(element) => Some(site.element == *element),
                AtomPredicate::Isotope(isotope) => Some(site.isotope == *isotope),
                AtomPredicate::FormalCharge(expected) => Some(charge == i32::from(*expected)),
                AtomPredicate::Degree(count) => equals(frame.neighbors(atom).len(), *count),
                AtomPredicate::TotalConnectivity(count) => {
                    equals(frame.neighbors(atom).len() + hydrogens, *count)
                }
                AtomPredicate::TotalHydrogens(count) => {
                    equals(site.hydrogen_neighbors + hydrogens, *count)
                }
                AtomPredicate::RingCount(count) => equals(site.ring_count, *count),
                AtomPredicate::SmallestRingSize(size) => equals(site.smallest_ring, *size),
                AtomPredicate::RingMembership(member) => Some((site.ring_bonds > 0) == *member),
                AtomPredicate::RingBondCount(count) => equals(site.ring_bonds, *count),
                AtomPredicate::HeteroatomNeighbors(count) => equals(site.hetero_neighbors, *count),
                _ => None,
            })
        });
        match possible {
            Ok(possible) => possible,
            Err(never) => match never {},
        }
    }

    fn matches(&self, frame: &Frame, state: &State, view: BondView, atom: usize) -> bool {
        let site = frame.site(atom);
        let equals = |count: usize, expected: u8| count == usize::from(expected);
        self.expression.evaluate_with(|predicate| match predicate {
            AtomPredicate::Element(element) => site.element == *element,
            AtomPredicate::Isotope(isotope) => site.isotope == *isotope,
            AtomPredicate::FormalCharge(charge) => state.charges[atom] == *charge,
            AtomPredicate::Aromatic(aromatic) => state.aromatic_atoms[atom] == *aromatic,
            AtomPredicate::Degree(count) => equals(frame.neighbors(atom).len(), *count),
            AtomPredicate::TotalConnectivity(count) => equals(
                frame.neighbors(atom).len() + usize::from(state.hydrogens[atom]),
                *count,
            ),
            AtomPredicate::TotalHydrogens(count) => equals(
                site.hydrogen_neighbors + usize::from(state.hydrogens[atom]),
                *count,
            ),
            AtomPredicate::ImplicitHydrogens(count) => match count {
                Some(count) => state.hydrogens[atom] == *count,
                None => state.hydrogens[atom] > 0,
            },
            AtomPredicate::TotalValence(count) => equals(frame.valence(state, atom), *count),
            AtomPredicate::RingCount(count) => equals(site.ring_count, *count),
            AtomPredicate::SmallestRingSize(size) => equals(site.smallest_ring, *size),
            AtomPredicate::RingMembership(member) => (site.ring_bonds > 0) == *member,
            AtomPredicate::RingBondCount(count) => equals(site.ring_bonds, *count),
            AtomPredicate::HeteroatomNeighbors(count) => equals(site.hetero_neighbors, *count),
            AtomPredicate::Recursive(query) => match self.recursive.as_slice() {
                [(_, only)] => only.matches_at(frame, state, view, atom),
                several => several
                    .iter()
                    .find(|(source, _)| source == query.as_ref())
                    .is_some_and(|(_, pattern)| pattern.matches_at(frame, state, view, atom)),
            },
            AtomPredicate::Tetrahedral(_) => false,
        })
    }
}

fn bond_matches(
    expression: &BondExpression,
    frame: &Frame,
    state: &State,
    view: BondView,
    bond: usize,
) -> bool {
    let aromatic = view == BondView::Perceived && state.aromatic_bonds[bond];
    expression.evaluate_with(|predicate| match predicate {
        BondPredicate::Order(order) => state.orders[bond] == *order,
        BondPredicate::Aromatic(expected) => aromatic == *expected,
        BondPredicate::RingMembership(member) => frame.bond_in_ring(bond) == *member,
        BondPredicate::Direction(_) => true,
    })
}
