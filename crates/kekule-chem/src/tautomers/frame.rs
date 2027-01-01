//! What tautomers of one molecule share, and the little that differs.
//!
//! A [`Frame`] is the molecule without its ordinary hydrogen atoms: elements,
//! connectivity, rings and stereo, which no transform changes. A [`State`]
//! holds the hydrogen counts, charges, localized orders and aromatic
//! membership of one tautomer over that frame.
//!
//! [`State::settled`] follows the sanitization RDKit applies to a transformed
//! molecule: the bonds that were aromatic are kekulized anew and aromaticity
//! is perceived on the result. The choice of the atoms that need a double
//! bond follows RDKit 2026.03.3 `Kekulize.cpp`, Copyright (C) 2001-2021 Greg
//! Landrum and other RDKit contributors; BSD 3-Clause, see LICENSE-RDKit.
use crate::perception::Perceived;
use crate::perception::Perception;
use std::cell::RefCell;
use std::collections::{BTreeSet, HashMap};

use super::error;
use crate::diagnostics::ChemistryError;
use crate::perception::ValenceValidation;
use crate::{
    hydrogens::remove_hydrogens_keeping,
    perception::aromaticity::kekulization::{
        breadth_first_sequence, first_matching, MatchOrder, SearchStep,
    },
    perception::aromaticity::perceive_aromatic_perimeters_in_place,
    perception::resonance::canonical_kekule_ranks,
    perception::rings::{perceive_rings, RingPerceptionOptions, RingPerceptionScope},
    perception::valence::{perceive_valence, ValenceOptions},
};
use kekule_core::hydrogens::RemoveHydrogensReport;
use kekule_core::molecule::valence_model::{
    allowed_valences_with_charge, bond_order_valence, is_rdkit_early_element,
    rdkit_valence_violation,
};
use kekule_core::molecule::{BondOrder, Element, ImplicitHydrogens};
use kekule_core::stereo::StereoElementId;
use kekule_core::topology::{AtomIndex, BondIndex, Rewrite};
use kekule_core::topology::{EditMap, Topology, TopologyEditor};

/// Most branches one kekulization may take. Fused systems of ligands need a
/// handful.
const MAX_KEKULE_BRANCHES: usize = 10_000;

/// Most work ranking the atoms of one tautomer may take.
const MAX_RANKING_WORK: usize = 50_000_000;

/// The properties of an atom that no tautomer changes.
#[derive(Debug)]
pub(super) struct Site {
    pub(super) element: Element,
    pub(super) isotope: u16,
    /// Hydrogen atoms the frame keeps, such as deuterium. They never move.
    pub(super) hydrogen_neighbors: usize,
    pub(super) hetero_neighbors: usize,
    pub(super) ring_bonds: usize,
    pub(super) ring_count: usize,
    pub(super) smallest_ring: usize,
    radical_electrons: usize,
}

/// The connectivity shared by every tautomer of one molecule.
#[derive(Debug)]
pub(super) struct Frame {
    /// The molecule without ordinary hydrogen atoms, with rings perceived.
    molecule: Topology,
    /// [`Self::molecule`] without stereo.
    unstereo: Topology,
    /// [`Self::unstereo`] with the hydrogen counts and charges of the input
    /// state, which projections start from so that they change only the
    /// atoms whose state differs.
    stated: Topology,
    /// [`Self::molecule`] with the counts and charges of the input state,
    /// when stating them changes none of its stereo.
    stated_stereo: Option<Topology>,
    /// The ring basis of `molecule`, which every projection shares.
    perception: Perception,
    sites: Vec<Site>,
    neighbors: Vec<Vec<(usize, usize)>>,
    rings: Vec<Vec<usize>>,
    bond_in_ring: Vec<bool>,
    /// Canonical ranks of the bare connectivity.
    skeleton_ranks: Vec<usize>,
    /// What [`State::canonicalize`] made of the states given to it, without
    /// their aromatic membership. Most come up several times.
    canonicalized: RefCell<HashMap<State, State>>,
}

/// One tautomer over a [`Frame`], indexed by frame atom and bond.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub(super) struct State {
    /// Hydrogens of each atom beyond [`Site::hydrogen_neighbors`].
    pub(super) hydrogens: Vec<u8>,
    pub(super) charges: Vec<i8>,
    pub(super) orders: Vec<BondOrder>,
    pub(super) aromatic_atoms: Vec<bool>,
    /// As RDKit marks them, without the fusion bonds of an azulene.
    pub(super) aromatic_bonds: Vec<bool>,
}

impl Frame {
    /// The frame of `molecule`, its state, where its atoms went, and what
    /// became of its hydrogen atoms.
    pub(super) fn new(
        molecule: &Topology,
    ) -> Result<(Self, State, EditMap, RemoveHydrogensReport), ChemistryError> {
        let permissive = ValenceOptions {
            validation: ValenceValidation::Permissive,
            ..ValenceOptions::default()
        };
        // Valence is perceived only when a count is inferred.
        let counts = |heavy: &Topology| {
            let mut counts = Perception::empty(heavy);
            if heavy
                .atom_indices()
                .any(|atom| counts.implicit_hydrogens(atom).is_none())
            {
                perceive_valence(heavy, &mut counts, &permissive).map_err(perception)?;
            }
            Ok::<_, ChemistryError>(counts)
        };
        let before = counts(molecule)?;
        let Rewrite {
            topology: heavy,
            edit_map,
            report: removal,
        } = remove_hydrogens_keeping(molecule, &before, &BTreeSet::new())
            .map_err(error::hydrogens)?;
        let after = counts(&heavy)?;
        let hydrogens = heavy
            .atom_indices()
            .map(|atom| {
                let count = (after.implicit_hydrogens(atom)).expect("counts are resolved");
                u8::try_from(count).expect("a hydrogen count fits its declaration")
            })
            .collect::<Vec<_>>();
        // Projections state every hydrogen count, so nothing is inferred.
        let options = RingPerceptionOptions {
            scope: RingPerceptionScope::Basis,
            ..RingPerceptionOptions::for_molecule(&heavy)
        };
        let mut rings = Perception::empty(&heavy);
        perceive_rings(&heavy, &mut rings, &options).map_err(perception)?;

        let mut frame = Self::of_heavy(heavy, rings)?;
        let mut state = State {
            hydrogens,
            charges: frame
                .molecule
                .atoms()
                .map(|(_, a)| a.formal_charge())
                .collect(),
            orders: frame.molecule.bonds().map(|(_, b)| b.order()).collect(),
            aromatic_atoms: vec![false; frame.atom_count()],
            aromatic_bonds: vec![false; frame.bond_count()],
        };
        frame.state_bases(&state)?;
        state.canonicalize(&frame)?;
        Ok((frame, state, edit_map, removal))
    }

    fn of_heavy(molecule: Topology, perception: Perception) -> Result<Self, ChemistryError> {
        let rings = perception.rings().expect("rings are perceived");
        let membership = rings.membership();
        let bond_in_ring = membership.bond_flags.clone();
        let ring_set = rings
            .ring_set()
            .expect("the ring basis is perceived")
            .rings();
        let mut ring_count = vec![0; molecule.atom_count()];
        let mut smallest_ring = vec![0; molecule.atom_count()];
        for ring in ring_set {
            for atom in ring.atoms() {
                let index = atom.index();
                ring_count[index] += 1;
                let size = ring.atoms().len();
                if smallest_ring[index] == 0 || size < smallest_ring[index] {
                    smallest_ring[index] = size;
                }
            }
        }
        let neighbors = molecule
            .atom_indices()
            .map(|atom| {
                let mut neighbors = molecule
                    .incident_bonds(atom)
                    .expect("live atom")
                    .map(|(id, bond)| {
                        (
                            bond.other_atom(atom)
                                .expect("the bond joins the atom")
                                .index(),
                            id.index(),
                        )
                    })
                    .collect::<Vec<_>>();
                neighbors.sort_unstable();
                neighbors
            })
            .collect::<Vec<_>>();
        let element = |atom: usize| {
            molecule
                .atom(AtomIndex::new(atom as u32))
                .expect("live atom")
                .element()
        };
        let sites = molecule
            .atoms()
            .map(|(id, atom)| {
                let index = id.index();
                let count = |test: &dyn Fn(Element) -> bool| {
                    neighbors[index]
                        .iter()
                        .filter(|(neighbor, _)| test(element(*neighbor)))
                        .count()
                };
                Site {
                    element: atom.element(),
                    isotope: atom.isotope().map_or(0, std::num::NonZero::get),
                    hydrogen_neighbors: count(&|element| element == Element::H),
                    hetero_neighbors: count(&|element| {
                        element != Element::C && element != Element::H
                    }),
                    ring_bonds: neighbors[index]
                        .iter()
                        .filter(|(_, bond)| bond_in_ring[*bond])
                        .count(),
                    ring_count: ring_count[index],
                    smallest_ring: smallest_ring[index],
                    radical_electrons: atom
                        .radical()
                        .map_or(0, |radical| usize::from(radical.electron_count())),
                }
            })
            .collect();
        let rings = ring_set
            .iter()
            .map(|ring| ring.bonds().iter().map(|bond| bond.index()).collect())
            .collect();
        let unstereo = without_stereo(&molecule)?;
        let mut frame = Self {
            sites,
            neighbors,
            rings,
            bond_in_ring,
            skeleton_ranks: Vec::new(),
            canonicalized: RefCell::default(),
            stated: unstereo.clone(),
            unstereo,
            stated_stereo: None,
            molecule,
            perception,
        };
        let bare = State {
            hydrogens: vec![0; frame.atom_count()],
            charges: vec![0; frame.atom_count()],
            orders: vec![BondOrder::Single; frame.bond_count()],
            aromatic_atoms: Vec::new(),
            aromatic_bonds: Vec::new(),
        };
        frame.skeleton_ranks = frame.read_projection(&bare, |skeleton| {
            kekule_ranks(Perceived::unchecked(
                skeleton,
                &frame.perception_of(skeleton),
            ))
        })?;
        Ok(frame)
    }

    pub(super) fn molecule(&self) -> &Topology {
        &self.molecule
    }

    pub(super) fn atom_count(&self) -> usize {
        self.molecule.atom_count()
    }

    pub(super) fn bond_count(&self) -> usize {
        self.molecule.bond_count()
    }

    pub(super) fn site(&self, atom: usize) -> &Site {
        &self.sites[atom]
    }

    /// The neighbors of an atom with their bonds, in ascending order.
    pub(super) fn neighbors(&self, atom: usize) -> &[(usize, usize)] {
        &self.neighbors[atom]
    }

    pub(super) fn bond_between(&self, a: usize, b: usize) -> Option<usize> {
        self.neighbors[a]
            .iter()
            .find_map(|&(neighbor, bond)| (neighbor == b).then_some(bond))
    }

    pub(super) fn bond_in_ring(&self, bond: usize) -> bool {
        self.bond_in_ring[bond]
    }

    /// The bonds of every ring of the symmetrized basis.
    pub(super) fn rings(&self) -> &[Vec<usize>] {
        &self.rings
    }

    /// The ends of a bond, as stored.
    pub(super) fn ends(&self, bond: usize) -> (usize, usize) {
        let bond = self
            .molecule
            .bond(BondIndex::new(bond as u32))
            .expect("live bond");
        (bond.a().index(), bond.b().index())
    }

    /// Bond orders plus every hydrogen of an atom.
    pub(super) fn valence(&self, state: &State, atom: usize) -> usize {
        self.neighbors[atom]
            .iter()
            .map(|&(_, bond)| bond_order_valence(state.orders[bond]))
            .sum::<usize>()
            + usize::from(state.hydrogens[atom])
    }

    /// Whether the valence of one of `atoms` breaks the valence model.
    fn has_invalid_valence(&self, state: &State, atoms: &[usize]) -> bool {
        let mut draft = self.unstereo.edit();
        self.apply(&mut draft, state, atoms.iter().copied());
        let projected = draft.as_topology().expect("a projection removes nothing");
        atoms.iter().any(|&atom| {
            let id = AtomIndex::new(atom as u32);
            let site = projected.atom(id).expect("live atom");
            rdkit_valence_violation(projected, id, site).is_some()
        })
    }

    /// `read` of the chemistry of `state` without stereo, for kernels that
    /// only read it: the working state of [`Self::draft`], lent unpublished.
    /// Nothing is removed from it, so its atoms and bonds are the frame's and
    /// [`Self::perception_of`] holds for it.
    fn read_projection<R>(&self, state: &State, read: impl FnOnce(&Topology) -> R) -> R {
        let mut draft = self.draft(state, None);
        read(draft.as_topology().expect("a projection removes nothing"))
    }

    /// A draft of the frame's molecule with the chemistry of `state`. It
    /// keeps the input's stereo but `cleared` with `Some(cleared)`, and none
    /// with `None`. The draft states every hydrogen count itself.
    pub(super) fn draft(
        &self,
        state: &State,
        cleared: Option<&BTreeSet<StereoElementId>>,
    ) -> TopologyEditor {
        let mut editor = match cleared {
            None => self.stated.edit(),
            Some(cleared) => {
                let mut editor = self.stated_stereo.as_ref().unwrap_or(&self.molecule).edit();
                // Stereo goes before the orders change, which would prune the
                // elements on changed bonds.
                for &id in cleared {
                    editor
                        .remove_stereo_element(id)
                        .expect("a cleared element is live");
                }
                editor
            }
        };
        self.apply(&mut editor, state, 0..self.atom_count());
        editor
    }

    /// Gives the draft `editor` of the frame's molecule the charges and
    /// hydrogens of `state` on `atoms` and every bond order of `state`, and
    /// stops it settling hydrogen counts.
    fn apply(
        &self,
        editor: &mut TopologyEditor,
        state: &State,
        atoms: impl IntoIterator<Item = usize>,
    ) {
        editor.set_settles(false);
        for atom in atoms {
            let id = AtomIndex::new(atom as u32);
            let site = editor.atom(id).expect("live atom");
            let stated = site
                .clone()
                .with_formal_charge(state.charges[atom])
                .with_hydrogens(ImplicitHydrogens::Fixed(state.hydrogens[atom]));
            if &stated != site {
                editor.replace_atom(id, stated).expect("live atom");
            }
        }
        for (bond, order) in state.orders.iter().enumerate() {
            editor
                .set_bond_order(BondIndex::new(bond as u32), *order)
                .expect("an unsettled draft changes the order of a live bond");
        }
    }

    /// Makes projections start from the counts and charges of `input`.
    fn state_bases(&mut self, input: &State) -> Result<(), ChemistryError> {
        let mut stated = self.unstereo.edit();
        self.apply(&mut stated, input, 0..self.atom_count());
        self.stated = publish(stated)?;
        if self.molecule.stereo_elements().next().is_some() {
            let mut stated = self.molecule.edit();
            self.apply(&mut stated, input, 0..self.atom_count());
            let stated = publish(stated)?;
            let same_stereo = stated.stereo_elements().eq(self.molecule.stereo_elements())
                && stated.stereo_groups().eq(self.molecule.stereo_groups());
            self.stated_stereo = same_stereo.then_some(stated);
        }
        Ok(())
    }

    /// The frame's ring basis for `projected`, a projection of this frame:
    /// projections change no connectivity, so the basis holds for each.
    pub(super) fn perception_of(&self, projected: &Topology) -> Perception {
        self.perception.rebound_to(projected)
    }
}

/// `molecule` without its stereo.
fn without_stereo(molecule: &Topology) -> Result<Topology, ChemistryError> {
    let mut editor = molecule.edit();
    editor.clear_stereo();
    publish(editor)
}

/// Publishes a projection draft, whose atoms and bonds keep their indices.
pub(super) fn publish(editor: TopologyEditor) -> Result<Topology, ChemistryError> {
    publish_mapped(editor).map(|(projected, _)| projected)
}

/// [`publish`] with its map, which keeps every atom and bond.
pub(super) fn publish_mapped(
    editor: TopologyEditor,
) -> Result<(Topology, EditMap), ChemistryError> {
    let (projected, map) = editor
        .finish()
        .map_err(|error| error::publication(error.into_parts().0))?;
    debug_assert!(map.is_identity(), "a projection keeps every atom and bond");
    Ok((projected, map))
}

impl State {
    /// The state after a transform along `path`, whose hydrogens, charges and
    /// orders are already changed, or `None` when its aromatic bonds have no
    /// Kekulé form or an atom of the path has an invalid valence.
    pub(super) fn settled(
        mut self,
        frame: &Frame,
        path: &[usize],
    ) -> Result<Option<Self>, ChemistryError> {
        let in_ring = path.iter().any(|&atom| frame.site(atom).ring_bonds > 0);
        if in_ring && self.aromatic_bonds.contains(&true) {
            let free = self.free_bonds();
            let demand = (0..frame.atom_count())
                .map(|atom| self.aromatic_atoms[atom] && self.needs_double(frame, atom, &free))
                .collect::<Vec<_>>();
            if !self.kekulize(frame, &free, demand, &frame.skeleton_ranks) {
                return Ok(None);
            }
        }
        if frame.has_invalid_valence(&self, path) {
            return Ok(None);
        }
        if in_ring {
            self.canonicalize(frame)?;
        }
        Ok(Some(self))
    }

    /// The state in which the bonds `fixed` have these orders in some Kekulé
    /// form of this one, before the change that `undo` makes to it, or `None`
    /// when there is no such form or no such valid state.
    pub(super) fn before(
        &self,
        frame: &Frame,
        path: &[usize],
        fixed: &[(usize, BondOrder)],
        undo: impl FnOnce(&mut Self),
    ) -> Result<Option<Self>, ChemistryError> {
        let mut state = self.clone();
        let mut free = state.free_bonds();
        if fixed.iter().any(|&(bond, _)| free[bond]) {
            let mut demand = vec![false; frame.atom_count()];
            for (bond, _) in free.iter().enumerate().filter(|(_, free)| **free) {
                if state.orders[bond] == BondOrder::Double {
                    let (a, b) = frame.ends(bond);
                    demand[a] = true;
                    demand[b] = true;
                }
            }
            for &(bond, order) in fixed.iter().filter(|(bond, _)| free[*bond]) {
                state.orders[bond] = order;
                if order == BondOrder::Double {
                    let (a, b) = frame.ends(bond);
                    if !(demand[a] && demand[b]) {
                        return Ok(None);
                    }
                    demand[a] = false;
                    demand[b] = false;
                }
            }
            for &(bond, _) in fixed {
                free[bond] = false;
            }
            if !state.kekulize(frame, &free, demand, &frame.skeleton_ranks) {
                return Ok(None);
            }
        }
        undo(&mut state);
        if frame.has_invalid_valence(&state, path) {
            return Ok(None);
        }
        if path.iter().any(|&atom| frame.site(atom).ring_bonds > 0) {
            state.canonicalize(frame)?;
        }
        Ok(Some(state))
    }

    /// The aromatic single and double bonds, whose orders a Kekulé form
    /// chooses.
    fn free_bonds(&self) -> Vec<bool> {
        self.orders
            .iter()
            .zip(&self.aromatic_bonds)
            .map(|(order, aromatic)| {
                *aromatic && matches!(order, BondOrder::Single | BondOrder::Double)
            })
            .collect()
    }

    /// Whether an aromatic atom takes a double bond among its `free` bonds.
    fn needs_double(&self, frame: &Frame, atom: usize, free: &[bool]) -> bool {
        let site = frame.site(atom);
        let number = site.element.atomic_number();
        let hydrogens = usize::from(self.hydrogens[atom]);
        let mut single = hydrogens;
        let mut degree = hydrogens;
        for &(_, bond) in frame.neighbors(atom) {
            let order = if free[bond] {
                1
            } else {
                bond_order_valence(self.orders[bond])
            };
            single += order;
            degree += usize::from(order > 0);
        }
        let Some(valences) = allowed_valences_with_charge(number, 0) else {
            return false;
        };
        let charge = i32::from(self.charges[atom]);
        let gained = if is_rdkit_early_element(number) || (number == 6 && charge > 0) {
            -charge
        } else {
            charge
        };
        let total = frame.valence(self, atom) as i32;
        let mut allowed = valences.iter().map(|valence| i32::from(*valence) + gained);
        let Some(mut target) = allowed.next() else {
            return false;
        };
        for next in allowed {
            if total <= target {
                break;
            }
            target = next;
        }
        let radicals = site.radical_electrons;
        ((degree + radicals) as i32) < target && target == (single + radicals + 1) as i32
    }

    /// Gives every atom of `demand` one double bond among `free`, preferring
    /// atoms of low rank, or leaves the state unchanged and returns `false`
    /// when there is no way to.
    fn kekulize(
        &mut self,
        frame: &Frame,
        free: &[bool],
        demand: Vec<bool>,
        ranks: &[usize],
    ) -> bool {
        let neighbors = (0..frame.atom_count())
            .map(|atom| {
                let mut around = (frame.neighbors(atom).iter().copied())
                    .filter(|&(_, bond)| free[bond])
                    .collect::<Vec<_>>();
                around.sort_by_key(|&(neighbor, _)| ranks[neighbor]);
                around
            })
            .collect::<Vec<_>>();
        let mut roots = (0..frame.atom_count())
            .filter(|&atom| !neighbors[atom].is_empty())
            .collect::<Vec<_>>();
        roots.sort_by_key(|&atom| ranks[atom]);
        let sequence = breadth_first_sequence(&neighbors, &roots);
        let mut branches = 0;
        let doubles = first_matching(
            &neighbors,
            demand,
            MatchOrder::Sequence(&sequence),
            |step| {
                if step == SearchStep::Branch {
                    branches += 1;
                    if branches > MAX_KEKULE_BRANCHES {
                        return Err(());
                    }
                }
                Ok(())
            },
        );
        let Ok(Some(doubles)) = doubles else {
            return false;
        };
        for (order, free) in self.orders.iter_mut().zip(free) {
            if *free {
                *order = BondOrder::Single;
            }
        }
        for bond in doubles {
            self.orders[bond] = BondOrder::Double;
        }
        true
    }

    /// Perceives aromatic membership from the localized orders and gives
    /// aromatic bonds the orders of the canonical Kekulé form.
    fn canonicalize(&mut self, frame: &Frame) -> Result<(), ChemistryError> {
        self.aromatic_atoms.fill(false);
        self.aromatic_bonds.fill(false);
        if let Some(known) = frame.canonicalized.borrow().get(self) {
            self.clone_from(known);
            return Ok(());
        }
        let given = self.clone();
        self.perceive(frame)?;
        self.localize(frame)?;
        (frame.canonicalized.borrow_mut()).insert(given, self.clone());
        Ok(())
    }

    /// Perceives aromatic membership from the localized orders. None is
    /// marked yet.
    fn perceive(&mut self, frame: &Frame) -> Result<(), ChemistryError> {
        if frame.rings.is_empty() {
            return Ok(());
        }
        let perceived = frame.read_projection(self, |projected| {
            let mut perceived = frame.perception_of(projected);
            perceive_aromatic_perimeters_in_place(projected, &mut perceived)
                .map_err(perception)
                .map(|()| perceived)
        })?;
        let aromaticity = perceived.aromaticity().expect("aromaticity is perceived");
        for atom in aromaticity.atoms() {
            self.aromatic_atoms[atom.index()] = true;
        }
        for bond in aromaticity.bonds() {
            self.aromatic_bonds[bond.index()] = true;
        }
        Ok(())
    }

    /// Replaces the orders of the aromatic bonds by those of the canonical
    /// Kekulé form, so that two routes to one tautomer give one state and
    /// atom numbering does not choose which transforms match.
    fn localize(&mut self, frame: &Frame) -> Result<(), ChemistryError> {
        let free = self.free_bonds();
        if !free.contains(&true) {
            return Ok(());
        }
        let mut demand = vec![false; frame.atom_count()];
        for (bond, free) in free.iter().enumerate() {
            if *free && self.orders[bond] == BondOrder::Double {
                let (a, b) = frame.ends(bond);
                demand[a] = true;
                demand[b] = true;
            }
        }
        let ranks = frame.read_projection(self, |projected| {
            let mut perceived = frame.perception_of(projected);
            install_aromaticity(self, &mut perceived);
            kekule_ranks(Perceived::unchecked(projected, &perceived))
        })?;
        let localized = self.kekulize(frame, &free, demand, &ranks);
        debug_assert!(localized, "a localized state has a Kekulé form");
        Ok(())
    }
}

fn kekule_ranks(molecule: Perceived<'_>) -> Result<Vec<usize>, ChemistryError> {
    canonical_kekule_ranks(molecule, MAX_RANKING_WORK).map_err(error::limit)
}

fn perception(error: ChemistryError) -> ChemistryError {
    error::perception(error)
}

/// Installs the aromatic membership of `state` on a projection.
fn install_aromaticity(state: &State, projected: &mut Perception) {
    projected.begin_aromaticity();
    for (atom, aromatic) in state.aromatic_atoms.iter().enumerate() {
        if *aromatic {
            projected.set_atom_aromatic(AtomIndex::new(atom as u32), true);
        }
    }
    for (bond, aromatic) in state.aromatic_bonds.iter().enumerate() {
        if *aromatic {
            projected.set_bond_aromatic(BondIndex::new(bond as u32), true);
        }
    }
}
