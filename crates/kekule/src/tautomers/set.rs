//! The published result: tautomers as molecules with their correspondence to
//! the input.
use std::collections::{BTreeMap, BTreeSet};

use super::enumerate::{Closure, Member};
use super::error::TautomerError;
use super::frame::State;
use super::options::TautomerOptions;
use super::score::score;
use super::transforms::TautomerTransform;
use crate::algorithms::mapped_stereo_elements;
use crate::bond_orders::hydrogen_declaration;
use crate::molecule::valence_model::explicit_valence;
use crate::molecule::{BondOrder, ImplicitHydrogens, StereoElement};
use crate::parallel::Run;
use crate::topology::Topology;
use crate::topology::TopologyEditError;
use crate::topology::{AtomIndex, BondIndex};

/// Whether an enumeration found every tautomer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum TautomerCompletion {
    /// Every tautomer the transforms reach was found.
    Complete,
    /// Enumeration stopped at [`TautomerOptions::max_tautomers`].
    MaxTautomers,
    /// Enumeration stopped at [`TautomerOptions::max_transforms`].
    MaxTransforms,
}

/// A transform applied to a tautomer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TautomerStep {
    transform: TautomerTransform,
    reversed: bool,
    atoms: Vec<AtomIndex>,
}

impl TautomerStep {
    /// The transform.
    pub const fn transform(&self) -> TautomerTransform {
        self.transform
    }

    /// Whether the transform was undone rather than applied; see
    /// [`TautomerOptions::reversible`].
    pub const fn is_reversed(&self) -> bool {
        self.reversed
    }

    /// The input atoms of its path, from the one that lost the hydrogen to
    /// the one that gained it.
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.atoms
    }
}

/// A hydrogen that sits on another atom than in the input.
///
/// Hydrogens are paired by the ascending IDs of the atoms that lose and gain
/// one, whichever route the transforms took.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MovedHydrogen {
    from: AtomIndex,
    to: AtomIndex,
    hydrogen: Option<AtomIndex>,
}

impl MovedHydrogen {
    /// The input atom that lost it.
    pub const fn from(&self) -> AtomIndex {
        self.from
    }

    /// The input atom that gained it.
    pub const fn to(&self) -> AtomIndex {
        self.to
    }

    /// The input's hydrogen atom that was removed, or `None` when the
    /// hydrogen was implicit.
    pub const fn hydrogen(&self) -> Option<AtomIndex> {
        self.hydrogen
    }
}

/// One tautomer of a molecule.
#[derive(Debug, Clone)]
pub struct Tautomer {
    molecule: Topology,
    atom_map: Vec<Option<AtomIndex>>,
    canonical_smiles: Option<String>,
    score: i32,
    moved_hydrogens: Vec<MovedHydrogen>,
    steps: Vec<TautomerStep>,
}

impl Tautomer {
    /// The tautomer. It carries no perception.
    pub const fn topology(&self) -> &Topology {
        &self.molecule
    }

    /// Takes the tautomer out of the report.
    pub fn into_topology(self) -> Topology {
        self.molecule
    }

    /// The input atom of each atom of [`Self::topology`], by atom index.
    /// `None` is a hydrogen atom that replaces a removed one. Every other
    /// atom of the input is present once.
    pub fn atom_map(&self) -> &[Option<AtomIndex>] {
        &self.atom_map
    }

    /// The canonical SMILES, which identifies the tautomer whatever input it
    /// was made from. `None` when SMILES cannot state it: for zero-order and
    /// dative bonds, and for a double bond without a configuration between two
    /// with one that share its substituents.
    pub fn canonical_smiles(&self) -> Option<&str> {
        self.canonical_smiles.as_deref()
    }

    /// The score by which the canonical tautomer is chosen, higher first.
    pub const fn score(&self) -> i32 {
        self.score
    }

    /// Where hydrogens sit differently than in the input. Empty for the
    /// input itself.
    pub fn moved_hydrogens(&self) -> &[MovedHydrogen] {
        &self.moved_hydrogens
    }

    /// The transforms that lead from the input to this tautomer, one of
    /// possibly several routes. Empty for the input itself.
    pub fn steps(&self) -> &[TautomerStep] {
        &self.steps
    }
}

/// The tautomers of one molecule.
///
/// Two forms are one tautomer when their canonical SMILES are equal, such as
/// those of a symmetric imidazole. Forms whose
/// [fixed atoms](TautomerOptions::fixed_atoms) lie elsewhere are two, although
/// their SMILES are equal.
#[derive(Debug, Clone)]
pub struct TautomerSet {
    tautomers: Vec<Tautomer>,
    canonical: usize,
    completion: TautomerCompletion,
    cleared_stereo: Vec<StereoElement>,
}

impl TautomerSet {
    /// The tautomers: the input first, then the others in the order found, by
    /// growing number of transforms.
    pub fn tautomers(&self) -> &[Tautomer] {
        &self.tautomers
    }

    /// Takes the tautomers out of the set.
    pub fn into_tautomers(self) -> Vec<Tautomer> {
        self.tautomers
    }

    /// The canonical tautomer: the highest [score](Tautomer::score), then the
    /// least canonical SMILES.
    pub fn canonical(&self) -> &Tautomer {
        &self.tautomers[self.canonical]
    }

    /// Whether every tautomer was found.
    pub const fn completion(&self) -> TautomerCompletion {
        self.completion
    }

    /// The stereo elements of the input, in its IDs, that no tautomer carries,
    /// the input's own entry included, because a transform destroys them.
    pub fn cleared_stereo(&self) -> &[StereoElement] {
        &self.cleared_stereo
    }
}

/// Enumerates the tautomers of a molecule.
///
/// The transforms are applied to the molecule and to every new tautomer until
/// nothing new appears or a limit of `options` is reached;
/// [`TautomerSet::completion`] says which. The result does not depend on
/// installed perception, and its members do not depend on atom numbering.
///
/// # Errors
///
/// - [`TautomerError::InvalidAtom`] when `options` fixes or frees an atom the
///   molecule does not have.
/// - [`TautomerError::Hydrogens`], [`TautomerError::Perception`] or
///   [`TautomerError::LimitExceeded`] when the molecule cannot be perceived.
/// - [`TautomerError::Identity`] when canonical SMILES cannot be written for
///   a tautomer.
/// - [`TautomerError::Publication`] when a tautomer cannot be published.
pub fn enumerate_tautomers(
    molecule: &Topology,
    options: &TautomerOptions,
) -> Result<TautomerSet, TautomerError> {
    enumerate_tautomers_with(molecule, options, Run::default())
}

/// [`enumerate_tautomers`] under a [`Run`], whose cancellation is polled for
/// every tautomer. The work is not split, so the executor is not used, and no
/// progress is reported.
///
/// # Errors
///
/// As [`enumerate_tautomers`], and [`TautomerError::Cancelled`].
pub fn enumerate_tautomers_with(
    molecule: &Topology,
    options: &TautomerOptions,
    run: Run<'_>,
) -> Result<TautomerSet, TautomerError> {
    let closure = Closure::find(molecule, options, run)?;
    let publisher = Publisher::new(molecule, &closure);
    let mut tautomers = Vec::with_capacity(closure.tautomers.len());
    for &index in &closure.tautomers {
        run.check()?;
        tautomers.push(publisher.publish(index)?);
    }
    Ok(TautomerSet {
        canonical: closure.canonical(),
        completion: closure.completion,
        cleared_stereo: publisher.cleared_stereo(),
        tautomers,
    })
}

/// The canonical tautomer of a molecule, which is the same for every tautomer
/// of it, up to atom numbering.
///
/// Gives what [`TautomerSet::canonical`] gives without building the other
/// tautomers. With [`TautomerCompletion::MaxTautomers`] or
/// [`TautomerCompletion::MaxTransforms`] it is the best one found.
///
/// # Errors
///
/// As [`enumerate_tautomers`].
pub fn canonical_tautomer(
    molecule: &Topology,
    options: &TautomerOptions,
) -> Result<CanonicalTautomer, TautomerError> {
    let closure = Closure::find(molecule, options, Run::default())?;
    let publisher = Publisher::new(molecule, &closure);
    Ok(CanonicalTautomer {
        tautomer: publisher.publish(closure.tautomers[closure.canonical()])?,
        completion: closure.completion,
        cleared_stereo: publisher.cleared_stereo(),
    })
}

/// The canonical tautomer and how it was found.
#[derive(Debug, Clone)]
pub struct CanonicalTautomer {
    tautomer: Tautomer,
    completion: TautomerCompletion,
    cleared_stereo: Vec<StereoElement>,
}

impl CanonicalTautomer {
    /// The tautomer.
    pub const fn tautomer(&self) -> &Tautomer {
        &self.tautomer
    }

    /// Takes the tautomer out of the report.
    pub fn into_tautomer(self) -> Tautomer {
        self.tautomer
    }

    /// Whether every tautomer was compared.
    pub const fn completion(&self) -> TautomerCompletion {
        self.completion
    }

    /// As [`TautomerSet::cleared_stereo`].
    pub fn cleared_stereo(&self) -> &[StereoElement] {
        &self.cleared_stereo
    }
}

impl Closure {
    /// The place of the canonical tautomer in `tautomers`.
    fn canonical(&self) -> usize {
        let rank = |place: &usize| {
            let member = &self.members[self.tautomers[*place]];
            (
                std::cmp::Reverse(score(&self.frame, &member.state)),
                &member.key.text,
            )
        };
        (0..self.tautomers.len())
            .min_by_key(rank)
            .expect("the input is a member")
    }
}

/// Builds molecules from the members of a closure.
struct Publisher<'a> {
    input: &'a Topology,
    closure: &'a Closure,
    /// The input atom of each frame atom.
    atoms: Vec<AtomIndex>,
    /// The input bond of each frame bond.
    bonds: Vec<BondIndex>,
    /// The input's ordinary hydrogen atoms by the atom they are bonded to,
    /// ascending.
    hydrogens: BTreeMap<AtomIndex, Vec<AtomIndex>>,
}

impl<'a> Publisher<'a> {
    fn new(input: &'a Topology, closure: &'a Closure) -> Self {
        // Publication keeps order, so frame atom `k` is the `k`th kept input
        // atom.
        let map = closure.removal.edit_map();
        let mut hydrogens = BTreeMap::<_, Vec<_>>::new();
        for removed in closure.removal.removed() {
            hydrogens
                .entry(removed.parent())
                .or_default()
                .push(removed.hydrogen());
        }
        for list in hydrogens.values_mut() {
            list.sort_unstable();
        }
        Self {
            input,
            closure,
            atoms: map
                .inverse_atoms()
                .into_iter()
                .map(|atom| atom.expect("every published atom has a draft atom"))
                .collect(),
            bonds: (map.bonds().iter().enumerate())
                .filter(|(_, new)| new.is_some())
                .map(|(old, _)| BondIndex::new(old as u32))
                .collect(),
            hydrogens,
        }
    }

    fn cleared_stereo(&self) -> Vec<StereoElement> {
        self.cleared_ids()
            .map(|id| self.input.stereo_element(id).expect("live element").clone())
            .collect()
    }

    fn cleared_ids(&self) -> impl Iterator<Item = crate::molecule::StereoElementId> + '_ {
        mapped_stereo_elements(
            self.input.graph(),
            self.closure.removal.edit_map(),
            self.closure.frame.molecule(),
        )
        .into_iter()
        .filter(|(_, frame)| self.closure.cleared.contains(frame))
        .map(|(input, _)| input)
    }

    fn publish(&self, index: usize) -> Result<Tautomer, TautomerError> {
        let members = &self.closure.members;
        let member = &members[index];
        let moved = self.moved_hydrogens(&member.state);
        let (molecule, atom_map) = self
            .build(index, &moved)
            .map_err(TautomerError::Publication)?;
        Ok(Tautomer {
            molecule,
            atom_map,
            canonical_smiles: member.key.is_smiles.then(|| member.key.text.clone()),
            score: score(&self.closure.frame, &member.state),
            moved_hydrogens: moved,
            steps: self.steps(member),
        })
    }

    fn steps(&self, member: &Member) -> Vec<TautomerStep> {
        let mut steps = Vec::new();
        let mut origin = member.origin.as_ref();
        while let Some(step) = origin {
            let mut atoms = (step.path.iter())
                .map(|&atom| self.atoms[atom])
                .collect::<Vec<_>>();
            if step.reversed {
                atoms.reverse();
            }
            steps.push(TautomerStep {
                transform: step.transform,
                reversed: step.reversed,
                atoms,
            });
            origin = self.closure.members[step.parent].origin.as_ref();
        }
        steps.reverse();
        steps
    }

    fn moved_hydrogens(&self, state: &State) -> Vec<MovedHydrogen> {
        let input = &self.closure.members[0].state;
        let mut lost = Vec::new();
        let mut gained = Vec::new();
        for (atom, &id) in self.atoms.iter().enumerate() {
            let (before, after) = (input.hydrogens[atom], state.hydrogens[atom]);
            // The highest-numbered hydrogen atom goes first, implicit
            // hydrogens after all atoms.
            let mut own = self.hydrogens.get(&id).into_iter().flatten().rev();
            lost.extend((after..before).map(|_| (id, own.next().copied())));
            gained.extend((before..after).map(|_| id));
        }
        debug_assert_eq!(lost.len(), gained.len());
        lost.into_iter()
            .zip(gained)
            .map(|((from, hydrogen), to)| MovedHydrogen { from, to, hydrogen })
            .collect()
    }

    fn build(
        &self,
        index: usize,
        moved: &[MovedHydrogen],
    ) -> Result<(Topology, Vec<Option<AtomIndex>>), TopologyEditError> {
        let input = &self.closure.members[0].state;
        let state = &self.closure.members[index].state;
        let mut editor = self.input.edit();
        // The tautomer states every hydrogen count itself.
        editor.set_settles(false);
        editor.clear_perception();
        for id in self.cleared_ids().collect::<BTreeSet<_>>() {
            // Removing one of two linked elements never removes the other.
            let _ = editor.remove_stereo_element(id);
        }
        if index != 0 {
            for (bond, &id) in self.bonds.iter().enumerate() {
                if editor.bond(id).map(|bond| bond.order()) != Some(state.orders[bond]) {
                    editor
                        .set_bond_order(id, state.orders[bond])
                        .expect("an input bond");
                }
            }
            for step in moved {
                let Some(hydrogen) = step.hydrogen else {
                    continue;
                };
                let atom = editor.delete_atom(hydrogen).expect("an input hydrogen");
                editor
                    .add_atom(atom.with_atom_map(None))
                    .and_then(|added| editor.add_bond(step.to, added, BondOrder::Single))
                    .expect("room for a hydrogen in place of one removed");
            }
            for (atom, &id) in self.atoms.iter().enumerate() {
                let graph_hydrogens = self.hydrogens.get(&id).map_or(0, Vec::len);
                let graph_hydrogens = graph_hydrogens
                    + moved
                        .iter()
                        .filter(|m| m.to == id && m.hydrogen.is_some())
                        .count()
                    - moved
                        .iter()
                        .filter(|m| m.from == id && m.hydrogen.is_some())
                        .count();
                let implicit = state.hydrogens[atom]
                    - u8::try_from(graph_hydrogens).expect("a hydrogen count fits");
                let charge = state.charges[atom];
                let valence = explicit_valence(editor.graph(), id);
                let changed = input.hydrogens[atom] != state.hydrogens[atom]
                    || input.charges[atom] != charge
                    || explicit_valence(self.input.graph(), id) != valence;
                if changed {
                    // A count the input declares no longer applies.
                    let current = editor.graph().atom(id).expect("an input atom").clone();
                    let current = current.with_hydrogens(ImplicitHydrogens::Inferred);
                    let declared = hydrogen_declaration(&current, charge, valence, implicit);
                    let mut atom = editor.atom_mut(id).expect("an input atom");
                    atom.set_formal_charge(charge);
                    atom.set_hydrogens(declared);
                }
            }
        }
        let (molecule, map) = editor.publish()?;
        let mut atom_map = vec![None; molecule.atom_count()];
        for (source, published) in map.atoms().iter().enumerate() {
            if let (Some(published), true) = (published, source < self.input.atom_count()) {
                atom_map[published.index()] = Some(AtomIndex::new(source as u32));
            }
        }
        Ok((molecule, atom_map))
    }
}
